"""What the UI's tables read of the project, read in ms_flow's process of the reads, or where its
engine runs when there is none (`AMDockVSRuntime(read_host=...)`).

A table builds its plan here (P1) and hydrates the rows it gets back; the reading itself (table
expressions over Arrow, the molecule page index, payload locations) is a `runtime.read_data`: in that
process it holds that process's GIL, not the GUI thread's. The page indexes stay there.
Only pages and counts cross the pipe.
"""
from __future__ import annotations

import pyarrow as pa

from ms_flow.table_reads import PageCache, read, readers


def plan_rows(workspace, table, plan):
    from amdockvs.project.strata_query import plan_rows

    return plan_rows(workspace.project_db, table, **plan)


def plan_ids(workspace, table, plan):
    from amdockvs.project.strata_query import plan_rows

    return plan_rows(workspace.project_db, table, **plan, ids_only=True)


def scan_scope_ids(workspace, where):
    from amdockvs.project.strata_query import scan_molecule_ids

    return list(scan_molecule_ids(workspace.project_db, where))


def plan_count(workspace, table, where):
    from amdockvs.project.strata_query import plan_count

    return plan_count(workspace.project_db, table, where)


def structure_places(workspace, molecule_ids):
    from amdockvs.project.strata_store import StructureStore

    return StructureStore(workspace.project_db).places(molecule_ids)


_pages = PageCache()


def _index(project, filters, drops, token):
    """The page index of `filters` minus the ids every spec of each `drops` group selects. A page
    field (role, usage, type) picks shards; any other plain column (QuerySpec syntax: ``mw__lte``)
    is a bitset: the state flags from their cache, the rest from one scan of those columns. With a
    token (one GUI refresh) it is kept for that refresh's count and pages; None: opened each time.
    None when no index answers (a JSON path, a LIKE: the table falls back to SQL)."""
    from amdockvs.molecules import scope_ids
    from amdockvs.project.molecule_pages import PAGE_FILTER_FIELDS, MoleculePageIndex

    def open_():
        page = {key: value for key, value in filters if key in PAGE_FILTER_FIELDS}
        rest = {key: list(value) if isinstance(value, tuple) else value
                for key, value in filters if key not in PAGE_FILTER_FIELDS}
        index = MoleculePageIndex.open(project, page)
        if index is None:
            return None
        if drops:
            drop = None
            for specs in drops:  # NOT IN every spec: out = the ids all of them select
                out = scope_ids.relation_ids(project, specs[0])
                for spec in specs[1:]:
                    out = out & scope_ids.relation_ids(project, spec)
                drop = out if drop is None else drop | out
            index = index.without(drop)
        if not rest:
            return index
        try:
            keep, drop, rest = scope_ids.narrowing(project, rest)
            if drop:
                index = index.without(drop)
            for name in [key for key, value in rest.items() if scope_ids.is_flag_term(key, value)]:
                bits = scope_ids.flag_ids(project, name, bool(rest.pop(name)))
                keep = bits if keep is None else keep & bits
            columns, predicate = scope_ids.where(rest)
        except scope_ids.Unsupported:
            return None
        if predicate is None:
            return index if keep is None else index.within(index.ids(keep=keep))

        def index_for(found):
            return index.within(found if keep is None else found & keep)

        try:
            with _pages.scan(token, index_for) as progress:
                found = scope_ids.held_ids(project, page, keep, columns, predicate, progress)
                if found is None:
                    found = index.ids(keep=keep, columns=columns, predicate=predicate, progress=progress)
        except (pa.ArrowInvalid, pa.ArrowNotImplementedError, TypeError):
            return None  # a value the column's type does not compare with: SQL casts it
        return index_for(found)

    return _pages.index(project, token, (filters, repr(drops)), open_)


def native_progress(workspace, token, size=0, batch_fields=()):
    """(rows read, rows to read, the first `size` rows found so far) of the scan the index of
    `token` waits on; None when none runs. The rows let a table show what the scan has found
    before it ends. ponytail: one page; more of it as the scan goes if one page is not enough."""
    state = _pages.progress(token)
    if state is None:
        return None
    done, total, found = state
    return done, total, _rows(workspace.project_db, found(), 0, size, None, batch_fields) if size else None


def native_total(workspace, filters, drops, token):
    """Rows of the index, or None when no index answers (the table falls back to SQL)."""
    index = _index(workspace.project_db, filters, drops, token)
    return None if index is None else index.total


def native_ids(workspace, filters, drops, token):
    index = _index(workspace.project_db, filters, drops, token)
    return None if index is None else index.ids().ids().tolist()


def native_page(workspace, filters, drops, token, offset, size, after, batch_fields):
    """`size` rows from `offset` (or after id `after`), each with its import batch's
    `batch_fields` as `__expr_<n>__`; None when no index answers."""
    index = _index(workspace.project_db, filters, drops, token)
    return None if index is None else _rows(workspace.project_db, index, offset, size, after, batch_fields)


def _rows(project, index, offset, size, after, batch_fields):
    from ms_flow.query import QuerySpec, db_pages

    from amdockvs.core.constants import TABLE_IMPORT_BATCHES

    if after is not None:
        offset = index.offset_after(int(after))
    rows = index.page(offset, size)
    if rows is None:
        return None
    if batch_fields and (ids := sorted({row["import_batch_id"] for row in rows if row["import_batch_id"]})):
        batches = {row["id"]: row for row in db_pages(project, QuerySpec(
            table=TABLE_IMPORT_BATCHES, fields=("id", *batch_fields), filters={"id__in": ids},
        ))}
    else:
        batches = {}
    for row in rows:
        data = batches.get(row["import_batch_id"], {})
        for n, field in enumerate(batch_fields):
            row[f"__expr_{n}__"] = data.get(field)
    return rows
