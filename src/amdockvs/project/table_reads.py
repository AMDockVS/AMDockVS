"""What the UI's tables read of the project, read where ms_flow's engine runs.

A table builds its SQL here (P1) and hydrates the rows it gets back; the reading itself (DuckDB
over Arrow, the molecule page index, payload locations) is a `runtime.read`: in the engine's
process it holds that process's GIL, not the GUI thread's. The page indexes stay there, in
`_indexes`; only pages and counts cross the pipe.
"""
from __future__ import annotations

import threading
import weakref
from collections import OrderedDict
from types import SimpleNamespace

import pyarrow as pa

# The project store a table holds -> the `read` of the runtime it belongs to (a WeakMethod).
readers: "weakref.WeakKeyDictionary" = weakref.WeakKeyDictionary()


def read(db, fn, /, *args):
    """`fn(workspace, *args)` through the runtime that registered `db`; here when none did."""
    ref = readers.get(db)
    reader = ref() if ref is not None else None
    if reader is None:
        return fn(SimpleNamespace(project_db=db), *args)
    return reader(fn, *args)


# A scope this small loads only its molecules into DuckDB (the receptors: a few rows of millions).
SCOPED_ROWS = 100_000


def _scoped_ids(project, scope):
    """The ids of `scope` (page fields: role, usage, type) when few enough to load only them, else
    None (the query reads the whole library). The SQL still filters them: this only narrows."""
    if not scope or (index := _index(project, scope, (), None)) is None or index.total > SCOPED_ROWS:
        return None
    return set(index.ids().ids().tolist())


def sql_scalar(workspace, sql, params, tables, default=0, scope=()):
    from amdockvs.project.strata_query import strata_query_scalar

    return strata_query_scalar(workspace.project_db, sql, params, tables=tables, default=default,
                               molecule_ids=_scoped_ids(workspace.project_db, scope))


def sql_rows(workspace, sql, params, tables, scope=()):
    from amdockvs.project.strata_query import strata_query_rows

    return strata_query_rows(workspace.project_db, sql, params, tables=tables,
                             molecule_ids=_scoped_ids(workspace.project_db, scope))


def plan_rows(workspace, table, plan):
    from amdockvs.project.strata_query import plan_rows

    return plan_rows(workspace.project_db, table, **plan)


def plan_ids(workspace, table, plan):
    from amdockvs.project.strata_query import plan_rows

    return plan_rows(workspace.project_db, table, **plan, ids_only=True)


def plan_count(workspace, table, where):
    from amdockvs.project.strata_query import plan_count

    return plan_count(workspace.project_db, table, where)


def structure_places(workspace, molecule_ids):
    from amdockvs.project.strata_store import StructureStore

    return StructureStore(workspace.project_db).places(molecule_ids)


# ponytail: one lock and 8 indexes; per-key locks if two tables opening at once ever waits too long.
_indexes: OrderedDict = OrderedDict()
_lock = threading.Lock()
# token -> (rows read, rows to read, the index of what passed so far) of the column scan that
# token's index is waiting on.
_progress: dict = {}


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
            keep = None
            for name in [key for key, value in rest.items() if scope_ids.is_flag_term(key, value)]:
                bits = scope_ids.flag_ids(project, name, bool(rest.pop(name)))
                keep = bits if keep is None else keep & bits
            columns, predicate = scope_ids.where(rest)
        except scope_ids.Unsupported:
            return None
        if predicate is None:
            return index.within(keep)

        def progress(done, total, found):
            _progress[token] = (done, total, lambda: index.within(found() if keep is None else found() & keep))

        try:
            found = index.ids(keep=keep, columns=columns, predicate=predicate, progress=progress)
        except (pa.ArrowInvalid, pa.ArrowNotImplementedError, TypeError):
            return None  # a value the column's type does not compare with: SQL casts it
        finally:
            _progress.pop(token, None)
        return index.within(found if keep is None else found & keep)

    if token is None:
        return open_()
    key = (id(project), filters, repr(drops), token)
    with _lock:
        if key not in _indexes:
            _indexes[key] = open_()
            while len(_indexes) > 8:
                _indexes.popitem(last=False)
        _indexes.move_to_end(key)
        return _indexes[key]


def native_progress(workspace, token, size=0, batch_fields=()):
    """(rows read, rows to read, the first `size` rows found so far) of the scan the index of
    `token` waits on; None when none runs. The rows let a table show what the scan has found
    before it ends. ponytail: one page; more of it as the scan goes if one page is not enough."""
    state = _progress.get(token)
    if state is None:
        return None
    done, total, found = state
    return done, total, _rows(workspace.project_db, found(), 0, size, None, batch_fields) if size else None


def native_total(workspace, filters, drops, token):
    """Rows of the index, or None when no index answers (the table falls back to SQL)."""
    index = _index(workspace.project_db, filters, drops, token)
    return None if index is None else index.total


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
