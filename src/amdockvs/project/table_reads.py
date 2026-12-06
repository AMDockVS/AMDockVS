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

# The project store a table holds -> the `read` of the runtime it belongs to (a WeakMethod).
readers: "weakref.WeakKeyDictionary" = weakref.WeakKeyDictionary()


def read(db, fn, /, *args):
    """`fn(workspace, *args)` through the runtime that registered `db`; here when none did."""
    ref = readers.get(db)
    reader = ref() if ref is not None else None
    if reader is None:
        return fn(SimpleNamespace(project_db=db), *args)
    return reader(fn, *args)


def sql_scalar(workspace, sql, params, tables, default=0):
    from amdockvs.project.strata_query import strata_query_scalar

    return strata_query_scalar(workspace.project_db, sql, params, tables=tables, default=default)


def sql_rows(workspace, sql, params, tables):
    from amdockvs.project.strata_query import strata_query_rows

    return strata_query_rows(workspace.project_db, sql, params, tables=tables)


def payload_locations(workspace, identifiers):
    return workspace.project_db.payloads.locations(identifiers)


# ponytail: one lock and 8 indexes; per-key locks if two tables opening at once ever waits too long.
_indexes: OrderedDict = OrderedDict()
_lock = threading.Lock()


def _index(project, filters, drops, token):
    """The page index of `filters` minus the ids every spec of each `drops` group selects. With a
    token (one GUI refresh) it is kept for that refresh's count and pages; None: opened each time."""
    from amdockvs.molecules import scope_ids
    from amdockvs.project.molecule_pages import MoleculePageIndex

    def open_():
        index = MoleculePageIndex.open(project, dict(filters))
        if index is None or not drops:
            return index
        drop = None
        for specs in drops:  # NOT IN every spec: out = the ids all of them select
            out = scope_ids.relation_ids(project, specs[0])
            for spec in specs[1:]:
                out = out & scope_ids.relation_ids(project, spec)
            drop = out if drop is None else drop | out
        return index.without(drop)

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


def native_total(workspace, filters, drops, token):
    """Rows of the index, or None when no index answers (the table falls back to SQL)."""
    index = _index(workspace.project_db, filters, drops, token)
    return None if index is None else index.total


def native_page(workspace, filters, drops, token, offset, size, after, batch_fields):
    """`size` rows from `offset` (or after id `after`), each with its import batch's
    `batch_fields` as `__expr_<n>__`; None when no index answers."""
    from ms_flow.query import QuerySpec, db_pages

    from amdockvs.core.constants import TABLE_IMPORT_BATCHES

    project = workspace.project_db
    index = _index(project, filters, drops, token)
    if index is None:
        return None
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
