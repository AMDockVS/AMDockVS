"""One molecule table over catalog entities and positional Strata library pages."""
from __future__ import annotations

from copy import copy
from datetime import datetime
from fnmatch import fnmatchcase

from PySide6.QtWidgets import QApplication, QInputDialog, QMessageBox
from ms_components.ms_table import (
    AlignHint, ColumnDef, ColumnKind, FilterOperator, TableConfig, TableLoadMode, choices_from_class,
)
from ms_flow.query import QuerySpec, db_pages

from amdockvs.core.constants import TABLE_IMPORT_BATCHES
from amdockvs.core.payloads import molecule_payload_id
from amdockvs.core.vocab import MoleculeUsageClass
from amdockvs.io.shards import SHARD_RECORDS, is_shard_key
from amdockvs.io.batches import batch_field
from amdockvs.models import MoleculeRecord
from amdockvs.molecules.shard_browser import ShardMolecule
from amdockvs.project.molecule_pages import MoleculePageIndex, PAGE_FILTER_FIELDS
from amdockvs.project.strata_query import StrataQueryBuilder
from amdockvs.ui.catalog.common import (
    BoundTableWidget, MoleculePreviews, PREVIEW_2D_COLUMN_FIELD, StrataSmartTableView,
    molecule_2d_preview_paint_for_runtime, molecule_2d_preview_tooltip,
)
from amdockvs.ui.common.async_query import run_async

QUERY_ROW_LIMIT = 10_000
QUERY_BYTE_LIMIT = 16 << 20
_TEXT_FIELDS = {"name", "source", "format"}
_SHARED_FIELDS = _TEXT_FIELDS | {"is_ligand", "is_receptor", "excluded", "usage_class", "molecule_type"}


def molecule_table_config(columns, *, runtime=None, **options):
    preview = [] if runtime is None else [ColumnDef(
        PREVIEW_2D_COLUMN_FIELD, label="2D Image", width=96, min_width=96, max_width=240,
        sortable=False, filterable=False, searchable=False, resizable=True, align=AlignHint.CENTER,
        paint_factory=molecule_2d_preview_paint_for_runtime(runtime),
        tooltip=molecule_2d_preview_tooltip, cell_height=84,
    )]
    return TableConfig(
        model_class=MoleculeRecord,
        columns=[
            ColumnDef("id", label="ID", width=60, sortable=True, align=AlignHint.RIGHT, kind=ColumnKind.INTEGER,
                      header_tooltip="Record identifier. The row header at the left shows its position in this view."),
            *preview,
            ColumnDef("name", label="Name", width=220, sortable=True, filterable=True),
            *columns,
            ColumnDef("current_payload_id", label="Current Payload", width=130, sortable=True, visible=False),
            ColumnDef("stored_payload_id", label="Stored Payload", width=130, sortable=True, visible=False),
        ],
        load_mode=TableLoadMode.INFINITE, show_row_numbers=False, show_vertical_header=True,
        allow_row_resize=True, multi_select=True, embedded_controls=True, **options,
    )


def usage_column(*, visible=True):
    return ColumnDef("usage_class", label="Usage", width=110, sortable=True, filterable=True,
                     visible=visible, kind=ColumnKind.CHOICE, choices=choices_from_class(MoleculeUsageClass))


def import_molecules(window, kind):
    if getattr(window.runtime, "active_context", None) is None:
        QMessageBox.warning(window, f"Import {kind.title()}s", f"Open or create a project before importing {kind}s.")
        return
    from amdockvs.ui.tools.importing import open_import_view

    open_import_view(window, kind=kind)


def create_molecule_set(runtime, objects, role):
    ids = [int(row.id) for row in objects if 0 < (getattr(row, "id", None) or 0) < 1 << 64]
    title = f"Create {role.title()} Set"
    if not ids:
        QMessageBox.information(None, title, f"Select at least one {role}.")
        return
    default_name = f"{role}_set_{datetime.now():%Y%m%d_%H%M%S}"
    name, accepted = QInputDialog.getText(None, title, "Set name", text=default_name)
    if not accepted:
        return

    def create():
        return runtime.molecules.create_set(
            ids, name=(name or "").strip() or default_name, kind="snapshot",
            metadata={"source": f"ui.{role}s.selection", "count": len(ids)},
        )

    def created(ref):
        QMessageBox.information(None, title, f"Created set #{ref.id} with {len(ids)} {role}(s).")

    def failed(error):
        QMessageBox.critical(None, title, str(error))

    if any(is_shard_key(identifier) for identifier in ids):
        run_async(create, created, failed, owner=QApplication.activeWindow())
    else:
        try:
            created(create())
        except Exception as error:
            failed(error)


def _query_rows(index):
    if index.total > QUERY_ROW_LIMIT:
        return None
    rows = []
    bytes_read = 0
    for offset in range(0, index.total, SHARD_RECORDS):
        page = index.page(offset, SHARD_RECORDS)
        bytes_read += sum(len(row.structure[0]) for row in page)
        if bytes_read > QUERY_BYTE_LIMIT:
            return None
        rows.extend(page)
    return rows


def _like(value, pattern):
    pattern = str(pattern).casefold().replace("[", "[[]").replace("*", "[*]").replace("?", "[?]")
    return fnmatchcase(str(value).casefold(), pattern.replace("%", "*").replace("_", "?"))


def _matches(value, spec):
    match spec.op:
        case FilterOperator.LIKE | FilterOperator.ILIKE:
            return _like(value, spec.value)
        case FilterOperator.EQ:
            return value == spec.value
        case FilterOperator.NEQ:
            return value != spec.value
        case FilterOperator.IN:
            return value in spec.value
        case FilterOperator.NOT_IN:
            return value not in spec.value
        case FilterOperator.IS_NULL:
            return value is None
        case FilterOperator.NOT_NULL:
            return value is not None
        case _:
            return False


class _CatalogQuery(StrataQueryBuilder):
    def reset_native_snapshot(self):
        # A GUI refresh owns one snapshot, shared by its count and subsequent pages.
        self._native_snapshot = {}

    def _attach_locations(self, rows: list[dict]) -> list[dict]:
        if self._config.column_by_field("container_id") is None:
            return rows
        payloads = [molecule_payload_id(row["__raw__"]) for row in rows]
        identifiers = [identifier for identifier in payloads if identifier]
        if not identifiers:
            return rows
        positions = self._db.payloads.locations(identifiers)
        for row, identifier in zip(rows, payloads):
            if position := positions.get(identifier):
                row["container_id"], row["shard_index"] = position
        return rows

    def _native_index(self):
        if not self._db_open() or self._external_clauses or self._search_text:
            return None
        if any(sort.field != "id" or sort.descending for sort in self._sorts):
            return None
        filters = {}
        for item in self._all_filters():
            expected = str if item.field == "usage_class" else bool
            if (item.field not in PAGE_FILTER_FIELDS or item.op != FilterOperator.EQ
                    or not isinstance(item.value, expected) or item.field in filters):
                return None
            filters[item.field] = item.value
        if any(col.field not in {"source", "format"} or col.expr != batch_field(MoleculeRecord, col.field)
               for col in self._expr_columns()):
            return None
        snapshot = getattr(self, "_native_snapshot", None)
        if snapshot is None:
            return MoleculePageIndex.open(self._db, filters)
        key = tuple(sorted(filters.items()))
        if key not in snapshot:
            snapshot[key] = MoleculePageIndex.open(self._db, filters)
        return snapshot[key]

    def count(self):
        index = self._native_index()
        return index.total if index is not None else super().count()

    def _native_rows(self, index, offset):
        rows = index.page(offset, self._page_size + 1)
        if rows is None:
            return None
        more = len(rows) > self._page_size
        rows = rows[:self._page_size]
        expressions = self._expr_columns()
        if expressions and (ids := sorted({row["import_batch_id"] for row in rows if row["import_batch_id"]})):
            batches = {row["id"]: row for row in db_pages(self._db, QuerySpec(
                table=TABLE_IMPORT_BATCHES, fields=("id", "source", "format"), filters={"id__in": ids},
            ))}
        else:
            batches = {}
        for row in rows:
            data = batches.get(row["import_batch_id"], {})
            for n, col in enumerate(expressions):
                row[f"__expr_{n}__"] = data.get(col.field)
        return self._attach_locations([self._row_to_dict(row, expressions) for row in rows]), more

    def fetch_window_after(self, cursor):
        if (index := self._native_index()) is not None:
            offset = index.offset_after(int(cursor[1])) if cursor is not None else 0
            if (window := self._native_rows(index, offset)) is not None:
                return window
        rows, more = super().fetch_window_after(cursor)
        return self._attach_locations(rows), more

    def fetch_window_at(self, page_index, anchor=None, anchor_page=0):
        if (index := self._native_index()) is not None:
            if (window := self._native_rows(index, max(0, int(page_index)) * self._page_size)) is not None:
                return window
        rows, more = super().fetch_window_at(page_index, anchor, anchor_page)
        return self._attach_locations(rows), more


class StrataMoleculeTable(StrataSmartTableView):
    def __init__(self, **kwargs):
        self._index = self._read_page = None
        self._query_allowed = False
        self._queryable_rows = None
        self._queryable_loaded = False
        self._failed_page = None
        self._restore_view = None
        super().__init__(**kwargs)
        self._column_flags = [(c, c.searchable, c.filterable, c.sortable) for c in self._config.columns]

    def _make_builder(self, db, config):
        if config.model_class is MoleculeRecord:
            return _CatalogQuery(db, config)
        return super()._make_builder(db, config)

    def _reset_native_snapshot(self):
        if isinstance(self._builder, _CatalogQuery):
            self._builder.reset_native_snapshot()

    def _new_generation(self):
        super()._new_generation()
        self._reset_native_snapshot()

    def ensure_viewport_filled(self, force=False):
        self._reset_native_snapshot()
        return super().ensure_viewport_filled(force=force)

    def set_library(self, index, query_allowed: bool) -> None:
        self._index = index
        self._query_allowed = bool(query_allowed)
        self._queryable_rows = None
        self._queryable_loaded = False
        self.refresh_preserving_view()

    def clear_filters(self) -> None:
        self._builder.set_filters(list(self._config.default_filters))
        self._builder.remove_search()
        self._update_control_summaries()
        self.refresh()

    def _library_in_scope(self) -> bool:
        if self._index is None or not self._index.total or self._builder._external_clauses:
            return False
        for spec in self._builder._all_filters():
            if spec.field not in _SHARED_FIELDS:
                return False
            if spec.field not in _TEXT_FIELDS and not _matches(getattr(ShardMolecule, spec.field), spec):
                return False
        return True

    def _sync_library_controls(self, restricted: bool) -> None:
        mixed = self._library_in_scope()
        if restricted:
            self._builder.set_sort([])
            self._builder.remove_search()
            for spec in self._builder.active_filters:
                if spec.field in _TEXT_FIELDS:
                    self._builder.remove_filter(spec.field)
        for column, search, filterable, sort in self._column_flags:
            column.searchable = not restricted and search
            column.filterable = not restricted and filterable
            column.sortable = not restricted and sort
            if mixed and column.field in {"id", "container_id", "shard_index"}:
                column.searchable = column.filterable = False
                if column.field != "id":
                    column.sortable = not restricted
        self.setToolTip(
            f"Library search, filters and sorting are available up to {QUERY_ROW_LIMIT:,} records "
            f"and {QUERY_BYTE_LIMIT >> 20} MiB of structures." if restricted else ""
        )
        self._sync_header()

    def refresh(self, reset_page=True) -> None:
        self._read_page = None
        self._restore_view = None
        restricted = self._library_in_scope() and (
            not self._query_allowed or (self._queryable_loaded and self._queryable_rows is None)
        )
        if hasattr(self, "_column_flags"):
            self._sync_library_controls(restricted)
        if not self._library_in_scope():
            super().refresh(reset_page)
            return

        scroll = self.view.verticalScrollBar().value() if not reset_page else 0
        selected = self._selected_object_ids() if not reset_page else set()
        self._new_generation()
        generation = self._generation
        self._failed_page = None
        self._infinite_pages.clear()
        self._infinite_page_cursors.clear()
        self._infinite_frontier_page = self._infinite_loaded_end = self._infinite_total_hint = 0
        self._infinite_has_more = False
        self._infinite_total_exact = True
        self._model.load_data([], 0, 1)
        if generation != self._generation:
            return
        self.view.verticalScrollBar().setValue(0)
        index = self._index
        query_allowed = self._query_allowed
        cached_loaded = self._queryable_loaded
        cached_rows = self._queryable_rows
        builder = copy(self._builder)
        builder._external = dict(builder._external)
        builder._external_clauses = dict(builder._external_clauses)
        filters = tuple(spec for spec in builder._all_filters() if spec.field in _TEXT_FIELDS)
        sorts = tuple(builder.active_sorts)
        search = builder._search_text
        search_fields = tuple(field for field in builder._search_fields if field in _TEXT_FIELDS)

        def shard_dict(row):
            entry = builder._row_to_dict(row)
            entry["id"] = row.display_id
            return entry

        def load():
            catalog_count = builder.count()
            needs_query = bool(filters or sorts or search)
            loaded_now = None
            if query_allowed and needs_query:
                queryable = cached_rows if cached_loaded else _query_rows(index)
                if not cached_loaded:
                    loaded_now = (index, queryable)
                if queryable is not None:
                    records = [row for row in queryable
                               if all(_matches(getattr(row, spec.field), spec) for spec in filters)
                               and (not search or any(_like(getattr(row, key), f"%{search}%")
                                                      for key in search_fields))]
                    if catalog_count > QUERY_ROW_LIMIT:
                        raise ValueError("Narrow the catalog records before sorting a mixed library.")
                    builder.set_page_size(max(1, catalog_count))
                    catalog_rows, _ = builder.fetch_window_after(None)
                    rows = [*catalog_rows, *map(shard_dict, records)]
                    for sort in reversed(sorts):
                        def value(row, field=sort.field):
                            item = row[field] if field in {"id", "container_id", "shard_index"} else row["__cursor_values__"].get(field)
                            return (item is not None, item)
                        rows.sort(key=value, reverse=sort.descending)
                    return len(rows), (lambda offset, size: rows[offset:offset + size]), loaded_now

            def page(offset, size):
                first = min(size, max(0, catalog_count - offset))
                rows = builder.fetch_window_at(offset // size)[0][:first] if first else []
                if first < size:
                    rows.extend(map(shard_dict, index.page(max(0, offset - catalog_count), size - first)))
                return rows

            return catalog_count + index.total, page, loaded_now

        def ready(result):
            if generation == self._generation:
                total, read_page, loaded_now = result
                if loaded_now is not None and loaded_now[0] is self._index:
                    self._queryable_loaded = True
                    self._queryable_rows = loaded_now[1]
                    if self._queryable_rows is None:
                        self._sync_library_controls(True)
                self._infinite_total_hint, self._read_page = total, read_page
                if self._infinite_total_hint:
                    anchor = min(scroll, self._infinite_total_hint - 1)
                    page_idx = anchor // builder.page_size
                    self._restore_view = (page_idx, anchor, selected)
                    self._load_infinite_page(page_idx)

        def failed(error):
            if generation == self._generation:
                self._show_error(error)

        run_async(load, ready, failed, owner=self)

    def refresh_preserving_view(self) -> None:
        if self._library_in_scope():
            self.refresh(reset_page=False)
        else:
            self._sync_library_controls(False)
            super().refresh_preserving_view()

    def refresh_counts(self) -> bool:
        if self._library_in_scope():
            return True  # The widget publishes a new coherent index on job completion.
        self._reset_native_snapshot()
        return super().refresh_counts()

    def _on_refresh_clicked(self):
        self.refresh_clicked.emit()

    def _load_infinite_page(self, page_index: int) -> None:
        if not self._library_in_scope():
            super()._load_infinite_page(page_index)
            return
        page = self._read_page
        if page is None or self._loading_more or page_index in self._infinite_pages or page_index == self._failed_page:
            return
        size = self._builder.page_size
        offset = page_index * size
        total = self._infinite_total_hint
        if not 0 <= offset < total:
            return
        generation = self._generation
        self._loading_more = True

        def ready(rows):
            if generation == self._generation:
                self._loading_more = False
                self._store_infinite_page(page_index, (rows, offset + len(rows) < total))
                if generation != self._generation:
                    return
                self._infinite_page_cursors.clear()
                if self._restore_view is not None and self._restore_view[0] == page_index:
                    _, scroll, selected = self._restore_view
                    self._restore_view = None
                    self.view.verticalScrollBar().setValue(scroll)
                    self._restore_selected_object_ids(selected)

        def failed(error):
            if generation == self._generation:
                self._loading_more = False
                self._failed_page = page_index
                self._show_error(error)

        run_async(lambda: page(offset, size), ready, failed, owner=self)

    def _show_error(self, error):
        self.set_empty_state(f"Could not load molecules. Reload to try again. {error}")


class StrataMoleculeWidget(BoundTableWidget):
    table_class = StrataMoleculeTable
    delete_kind = "molecule"
    selectable = True
    viewer_kind = "molecule"
    viewer_source = "current"

    def __init__(self, *, runtime, config, empty_text, browse_library=True, show_locations=True, parent=None):
        self._browse_library = browse_library
        self._request = 0
        self._delete_shown_hidden = False
        if show_locations:
            position = next(i for i, column in enumerate(config.columns) if column.field == "source")
            config.columns[position:position] = [
                ColumnDef("container_id", label="Container ID", width=120, align=AlignHint.RIGHT,
                          kind=ColumnKind.INTEGER, sortable=False, searchable=False, filterable=False),
                ColumnDef("shard_index", label="Shard", width=80, align=AlignHint.RIGHT, kind=ColumnKind.INTEGER,
                          sortable=False, searchable=False, filterable=False),
            ]
        if browse_library:
            previews = MoleculePreviews(runtime, owner=self)
            column = config.column_by_field(PREVIEW_2D_COLUMN_FIELD)
            paint_catalog = column.paint_factory

            def paint(data):
                row = data.get("__raw__")
                if isinstance(row, ShardMolecule):
                    return previews.paint_structure(row.preview_key, row.structure)
                return paint_catalog(data)

            column.paint_factory = paint
        super().__init__(runtime=runtime, config=config, empty_text=empty_text, parent=parent)
        self.table.row_clicked.connect(self._load_object_in_pymol)
        self.table.refresh_clicked.connect(self.refresh)
        if browse_library:
            self.refresh()

    def _sync_delete_shown_action(self, has_library: bool) -> None:
        if has_library and not self._delete_shown_hidden:
            self.table.clear_toolbar_actions("delete_shown")
            self._delete_shown_hidden = True
        elif not has_library and self._delete_shown_hidden and self.delete_kind is not None:
            from ms_components.ms_table import ToolbarAction

            self.table.set_toolbar_actions("delete_shown", [ToolbarAction(
                label="Delete all shown…", on_click=self.delete_shown,
                tooltip="Delete every row the current filters show, on all pages",
            )])
            self._delete_shown_hidden = False

    def _load_object_in_pymol(self, molecule):
        viewer = getattr(self.window(), "viewer", None)
        if viewer is None:
            return
        if isinstance(molecule, ShardMolecule):
            viewer.show_shard_molecule(molecule)
        else:
            viewer.show_catalog_molecule(
                molecule, source=self.viewer_source, object_prefix=self.viewer_kind,
                details_kind=self.viewer_kind, orient=self.viewer_kind != "molecule",
            )

    def refresh(self):
        if not self._browse_library:
            super().refresh()
            return
        self._request += 1
        request = self._request
        make_index = self.runtime.shards.molecule_index_factory()
        builder = copy(self.table._builder)
        if isinstance(builder, _CatalogQuery):
            builder.reset_native_snapshot()
        builder._external = dict(builder._external)
        builder._external_clauses = dict(builder._external_clauses)

        def load():
            index = make_index()
            query_allowed = 0 < index.total <= QUERY_ROW_LIMIT and index.total + builder.count() <= QUERY_ROW_LIMIT
            return index, query_allowed

        def ready(result):
            if request == self._request:
                index, query_allowed = result
                self._sync_delete_shown_action(bool(index.total))
                self.table.set_library(index, query_allowed)

        def failed(error):
            if request == self._request:
                self.table._show_error(error)

        run_async(load, ready, failed, owner=self)

    def _select_rows(self, objects):
        super()._select_rows(self._catalog_records(objects))

    def _edit_rows(self, objects):
        if records := self._catalog_records(objects):
            super()._edit_rows(records)

    def delete_selected(self, objects=None):
        if objects is None:
            objects = self.table.get_selected_objects()
        shards = [row for row in objects if isinstance(row, ShardMolecule) and row.id < 1 << 64]
        if shards and QMessageBox.question(
            self, "Exclude Ligands", f"Exclude {len(shards):,} selected molecules from the screening library?"
        ) == QMessageBox.StandardButton.Yes:
            try:
                self.runtime.shards.exclude_molecules([row.id for row in shards], reason="Catalog selection")
            except Exception as error:
                QMessageBox.warning(self, "Exclude Ligands", str(error))
            else:
                self.refresh()
        if records := self._catalog_records(objects):
            super().delete_selected(records)

    def delete_shown(self, objects=None):
        if self.table._library_in_scope():
            return
        super().delete_shown(objects)

    @staticmethod
    def _catalog_records(objects):
        return [row for row in objects or () if not isinstance(row, ShardMolecule)]
