"""Strata-only catalog layout: zero SQLite domain content tables, typed molecule containers under
`data/`, safe no-op index helpers, and container-level `role_mask` pruning for role-scoped reads."""
import os
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from ms_flow.core.data import catalog

from amdockvs.core.vocab import MoleculeType
from amdockvs.models import CONTENT_MODELS, CONTROL_MODELS
from amdockvs.models.molecules import (
    drop_deferred_indexes,
    ensure_molecule_indexes,
    molecule_indexes_ready,
)
from amdockvs.project.strata_store import (
    MOLECULE_COLLECTIONS,
    ROLE_BOTH,
    ROLE_LIGAND,
    ROLE_RECEPTOR,
    StrataMoleculeStore,
)
from amdockvs.runtime import AMDockVSRuntime


EXPECTED_MS_TABLES = {
    "_schema_versions",
    "ms_project_meta",
    "ms_locations",
    "ms_collections",
    "ms_collection_versions",
    "ms_containers",
    "ms_payloads",
    "ms_payload_dicts",
    "ms_artifacts",
    "ms_relations",
}
EXPECTED_CONTROL_TABLES = {
    "amd_codes",
    "amd_import_batches",
    "amd_docking_runs",
    "amd_qsar_models",
    "amd_clustering_runs",
    "amd_molecule_sets",
}


def _tables(rt) -> set[str]:
    with rt.workspace.project_db.engine.connect() as conn:
        return {
            row[0]
            for row in conn.exec_driver_sql(
                "SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%'"
            )
        }


def test_strata_catalog_layout_has_zero_domain_tables_and_typed_molecule_containers(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    library = tmp_path / "lib.smi"
    library.write_text("CCO a\nc1ccccc1O b\nCC(=O)Nc1ccc(O)cc1 c\n")
    receptor = tmp_path / "rec.pdb"
    receptor.write_text(
        "ATOM      1  N   MET A   1      11.104  13.207  10.147  1.00 20.00           N\n"
        "ATOM      2  CA  MET A   1      12.560  13.100  10.350  1.00 20.00           C\n"
        "END\n"
    )
    rt = AMDockVSRuntime()
    project_dir = tmp_path / "project"
    project = rt.create_project(name="strata-layout", folder=project_dir)
    try:
        db = rt.workspace.project_db
        assert {m.__tablename__ for m in CONTROL_MODELS} == EXPECTED_CONTROL_TABLES
        assert _tables(rt) == (EXPECTED_MS_TABLES | EXPECTED_CONTROL_TABLES)
        assert not (_tables(rt) & {m.__tablename__ for m in CONTENT_MODELS})
        assert molecule_indexes_ready(db) is True

        jobs = [
            *rt.loader.load_ligands([library], primary_context="reference", executor_name="thread"),
            *rt.loader.load_receptors([receptor], executor_name="thread"),
        ]
        rt.wait_for_jobs(jobs, timeout_s=300)

        # Delivery adds one small receipt ledger, with domain rows still outside SQLite.
        assert list((project_dir / "data" / "molecules" / "small").rglob("*.arrows"))
        assert list((project_dir / "data" / "molecules" / "proteins").rglob("*.arrows"))
        assert _tables(rt) == (EXPECTED_MS_TABLES | EXPECTED_CONTROL_TABLES | {"ms_commits"})
        assert StrataMoleculeStore(db).count(role_mask_any=ROLE_LIGAND) == 3
        assert StrataMoleculeStore(db).count(role_mask_any=ROLE_RECEPTOR) == 1

        # Legacy index helpers are safe no-ops and reopen preserves the Strata-only layout.
        drop_deferred_indexes(db)
        ensure_molecule_indexes(db)
        assert molecule_indexes_ready(db) is True
        rt.close_project()
        rt.open_project(project.id)
        reopened = rt.workspace.project_db
        assert _tables(rt) == (EXPECTED_MS_TABLES | EXPECTED_CONTROL_TABLES | {"ms_commits"})
        assert StrataMoleculeStore(reopened).count(role_mask_any=ROLE_LIGAND) == 3
        assert StrataMoleculeStore(reopened).count(role_mask_any=ROLE_RECEPTOR) == 1
    finally:
        rt.close_project()


def test_role_scopes_prune_typed_containers_by_role_mask(tmp_path, monkeypatch):
    """In Strata-only mode, role-scoped queries prune unrelated typed molecule containers via
    container-level `role_mask` bitmasks in `ms_containers` without scanning other molecule types."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    rt = AMDockVSRuntime()
    rt.create_project(name="role-pruning", folder=tmp_path / "project")
    try:
        db = rt.workspace.project_db
        mols = StrataMoleculeStore(db)
        mols.append(
            [{"name": f"lig_{i}", "smiles": "CCO", "record": f"L{i}".encode()} for i in range(4)],
            molecule_type=MoleculeType.SMALL_MOLECULE,
            role_mask=ROLE_LIGAND,
        )
        prot_ids = mols.append(
            [{"name": f"prot_{i}", "format": "pdb", "record": f"P{i}".encode()} for i in range(2)],
            molecule_type=MoleculeType.PROTEIN,
            role_mask=ROLE_RECEPTOR,
        )

        small_col = MOLECULE_COLLECTIONS[MoleculeType.SMALL_MOLECULE][0]
        prot_col = MOLECULE_COLLECTIONS[MoleculeType.PROTEIN][0]
        small_ver = catalog.active_version_id(db, small_col)
        prot_ver = catalog.active_version_id(db, prot_col)

        # Receptor queries skip small-molecule containers; ligand queries skip protein containers.
        assert list(catalog.files(db, catalog.shard_spec(role=small_col, generation_id=small_ver), role_mask_any=ROLE_RECEPTOR)) == []
        assert len(list(catalog.files(db, catalog.shard_spec(role=small_col, generation_id=small_ver), role_mask_any=ROLE_LIGAND))) == 1
        assert list(catalog.files(db, catalog.shard_spec(role=prot_col, generation_id=prot_ver), role_mask_any=ROLE_LIGAND)) == []
        assert len(list(catalog.files(db, catalog.shard_spec(role=prot_col, generation_id=prot_ver), role_mask_any=ROLE_RECEPTOR))) == 1

        assert mols.count(role_mask_any=ROLE_LIGAND) == 4
        assert mols.count(role_mask_any=ROLE_RECEPTOR) == 2

        # Promoting a protein to ROLE_BOTH makes its container visible to ligand queries too.
        mols.set_roles({prot_ids[0]: ROLE_BOTH})
        assert len(list(catalog.files(db, catalog.shard_spec(role=prot_col, generation_id=prot_ver), role_mask_any=ROLE_LIGAND))) == 1
        assert mols.count(role_mask_any=ROLE_LIGAND) == 5
        assert mols.count(role_mask_any=ROLE_RECEPTOR) == 2
        assert _tables(rt) == (EXPECTED_MS_TABLES | EXPECTED_CONTROL_TABLES)
    finally:
        rt.close_project()


def test_catalog_pages_read_only_the_requested_shards_and_apply_overlays(tmp_path, monkeypatch):
    from ms_components.ms_table import FilterOperator, FilterSpec
    from ms_flow.core.data import container
    from ms_flow.core.database import ProjectStore

    from amdockvs.models import MoleculeRecord
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.ui.catalog.common import batch_columns
    from amdockvs.ui.catalog.strata_molecules import _CatalogQuery, molecule_table_config

    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(db)
        store = StrataMoleculeStore(db)
        for start in range(0, 3072, 1024):
            store.append_records([{"name": f"mol-{i}"} for i in range(start, start + 1024)])
        config = molecule_table_config(
            batch_columns(MoleculeRecord), page_size=20,
            default_filters=[
                FilterSpec("is_ligand", FilterOperator.EQ, True),
                FilterSpec("excluded", FilterOperator.EQ, False),
            ],
        )
        builder = _CatalogQuery(db, config)
        calls = []
        read_table = container.read_table

        def tracked(path, info, entries, columns=None, **options):
            entries = list(entries)
            calls.extend((path, entry["shard"]) for entry in entries
                         if (info.get("app") or {}).get("molecule_type"))
            return read_table(path, info, entries, columns, **options)

        monkeypatch.setattr(container, "read_table", tracked)
        assert builder.count() == 3072
        assert calls == []
        page, more = builder.fetch_window_at(100)
        assert more and [row["id"] for row in page] == list(range(2001, 2021))
        assert len(calls) == 1
        page, more = builder.fetch_window_after(builder.cursor_of(page[-1]))
        assert more and [row["id"] for row in page] == list(range(2021, 2041))

        store.update([{"id": 1025, "n_atoms": 4}, {"id": 1026, "logp": 1.5}])
        calls.clear()
        assert builder.count() == 3072
        assert calls == []  # descriptor-only state leaves the visibility facets valid
        page, _ = builder.fetch_window_at(51)
        assert page[4]["__raw__"].n_atoms == 4

        store.update([{"id": 1025, "excluded": True}])
        calls.clear()
        assert builder.count() == 3071
        assert calls == []  # the dense shard can count its updated facet by ID
        store.delete([1026])
        store.set_roles({1027: ROLE_RECEPTOR})
        calls.clear()
        assert builder.count() == 3069
        assert len(set(calls)) == 1  # recompute only the affected shard
        page, _ = builder.fetch_window_at(100)
        assert [row["id"] for row in page] == list(range(2004, 2024))
        assert len(set(calls)) == 2

        from amdockvs.project.molecule_pages import MoleculePageIndex

        opened = []
        open_index = MoleculePageIndex.open

        def track_index(*args):
            opened.append(True)
            return open_index(*args)

        monkeypatch.setattr(MoleculePageIndex, "open", staticmethod(track_index))
        builder.reset_native_snapshot()
        assert builder.count() == 3069
        builder.fetch_window_at(1)
        builder.fetch_window_at(100)
        assert len(opened) == 1
        builder.reset_native_snapshot()
        assert builder.count() == 3069 and len(opened) == 2

        store.append_records([{"id": 3074, "name": "later"}, {"id": 3073, "name": "earlier"}])
        builder.reset_native_snapshot()
        from amdockvs.project import table_reads
        # ids appended out of order: no page index answers, the table falls back to SQL
        assert table_reads.read(builder._db, table_reads.native_total, *builder._native_key()) is None
        assert builder.count() == 3071
        page, more = builder.fetch_window_at(153)
        assert not more and [row["id"] for row in page[-4:]] == [3071, 3072, 3073, 3074]
    finally:
        db.disconnect()


def test_flag_filter_as_integer_is_a_bitset_and_its_short_page_reads_only_its_shards(tmp_path, monkeypatch):
    """The tables filter has_3d as ``= 1``: that is the cached flag bitset, not a column scan, and
    a page shorter than the page size reads the shards holding its rows, not every empty one."""
    from ms_components.ms_table import FilterOperator, FilterSpec
    from ms_flow.core.data import container
    from ms_flow.core.database import ProjectStore

    from amdockvs.models import MoleculeRecord
    from amdockvs.molecules import scope_ids
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.ui.catalog.common import batch_columns
    from amdockvs.ui.catalog.strata_molecules import _CatalogQuery, molecule_table_config

    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(db)
        store = StrataMoleculeStore(db)
        for start in range(0, 4096, 1024):
            store.append_records([{"name": f"mol-{i}"} for i in range(start, start + 1024)])
        store.update([{"id": 5, "has_3d": True}, {"id": 3000, "has_3d": True}])
        config = molecule_table_config(batch_columns(MoleculeRecord), page_size=20, default_filters=[
            FilterSpec("excluded", FilterOperator.EQ, False), FilterSpec("has_3d", FilterOperator.EQ, 1),
        ])
        builder = _CatalogQuery(db, config)
        where = scope_ids.where
        monkeypatch.setattr(scope_ids, "where", lambda rest: where(rest) if not rest else pytest.fail(f"scan {rest}"))
        calls = []
        read_table = container.read_table

        def tracked(path, info, entries, columns=None, **options):
            entries = list(entries)
            calls.extend((path, entry["shard"]) for entry in entries
                         if (info.get("app") or {}).get("molecule_type"))
            return read_table(path, info, entries, columns, **options)

        assert builder.count() == 2
        monkeypatch.setattr(container, "read_table", tracked)
        page, more = builder.fetch_window_at(0)
        assert not more and [row["id"] for row in page] == [5, 3000]
        assert len(set(calls)) == 2
    finally:
        db.disconnect()


def test_roles_and_sets_survive_moved_physical_ids(tmp_path, monkeypatch):
    """Role overrides and set members are stored by sequential id: when a repack moves the
    physical ``entity_id``s, they still resolve to the same molecules."""
    from amdockvs.project import strata_store
    from amdockvs.project.strata_store import MoleculeSetStore

    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    rt = AMDockVSRuntime()
    rt.create_project(name="moved-ids", folder=tmp_path / "project")
    try:
        db = rt.workspace.project_db
        mols = StrataMoleculeStore(db)
        ids = mols.append([{"name": f"lig_{i}", "smiles": "CCO", "record": f"L{i}".encode()} for i in range(4)],
                          molecule_type=MoleculeType.SMALL_MOLECULE, role_mask=ROLE_LIGAND)
        physical = {r["id"]: r["entity_id"] for r in mols.iter_molecules(columns=("id",))}
        mols.set_roles({physical[ids[0]]: ROLE_BOTH})  # a physical handle from a page
        mols.update([{"id": ids[1], "is_receptor": True}])
        sid = MoleculeSetStore(db).create("hits", [physical[ids[2]], ids[3]])

        real = strata_store.pack_entity_id
        monkeypatch.setattr(strata_store, "pack_entity_id", lambda c, s, r: real(c + 7, s, r))
        moved = {r["id"]: r["entity_id"] for r in mols.iter_molecules(columns=("id",))}
        assert set(moved) == set(ids) and not set(moved.values()) & set(physical.values())

        receptors = {r["id"] for r in mols.iter_molecules(role_mask_any=ROLE_RECEPTOR)}
        assert receptors == {ids[0], ids[1]}
        assert sorted(MoleculeSetStore(db).members(sid)) == sorted([ids[2], ids[3]])
    finally:
        rt.close_project()

def test_type_filter_and_a_bitset_clause_keep_the_catalog_off_duckdb(tmp_path, monkeypatch):
    """The DS pushes ``molecule_type`` and an "unprepared" clause: both are answered by the page
    index and id bitsets; the SQL path must never run (it froze the GUI on a 3.8M library)."""
    from ms_components.ms_table import FilterOperator, FilterSpec
    from ms_flow.core.database import ProjectStore
    from ms_flow.query import QuerySpec
    from ms_flow.strata import IdSet

    from amdockvs.core.constants import TABLE_MOLECULES
    from amdockvs.models import MoleculeRecord
    from amdockvs.molecules import scope_ids
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.project.strata_query import StrataScope
    from ms_flow.table import lit
    from amdockvs.ui.catalog.common import batch_columns
    from amdockvs.ui.catalog.strata_molecules import _CatalogQuery, molecule_table_config
    from amdockvs.ui.catalog.strata_query_builder import StrataQueryBuilder

    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(db)
        store = StrataMoleculeStore(db)
        for start in range(0, 2048, 1024):
            store.append_records([{"name": f"mol-{i}"} for i in range(start, start + 1024)])

        def sql_path(*_args, **_kwargs):
            raise AssertionError("fell back to the table plan")

        for name in ("count", "fetch_window_at", "fetch_window_after"):
            monkeypatch.setattr(StrataQueryBuilder, name, sql_path)
        relations = {"a": IdSet.from_ids([5, 6, 7, 2000]), "b": IdSet.from_ids([6, 7, 2000, 2001])}
        monkeypatch.setattr(scope_ids, "relation_ids", lambda _db, spec: relations[spec])

        builder = _CatalogQuery(db, molecule_table_config(batch_columns(MoleculeRecord), page_size=20))
        builder.set_filters([
            FilterSpec("is_ligand", FilterOperator.EQ, True),
            FilterSpec("excluded", FilterOperator.EQ, False),
            FilterSpec("molecule_type", FilterOperator.EQ, "small_molecule"),
        ])
        builder.set_external_clause("prep", StrataScope(lit(True), not_in_all=("a", "b")))
        assert builder.count() == 2045  # out: what both specs select (6, 7, 2000)
        page, more = builder.fetch_window_at(0)
        assert more and [row["id"] for row in page] == [*range(1, 6), *range(8, 23)]

        def spec(**filters):
            return QuerySpec(table=TABLE_MOLECULES, fields=("id",), filters={"is_ligand": True, **filters})

        assert scope_ids.count(db, spec(molecule_type="small_molecule", molecule_type__in=["small_molecule"])) == 2048
        assert scope_ids.count(db, spec(molecule_type="small_molecule", molecule_type__in=["protein"])) == 0
        assert scope_ids.count(db, spec(molecule_type__in=["protein", "small_molecule"])) == 2048
    finally:
        db.disconnect()


def test_flag_bitsets_follow_a_running_job_by_patching_what_it_wrote(tmp_path, monkeypatch):
    """A job's chunk writes a run: the flag bitsets patch its ids in, equal to a full rebuild."""
    from ms_flow.core.database import ProjectStore

    from amdockvs.molecules import scope_ids
    from amdockvs.project.storage import configure_strata_storage

    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(db)
        store = StrataMoleculeStore(db)
        store.append_records([{"name": f"mol-{i}"} for i in range(2000)])
        store.update([{"id": 5, "has_3d": True}, {"id": 7, "has_3d": True}])
        assert scope_ids.flag_ids(db, "has_3d", True).count() == 2
        store.update([{"id": 7, "has_3d": False}, {"id": 1500, "has_3d": True}])
        patch, hits = scope_ids._patched, []
        monkeypatch.setattr(scope_ids, "_patched", lambda *a: hits.append(sets := patch(*a)) or sets)
        patched = {value: scope_ids.flag_ids(db, "has_3d", value).ids().tolist() for value in (True, False)}
        scope_ids._flags.clear()
        rebuilt = {value: scope_ids.flag_ids(db, "has_3d", value).ids().tolist() for value in (True, False)}
        assert hits and hits[0] is not None  # patched, not rebuilt
        assert patched == rebuilt and patched[True] == [5, 1500]
    finally:
        db.disconnect()


def test_a_column_scan_gives_the_rows_it_found_before_it_ends(tmp_path):
    """While a column filter scans the shards, the table can show the first page of what it found
    so far (the 'Filtering…' poll); the page that lands at the end is the same rows, complete."""
    from ms_components.ms_table import FilterOperator, FilterSpec
    from ms_flow.core.database import ProjectStore

    from amdockvs.models import MoleculeRecord
    from amdockvs.project.molecule_pages import MoleculePageIndex
    from amdockvs.project.storage import configure_strata_storage
    from amdockvs.ui.catalog.common import batch_columns
    from amdockvs.ui.catalog.strata_molecules import _CatalogQuery, molecule_table_config

    db = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(db)
        store = StrataMoleculeStore(db)
        for start in range(0, 4096, 1024):
            store.append_records([{"name": f"mol-{i}"} for i in range(start, start + 1024)])
        config = molecule_table_config(batch_columns(MoleculeRecord), page_size=20, default_filters=[
            FilterSpec("excluded", FilterOperator.EQ, False), FilterSpec("name", FilterOperator.EQ, "mol-3000"),
        ])
        builder = _CatalogQuery(db, config)
        builder.reset_native_snapshot()
        seen = []
        scan = MoleculePageIndex.ids

        def watched(self, *args, progress=None, **options):
            def told(done, total, found):
                progress(done, total, found)
                seen.append(builder.scan_progress(builder._native_snapshot))
            return scan(self, *args, progress=told, **options)

        MoleculePageIndex.ids = watched
        try:
            assert builder.count() == 1
        finally:
            MoleculePageIndex.ids = scan
        names = [[row["name"] for row in rows] for _done, _total, rows in seen]
        assert names[0] == [] and names[-1] == ["mol-3000"]  # empty until its shard was read
        assert [row["name"] for row in builder.fetch_window_at(0)[0]] == ["mol-3000"]
        assert builder.scan_progress(builder._native_snapshot) is None  # no scan runs any more
    finally:
        db.disconnect()
