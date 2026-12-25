"""Categorical columns store `codes.id`: every value the app writes has a code, a name round-trips
through the ORM and QuerySpec, the raw column holds the integer, and `codes` is seeded."""
import pytest
from ms_flow.core.database import ProjectStore
from ms_flow.query import QuerySpec, db_count, db_rows
from sqlalchemy import text

from amdockvs.core import vocab
from amdockvs.core.vocab import CODES
from amdockvs.diversity.clustering import CLUSTERING_METHODS
from amdockvs.docking.engines.programs import list_docking_programs
from amdockvs.models import DockingRun, MoleculeRecord, ensure_codes
from amdockvs.project.storage import configure_strata_storage
from amdockvs.qsar.modeling import SUPPORTED_QSAR_ALGORITHMS
from strata_seed import strata_add, strata_all_molecules


def _values(cls) -> set[str]:
    return {v for k, v in vars(cls).items() if k.isupper() and isinstance(v, str)}


def test_every_written_value_has_a_code():
    domains = {
        vocab.MoleculeType: "molecule_type", vocab.MoleculeUsageClass: "usage_class",
        vocab.ModelSource: "model_source", vocab.ReprType: "repr_type",
        vocab.BindingSiteSource: "binding_site_source", vocab.RunKind: "run_kind",
        vocab.ActivityKind: "activity_kind", vocab.ComplexPurpose: "complex_purpose",
        vocab.TargetState: "run_state",
        vocab.ClusteringMethod: "clustering_method", vocab.SetPurpose: "set_purpose",
    }
    for cls, domain in domains.items():
        assert _values(cls) <= set(CODES[domain]), domain
    programs = list_docking_programs()
    assert {p.docking_engine for p in programs} | {p.key for p in programs if p.key != "autodock"} <= set(CODES["engine"])
    assert set(SUPPORTED_QSAR_ALGORITHMS) <= set(CODES["qsar_algorithm"])
    assert set(CLUSTERING_METHODS) <= set(CODES["clustering_method"])
    ids = [i for names in CODES.values() for i in names.values()]
    assert len(ids) == len(set(ids)) and 0 not in ids


def test_a_code_round_trips_and_the_table_is_seeded(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db", storage_mode="strata")
    try:
        configure_strata_storage(store)
        with store.get_session() as session:
            session.add_all([
                DockingRun(run_id="r1", engine="vina", run_kind="screening"),
                DockingRun(run_id="r2", engine="gnina", run_kind="redocking"),
            ])
            session.commit()
            raw = [r[0] for r in session.connection().execute(text("SELECT run_kind FROM amd_docking_runs ORDER BY id"))]
            seeded = session.connection().execute(text("SELECT COUNT(*) FROM amd_codes")).scalar()
        assert raw == [CODES["run_kind"]["screening"], CODES["run_kind"]["redocking"]]
        assert seeded == sum(map(len, CODES.values()))
        ensure_codes(store)  # idempotent at every open
        rows = db_rows(store, QuerySpec(table="amd_docking_runs", fields=("run_kind",), order=("id",)))
        assert [r["run_kind"] for r in rows] == ["screening", "redocking"]
        assert db_count(store, QuerySpec(table="amd_docking_runs", filters={"run_kind": "screening"})) == 1
        with pytest.raises(Exception, match="run_kind code"), store.get_session() as session:
            session.add(DockingRun(run_id="r3", engine="vina", run_kind="nonsense"))
            session.commit()

        # Domain molecule DTOs persist categorical strings through Strata containers
        strata_add(store, MoleculeRecord(name="ref", usage_class="reference"), MoleculeRecord(name="gen", usage_class="general"))
        assert [m.usage_class for m in strata_all_molecules(store)] == ["reference", "general"]
    finally:
        ProjectStore.clear_cached_stores()
