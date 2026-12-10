"""Each tool's count and feed come from the same `scope_spec`.

This is the §1 guardrail: if `db_count(scope_spec(p))` and the number of rows the feed emits
diverge, `total_chunks` is mis-declared — and over-declaring leaves the job never completing.
Each tool exposes ONE function (`scope_spec`); counting and iterating are ms_flow's `db_count` /
`db_pages`, not per-tool wrappers.
"""
from pathlib import Path

from ms_flow.core.database.project import ProjectStore
from strata_seed import seed_structure, strata_add

from amdockvs.binding_sites.jobs import P2RankPredictionParams
from amdockvs.binding_sites.jobs import scope_spec as pockets_scope_spec
from amdockvs.chemistry import repository as chemistry_repo
from amdockvs.chemistry.jobs import LigandChemistryJobParams, _iter_ligand_chemistry_batches
from amdockvs.docking.preparation.jobs import PreparationJobParams
from amdockvs.docking.preparation.jobs import scope_spec as preparation_scope_spec
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.strata_query import strata_count
from amdockvs.qsar.jobs import DescriptorJobParams, _iter_descriptor_batches
from amdockvs.qsar.jobs import scope_spec as qsar_scope_spec


def _project(tmp_path, *, ligands=5, receptors=2):
    store = ProjectStore.open_at(tmp_path / "project.db")
    added = strata_add(
        store,
        *[
            MoleculeRecord(
                name=f"lig_{i}", is_ligand=True, source_index=i,
                has_3d=True,
                excluded=(i == 0),  # one excluded: the scope has to discount it
            )
            for i in range(ligands)
        ],
        *[
            MoleculeRecord(
                name=f"rec_{i}", is_receptor=True,
                has_3d=True,
            )
            for i in range(receptors)
        ],
    )
    for molecule in added if isinstance(added, list) else [added]:
        seed_structure(store, molecule.id, "mol\n\n\nM  END\n", "sdf", slot="stored")
    return store


def test_chemistry_count_matches_its_feed(tmp_path):
    store = _project(tmp_path)
    params = LigandChemistryJobParams(operation="protonate", batch_size=2)
    spec = chemistry_repo.scope_spec(role_flag="is_ligand", filters=params.ligand_filters)
    fed = sum(
        len(chunk["rows"])
        for chunk in _iter_ligand_chemistry_batches(
            project_db=store, params=params
        )
    )
    assert strata_count(store, spec) == fed == 4  # 5 ligands - 1 excluded
    store.dispose()


def test_qsar_count_matches_its_feed(tmp_path):
    store = _project(tmp_path)
    params = DescriptorJobParams(batch_size=2, only_missing=False, compute_fingerprints=False)
    fed = sum(len(chunk["items"]) for chunk in _iter_descriptor_batches(store, params))
    assert strata_count(store, qsar_scope_spec(params)) == fed == 4
    store.dispose()


def test_preparation_count_is_a_ceiling_not_a_total(tmp_path):
    # The feed also drops in Python whatever is already prepared *on disk*, so the count is a
    # ceiling. That is why this job does not declare total_chunks: over-declaring would hang it.
    store = _project(tmp_path)
    spec = preparation_scope_spec(PreparationJobParams(engine="ad4"), entity_kind="ligand")
    assert strata_count(store, spec) == 4
    store.dispose()


def test_pockets_count_matches_its_scope(tmp_path):
    store = _project(tmp_path)
    params = P2RankPredictionParams(run_id="r", p2rank_command="p2rank", java_command="java")
    assert strata_count(store, pockets_scope_spec(params)) == 2
    store.dispose()
