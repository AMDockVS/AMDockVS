"""Representations and fingerprints live in their own containers (no payloads): one per
fingerprint kind, a group per representation type; a structure change clears them, a deletion
drops them."""
from __future__ import annotations

from ms_flow.core.database.project import ProjectStore

from amdockvs.project.deletion import clear_derived, delete_molecules
from amdockvs.project.storage import configure_strata_storage
from amdockvs.project.strata_store import FingerprintStore, MoleculeRepresentationStore
from amdockvs.models import MoleculeRecord
from strata_seed import strata_add


def test_kinds_are_apart_and_follow_the_molecule(tmp_path):
    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        configure_strata_storage(db)
        strata_add(db, [MoleculeRecord(id=i, name=f"m{i}", is_ligand=True) for i in (1, 2, 3)])
        fps, reps = FingerprintStore(db), MoleculeRepresentationStore(db)
        fps.upsert([{"molecule_id": i, "fp_type": "ecfp4", "nbits": 8, "radius": 2, "fp_binary": b"0101"} for i in (1, 2, 3)]
                   + [{"molecule_id": 1, "fp_type": "maccs", "nbits": 167, "fp_binary": b"1"}])
        reps.upsert([{"molecule_id": i, "repr_type": "inchikey", "value": f"K{i}"} for i in (1, 2, 3)]
                    + [{"molecule_id": 2, "repr_type": "sequence_aa", "value": "MKV"}])

        assert fps.kinds() == [("ecfp4", 8, 2), ("maccs", 167, -1)]
        assert [r["molecule_id"] for r in fps.list(fp_type="ecfp4", nbits=8, radius=2)] == [1, 2, 3]
        assert fps.list(fp_type="maccs", filter_radius=True)[0]["radius"] is None
        assert reps.list(molecule_id=2, repr_type="sequence_aa")[0]["value"] == "MKV"

        clear_derived(db, [1])  # a new structure: what was computed from the old one stops counting
        assert [r["molecule_id"] for r in fps.list()] == [2, 3]
        assert {r["molecule_id"] for r in reps.list()} == {2, 3}

        delete_molecules(db, [2])
        assert [r["molecule_id"] for r in fps.list()] == [3]
        assert reps.list() == [{"molecule_id": 3, "repr_type": "inchikey", "value": "K3"}]
    finally:
        db.dispose()


def test_legacy_and_packed_fingerprints_can_share_a_table(tmp_path):
    from amdockvs.qsar.features import fingerprint_matrix

    db = ProjectStore.open_at(tmp_path / "project.db")
    try:
        store = FingerprintStore(db)
        store._table("ecfp4", 9, 2).write("bits", {"id": [1], "fp_binary": [b"100000001"]})
        store.upsert([{"molecule_id": 2, "fp_type": "ecfp4", "radius": 2, "nbits": 9,
                       "fp_binary": b"100000001"}])
        saved = store.list(fp_type="ecfp4", radius=2, nbits=9)
        assert [row["fp_binary"] for row in saved] == [b"100000001", b"\x80\x80"]
        matrix = fingerprint_matrix(db, [1, 2], radius=2, nbits=9)
        assert [bits.tolist() for bits in matrix.values()] == [[1, 0, 0, 0, 0, 0, 0, 0, 1]] * 2
    finally:
        db.dispose()
