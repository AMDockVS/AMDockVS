"""Catalog feeds use the same scopes for a count and for paged reads."""
from amdockvs.core.payloads import read_placed
from amdockvs.chemistry.repository import iter_ligand_rows
from amdockvs.diversity.jobs import SelectionClusterJobParams, scope_molecule_count, scope_molecule_rows
from amdockvs.qsar.jobs import DescriptorJobParams, _iter_descriptor_batches
from test_scope_feed_agreement import _project


def test_catalog_feeds_read_the_same_active_ligands(tmp_path):
    db = _project(tmp_path)
    try:
        params = SelectionClusterJobParams(batch_size=2)
        selection = [row["id"] for row in scope_molecule_rows(db, params)]
        chemistry = [row["id"] for row in iter_ligand_rows(db, batch_size=2)]
        qsar = [item for batch in _iter_descriptor_batches(db, DescriptorJobParams(batch_size=2))
                for item in read_placed(batch["items"], "structure")]
        assert scope_molecule_count(db, params) == len(selection) == 4
        assert chemistry == selection == [row["molecule_id"] for row in qsar]
        assert {row["structure_kind"] for row in qsar} == {"sdf"}
    finally:
        db.dispose()
