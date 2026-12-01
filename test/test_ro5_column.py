"""`molecules.ro5_violations` is a VIRTUAL generated column: SQLite's count must be the
Python rule's (`_ro5_violations`), NULL descriptors included; NULL while logP or HBA is (a library
import defers them)."""
import itertools

from ms_flow.core.database import ProjectStore
from ms_flow.query import QuerySpec
from strata_seed import strata_add

from amdockvs.chemistry.filtering import _ro5_violations
from amdockvs.core.constants import TABLE_MOLECULES
from amdockvs.models.molecules import MoleculeRecord
from amdockvs.project.strata_query import strata_rows


def test_sql_count_matches_the_python_rule(tmp_path):
    store = ProjectStore.open_at(tmp_path / "project.db")
    cases = list(itertools.product((None, 300.0, 501.0), (None, 2.0, 5.5), (None, 5, 6), (None, 10, 11)))
    try:
        strata_add(store, [MoleculeRecord(mw=mw, logp=logp, hbd=hbd, hba=hba) for mw, logp, hbd, hba in cases])
        rows = strata_rows(
            store,
            QuerySpec(table=TABLE_MOLECULES, fields=("id", "ro5_violations"), order=("id",)),
        )
        got = [row["ro5_violations"] for row in rows]
    finally:
        ProjectStore.clear_cached_stores()
    want = [None if logp is None or hba is None else len(_ro5_violations({"mw": mw, "logp": logp, "hbd": hbd, "hba": hba}))
            for mw, logp, hbd, hba in cases]
    assert got == want
