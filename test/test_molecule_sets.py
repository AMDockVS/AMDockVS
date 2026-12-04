"""A molecule set over a Strata project: a header row in SQLite and its members in a sidecar. What
reads a set (scopes, `in_set`, listing) agrees with what was written, through deletion and repack."""
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from amdockvs.runtime import AMDockVSRuntime


def _names(rt, scope) -> set[str]:
    return {m.name for m in rt.molecules.stream(scope)}


def test_a_set_reads_back_through_deletion_exclusion_and_repack(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    library = tmp_path / "lib.smi"
    library.write_text("CCO a\nCCN b\nCCC c\nCCCl d\nCCBr e\n")
    rt = AMDockVSRuntime()
    rt.create_project(name="sets", folder=tmp_path / "project")
    try:
        rt.wait_for_jobs(rt.loader.load_ligands([library]), timeout_s=300)
        ids = {m.name: int(m.id) for m in rt.molecules.stream(rt.molecules.select(role="ligand"))}
        first = rt.molecules.create_set([ids["a"], ids["b"], ids["c"]], name="first")
        second = rt.molecules.create_set(rt.molecules.select(source=first), name="second")  # from a scope

        assert [s.name for s in rt.molecules.list_sets()] == ["second", "first"]
        assert _names(rt, rt.molecules.select(source=first)) == {"a", "b", "c"}
        assert _names(rt, rt.molecules.select(source=second)) == {"a", "b", "c"}
        assert _names(rt, rt.molecules.select(in_set=True)) == {"a", "b", "c"}
        assert _names(rt, rt.molecules.select(in_set=False)) == {"d", "e"}

        rt.molecules.set_excluded_state([ids["b"]], excluded=True, reason="manual")
        assert _names(rt, rt.molecules.select(source=first, excluded=False)) == {"a", "c"}

        rt.molecules.delete([ids["a"]])
        assert _names(rt, rt.molecules.select(source=first)) == {"b", "c"}
        assert _names(rt, rt.molecules.select(source=second)) == {"b", "c"}

        rt.repack_molecules()  # physical ids move; the members are the app's ids and stay
        assert _names(rt, rt.molecules.select(source=first)) == {"b", "c"}
        assert _names(rt, rt.molecules.select(in_set=True)) == {"b", "c"}
        assert _names(rt, rt.molecules.select(in_set=False)) == {"d", "e"}

        only = rt.molecules.create_set([ids["d"]], name="only d")
        rt.molecules.delete_set(first)  # "second" still holds b and c; d loses its only set
        rt.molecules.delete_set(only)
        assert [s.name for s in rt.molecules.list_sets()] == ["second"]
        assert _names(rt, rt.molecules.select(in_set=True)) == {"b", "c"}
        assert _names(rt, rt.molecules.select(role="ligand")) == {"c", "d", "e"}  # b is excluded, not gone
    finally:
        rt.shutdown()
