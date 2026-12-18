"""The ligand side of the one preparation-check dialog: which sections hit, and their defaults."""
from amdockvs.ui.tools.docking.prep_check import PrepCheckDialog
from test_receptor_missing_3d import receptor_studio  # noqa: F401 - shared fixture (window + studio)


def test_only_the_steps_the_run_has_not_been_told_to_do_are_asked_about(receptor_studio):
    studio = receptor_studio.studio
    gaps = {"hs": (2, ("ethanol", "ethylamine")), "3d": (1, ("phenol",))}
    studio.add_hs_ligands.setChecked(False)
    studio.build_3d_ligands.setChecked(False)
    sections, applies = studio._ligand_sections(gaps)
    assert [section.key for section in sections] == ["hs", "3d"] and len(applies) == 2
    assert sections[0].headline.startswith("2 ligands have no hydrogens")
    assert "phenol has no 3D coordinates" in sections[1].headline
    # Each section carries the settings its step would run with.
    assert all(section.extra is not None for section in sections)

    # Default: keep every ligand in the run, change nothing else.
    dialog = PrepCheckDialog(receptor_studio.window, "Prepare Ligands", sections)
    assert dialog.decisions() == {"hs": "leave", "3d": "generate"}
    dialog.deleteLater()

    studio.build_3d_ligands.setChecked(True)  # already asked for: nothing to confirm
    assert [section.key for section in studio._ligand_sections(gaps)[0]] == ["hs"]
    studio.add_hs_ligands.setChecked(True)
    assert studio._ligand_sections(gaps)[0] == []
    assert studio._ligand_sections({"hs": (0, ()), "3d": (0, ())})[0] == []
