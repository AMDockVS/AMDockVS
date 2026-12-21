"""Ligand libraries: MolSuite libraries (`ms_flow.library`) that hold ligands the AMDockVS way.

A library carries the AMDockVS layout mark, so it reads like a project: importing from one is
`import_project_ligands` with the library as source. Exporting is the same import the other way,
into the library in edit mode. The type decides which parts travel.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from ms_flow.api import ProjectStore, resolve_project_store
from ms_flow.library import create_library, edit_library, library_info

from amdockvs.core.constants import AMDOCKVS_APP_ID
from amdockvs.io.payloads import validate_prefilter
from amdockvs.project.interchange import import_project_ligands
from amdockvs.project.storage import LAYOUT, open_strata_storage


@dataclass(frozen=True)
class LibraryType:
    title: str
    description: str
    parts: dict = field(default_factory=dict)  # the include_* switches of `import_project_ligands`


_STRUCTURES = dict(include_original=True, include_current=True, include_descriptors=True, include_properties=True,
                   include_fingerprints=True, include_sets=False)
LIBRARY_TYPES = {
    "amdockvs.structures": LibraryType(
        "Ligand structures", "Ligands as imported and as last edited, with descriptors and properties.",
        {**_STRUCTURES, "include_preparations": False, "include_activities": False}),
    "amdockvs.prepared": LibraryType(
        "Prepared ligands", "Ligand structures with their docking preparation, ready to dock.",
        {**_STRUCTURES, "include_preparations": True, "include_activities": False}),
    "amdockvs.activities": LibraryType(
        "Ligands with activities", "Ligand structures with their measured activities, for QSAR.",
        {**_STRUCTURES, "include_preparations": False, "include_activities": True}),
}


def _library_type(type_id: str) -> LibraryType:
    try:
        return LIBRARY_TYPES[type_id]
    except KeyError:
        raise ValueError(f"{type_id!r} is not an AMDockVS library type.") from None


def create_ligand_library(name: str, type_id: str, *, folder=None, description: str = "", tags=None, catalog=None):
    """An empty ligand library of ``type_id`` (one of `LIBRARY_TYPES`), registered for AMDockVS."""
    _library_type(type_id)
    return create_library(name, app_id=AMDOCKVS_APP_ID, type_id=type_id, folder=folder, description=description,
                          tags=tags, layouts={"amdockvs": LAYOUT}, catalog=catalog)


def export_ligands(project, library: Path | str, *, molecule_ids=None, molecule_ranges=(), parts=None, prefilter=None,
                   progress=None, tally=None, catalog=None) -> int:
    """Copy the selected ligands of ``project`` (all when None) into ``library``: the parts its
    type keeps, with ``parts`` (the ``include_*`` switches of `import_project_ligands`) on top.

    One entry per InChIKey: a ligand the library has already is merged onto it (activities, missing
    properties), not added again. Returns how many entries are new."""
    # ponytail: every exported row is parsed for its key; read a stored InChIKey first if exports get slow
    policy = validate_prefilter(prefilter or {}).model_copy(update={"inchikey": True})
    chosen = {**_library_type(library_info(library)["type_id"]).parts, **(parts or {})}
    if unknown := set(chosen) - set(_STRUCTURES) - {"include_preparations", "include_activities"}:
        raise ValueError(f"Unknown parts: {', '.join(sorted(unknown))}.")
    source = ProjectStore.resolve_db_path(project) if isinstance(project, (str, Path)) else resolve_project_store(project).db_path
    with edit_library(library, catalog=catalog) as store:
        open_strata_storage(store)
        return import_project_ligands(store, source, mode="copy", molecule_ids=molecule_ids,
                                      molecule_ranges=molecule_ranges, prefilter=policy, progress=progress,
                                      tally=tally, unique=True, **chosen)
