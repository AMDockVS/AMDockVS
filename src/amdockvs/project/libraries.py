"""Ligand libraries: MolSuite libraries (`ms_flow.library`) that hold ligands the AMDockVS way.

A library carries the AMDockVS layout mark, so it reads like a project: importing from one is
`import_project_ligands` with the library as source. Exporting is the same import the other way,
into the library in edit mode. The type decides which parts travel.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from ms_flow.api import ProjectStore, resolve_project_store
from ms_flow.library import create_library, edit_library, library_info, record_use
from ms_flow.strata import IdSet

from amdockvs.core.constants import AMDOCKVS_APP_ID
from amdockvs.io.payloads import validate_prefilter
from amdockvs.project.interchange import import_project_ligands, import_project_receptors
from amdockvs.project.molecule_schema import ROLE_LIGAND, ROLE_RECEPTOR, ROLE_REFERENCE
from amdockvs.project.storage import LAYOUT, open_strata_storage
from amdockvs.project.strata_store import LIGAND_FAMILIES, LigandPrepStore, StrataMoleculeStore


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
    "amdockvs.qsar_models": LibraryType(
        "QSAR models", "Fitted QSAR models with the ligands and activities they were trained on.",
        {**_STRUCTURES, "include_preparations": False, "include_activities": True}),
    "amdockvs.receptors": LibraryType(
        "Receptors", "Receptor structures with their binding sites (flexible residues too) and docking preparations.",
        dict(include_original=True, include_current=True, include_sites=True, include_preparations=True,
             include_complexes=True)),
}
QSAR_MODELS, RECEPTORS = "amdockvs.qsar_models", "amdockvs.receptors"
LIGAND_TYPES = tuple(k for k in LIBRARY_TYPES if k not in (QSAR_MODELS, RECEPTORS))  # what ligands are exported to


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


MARKS = ("active", "keep", "drop")  # only the active ligands; all, excluded ones marked; all, unmarked


def export_ligands(project, library: Path | str, *, molecule_ids=None, molecule_ranges=(), parts=None, prefilter=None,
                   marks: str = "active", progress=None, tally=None, catalog=None) -> int:
    """Copy the selected ligands of ``project`` (all when None) into ``library``: the parts its
    type keeps, with ``parts`` (the ``include_*`` switches of `import_project_ligands`) on top.

    ``marks``: ``active`` takes only what passed every step: not excluded and, with the docking
    preparation chosen, prepared. ``keep`` takes all, the excluded ones still excluded in the
    library; ``drop`` takes all, none excluded.

    One entry per InChIKey: a ligand the library has already is merged onto it (activities, missing
    properties), not added again. Returns how many entries are new."""
    # ponytail: every exported row is parsed for its key; read a stored InChIKey first if exports get slow
    policy = validate_prefilter(prefilter or {}).model_copy(update={"inchikey": True})
    if (type_id := library_info(library)["type_id"]) not in LIGAND_TYPES:
        raise ValueError(f"Ligands are not exported to a {_library_type(type_id).title} library.")
    chosen = {**LIBRARY_TYPES[type_id].parts, **(parts or {})}
    if unknown := set(chosen) - set(_STRUCTURES) - {"include_preparations", "include_activities"}:
        raise ValueError(f"Unknown parts: {', '.join(sorted(unknown))}.")
    if marks not in MARKS:
        raise ValueError(f"marks is one of {', '.join(MARKS)}, not {marks!r}.")
    source = _db_path(project)
    if marks == "active":
        molecule_ids = _active(source, molecule_ids, molecule_ranges, prepared=chosen["include_preparations"])
        molecule_ranges = ()
    with edit_library(library, catalog=catalog) as store:
        open_strata_storage(store)
        return import_project_ligands(store, source, mode="copy", molecule_ids=molecule_ids,
                                      molecule_ranges=molecule_ranges, prefilter=policy, progress=progress,
                                      tally=tally, unique=True, include_marks=marks == "keep", **chosen)


def _active(source, molecule_ids, molecule_ranges, *, prepared: bool) -> list[int]:
    """The ligands asked for (all when none) that no cut excludes and, when ``prepared``, that
    have their docking preparation: the strictest step decides."""
    # ponytail: the ids come out as a Python list for the import's own selection
    store = ProjectStore.open_readonly(source)
    try:
        wanted = IdSet()
        for batch in StrataMoleculeStore(store)._molecule_batches(role_mask_any=ROLE_LIGAND | ROLE_REFERENCE,
                                                                  include_excluded=False, columns=("id",),
                                                                  derive_ro5=False):
            wanted |= IdSet.from_ids(batch["id"])
        if molecule_ids is not None or molecule_ranges:
            asked = IdSet.from_ids(sorted({int(i) for i in molecule_ids or ()}))
            for lo, hi in molecule_ranges:
                asked |= IdSet.from_ids(range(int(lo), int(hi) + 1))
            wanted &= asked
        if prepared:
            groups, ready = LigandPrepStore(store).groups, IdSet()
            for family in LIGAND_FAMILIES:
                status = groups.read([f"{family}_ok"])
                ready |= IdSet.from_ids(status["id"].filter(status[f"{family}_ok"]))
            wanted &= ready
        return wanted.ids().tolist()
    finally:
        store.dispose()


def _db_path(project) -> Path:
    return ProjectStore.resolve_db_path(project) if isinstance(project, (str, Path)) else resolve_project_store(project).db_path


def export_models(project, library: Path | str, *, model_ids, catalog=None) -> int:
    """Copy QSAR models of ``project`` into a QSAR model library, each with the ligands it was
    trained and tested on (their activities too; one entry per InChIKey). A model the library has
    already (same identity) is not copied again. Returns how many models are new."""
    if library_info(library)["type_id"] != QSAR_MODELS:
        raise ValueError("QSAR models go to a QSAR model library.")
    with edit_library(library, catalog=catalog) as store:
        open_strata_storage(store)
        return _copy_models(_db_path(project), store, model_ids)


def library_entries(library: Path | str) -> list[tuple[int, str]]:
    """``(id, name)`` of what a receptor or QSAR model library holds, read only: the ids that pick
    entries for `import_project_receptors` or `import_models`."""
    kind = library_info(library)["type_id"]
    if kind not in (RECEPTORS, QSAR_MODELS):
        raise ValueError("Only receptor and QSAR model libraries list their entries.")
    source = ProjectStore.open_readonly(_db_path(library))
    try:
        if kind == QSAR_MODELS:
            from amdockvs.models import QSARModelRecord

            return [(int(r.id), r.name or f"model {r.id}") for r in source.select(QSARModelRecord, order=("id",))]
        # ponytail: every receptor as a Python row; a paged list if proteome-sized libraries make it slow
        return [(int(r.id), r.name) for r in StrataMoleculeStore(source).iter_records(role_mask_any=ROLE_RECEPTOR)]
    finally:
        source.dispose()


def library_sets(library: Path | str) -> list[dict]:
    """The sets a library (or project) holds, read only: ``id``, ``name``, ``n_members``."""
    from amdockvs.project.strata_store import MoleculeSetStore

    source = ProjectStore.open_readonly(_db_path(library))
    try:
        return MoleculeSetStore(source).list_sets()
    finally:
        source.dispose()


def set_selection(library: Path | str, set_id: int) -> tuple[list[int] | None, list[tuple[int, int]]]:
    """A set's members as ``(molecule_ids, molecule_ranges)`` for `import_project_ligands`: runs of
    consecutive ids, so a big set stays small; an empty set selects nothing."""
    from amdockvs.project.strata_store import MoleculeSetStore

    source = ProjectStore.open_readonly(_db_path(library))
    try:
        ids = np.sort(MoleculeSetStore(source).member_ids(int(set_id)).astype(np.int64))
    finally:
        source.dispose()
    if not ids.size:
        return [], []
    breaks = np.flatnonzero(np.diff(ids) != 1)
    starts, ends = ids[np.r_[0, breaks + 1]], ids[np.r_[breaks, ids.size - 1]]
    return None, list(zip(starts.tolist(), ends.tolist()))


def import_models(project, library: Path | str, *, model_ids=None, with_ligands: bool = True) -> int:
    """Copy QSAR models (all when None) from a QSAR model library into ``project``. With
    ``with_ligands`` their training ligands come too, merged by InChIKey onto the ligands the
    project has; without them a model still predicts, its diagnostics show no points.
    The fitted model is a pickle: import only from libraries you trust. Returns how many models are new."""
    if library_info(library)["type_id"] != QSAR_MODELS:
        raise ValueError(f"{library} is not a QSAR model library.")
    return _copy_models(_db_path(library), resolve_project_store(project), model_ids, ligands=with_ligands)


def _copy_models(source_path: Path, target, model_ids, *, ligands: bool = True) -> int:
    from amdockvs.models import QSARModelRecord
    from amdockvs.project.strata_store import QSARModelMemberStore
    from amdockvs.qsar.artifacts import model_entrypoint, register_model

    def identity(record):
        return (record.metrics or {}).get("identity")

    source = ProjectStore.open_readonly(source_path)
    try:
        wanted = None if model_ids is None else {int(m) for m in model_ids}
        records = [r for r in source.select(QSARModelRecord, order=("id",)) if wanted is None or r.id in wanted]
        if wanted is not None and len(records) != len(wanted):
            raise ValueError(f"{len(wanted) - len(records)} QSAR model(s) not found in the source.")
        have = {identity(r) for r in target.select(QSARModelRecord)} - {None}
        records = [r for r in records if identity(r) is None or identity(r) not in have]
        members = {r.id: QSARModelMemberStore(source).list_records(model_id=int(r.id)) for r in records}
        ids = sorted({int(m.molecule_id) for rows in members.values() for m in rows}) if ligands else []
        id_map: dict[int, int] = {}
        if ids:
            policy = validate_prefilter({}).model_copy(update={"inchikey": True})
            import_project_ligands(target, source_path, mode="copy", molecule_ids=ids, prefilter=policy, unique=True,
                                   include_marks=False, id_map=id_map, **LIBRARY_TYPES[QSAR_MODELS].parts)
        with target.publish():
            record_use(target, source_path)
            for record in records:
                row = record.model_dump(exclude={"id", "model_path", "created_at", "output_collection_id"})
                saved = register_model(target, QSARModelRecord(**row), model_entrypoint(source, record).read_bytes())
                rows = [{**m.model_dump(exclude={"model_id", "molecule_id"}), "model_id": int(saved.id),
                         "molecule_id": id_map[int(m.molecule_id)]}
                        for m in members[record.id] if int(m.molecule_id) in id_map]
                if rows:
                    QSARModelMemberStore(target).upsert(rows)
        return len(records)
    finally:
        source.dispose()


def export_receptors(project, library: Path | str, *, molecule_ids=None, parts=None, progress=None, tally=None,
                     catalog=None) -> int:
    """Copy the receptors of ``project`` (all when None) into a receptor library: the parts it
    keeps (``include_original``, ``include_current``, ``include_sites``, ``include_preparations``,
    ``include_complexes``),
    ``parts`` on top. Each receptor is a new entry. Returns how many."""
    if library_info(library)["type_id"] != RECEPTORS:
        raise ValueError("Receptors go to a receptor library.")
    chosen = {**LIBRARY_TYPES[RECEPTORS].parts, **(parts or {})}
    if unknown := set(chosen) - set(LIBRARY_TYPES[RECEPTORS].parts):
        raise ValueError(f"Unknown parts: {', '.join(sorted(unknown))}.")
    with edit_library(library, catalog=catalog) as store:
        open_strata_storage(store)
        return import_project_receptors(store, _db_path(project), molecule_ids=molecule_ids, progress=progress,
                                        tally=tally, **chosen)
