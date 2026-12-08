from __future__ import annotations

import json
from copy import deepcopy
from dataclasses import dataclass, replace
from math import sqrt
from pathlib import Path
from typing import Any

import gemmi
import numpy as np

from amdockvs.binding_sites.from_structure import binding_site_specs_from_components
from amdockvs.core.normalize import resolved_path
from amdockvs.core.configuration import DEFAULT_BINDING_SITE_BOX_SIZE
from amdockvs.core.vocab import ModelSource


def _load_hetero_codes() -> dict[str, set[str]]:
    """HET classification codes live in data/hetero_codes.json so they can be curated
    without a code change (e.g. adding a crystallization additive like PO4)."""
    from ms_adtools.templates import COFACTORS  # imports nothing: cheap in the preview process

    data = json.loads((Path(__file__).resolve().parent.parent / "data" / "hetero_codes.json").read_text())
    codes = {key: {str(code).upper() for code in value} for key, value in data.items() if not key.startswith("_")}
    codes["cofactor"] = set(COFACTORS)  # one list: the cofactors preparation can type
    return codes


_HETERO_CODES = _load_hetero_codes()


def hetero_codes(kind: str) -> frozenset[str]:
    """The curated HET codes of one class ("water", "cofactor", "ion", ...).

    Receptor preparation filters by the same lists the import panel classifies with, so a
    residue can't be a cofactor here and something else there.
    """
    return frozenset(_HETERO_CODES.get(str(kind), ()))


_WATER_CODES = _HETERO_CODES["water"]
_COORDINATION_METAL_CODES = _HETERO_CODES["coordination_metal"]
COORDINATION_METAL_CODES = tuple(_COORDINATION_METAL_CODES)  # what the import UI offers as metals
_ION_CODES = _HETERO_CODES["ion"]
_ADDITIVE_CODES = _HETERO_CODES["additive"]
_COFACTOR_CODES = _HETERO_CODES["cofactor"]
_AMINO_ACIDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL", "MSE",
}
_NUCLEOTIDE_CODES = {"A", "C", "G", "U", "T", "DA", "DC", "DG", "DT", "DU"}


@dataclass(frozen=True)
class ReceptorImportOptions:
    use_biological_assembly: bool = True
    remove_non_structural_waters: bool = True
    create_binding_sites_from_components: bool = False
    remove_cofactors: bool = False
    remove_altloc: bool = True
    import_mode: str = "receptor"
    binding_site_box_size: float = DEFAULT_BINDING_SITE_BOX_SIZE
    selected_cocrystal_key: str = ""
    activity_text: str = ""
    # Chains the user chose to keep. Empty = keep all (e.g. drop chain B of a dimer, keep A).
    selected_chain_ids: tuple[str, ...] = ()
    # Biological assembly name to build; "" = asymmetric unit (no transform).
    selected_assembly: str = ""
    # Cocrystal ligand selectors to keep as references; None = all candidates (drop artifact copies).
    selected_reference_ligands: tuple[str, ...] | None = None
    # Metal selectors to keep in the structure; None = all. A removed metal is stripped and spawns no site.
    selected_metals: tuple[str, ...] | None = None
    # Metal residue names that center a Grid Box; None = every coordinated metal.
    grid_box_metals: tuple[str, ...] | None = None
    # Structural water selectors to keep; None = all. Non-structural ones follow remove_non_structural_waters.
    selected_waters: tuple[str, ...] | None = None
    # Cofactor selectors to keep in the structure; None = all. remove_cofactors still takes every one.
    selected_cofactors: tuple[str, ...] | None = None


def preview_receptor_import(file_path: str | Path, options: ReceptorImportOptions) -> dict[str, Any]:
    return build_receptor_import_preview(scan_receptor_structure(file_path), options)


def scan_receptor_structure(file_path: str | Path) -> dict[str, Any]:
    path = Path(file_path).expanduser().resolve()
    suffix = path.suffix.lower()
    if suffix in {".pdb", ".cif", ".mmcif"}:
        return _scan_with_gemmi(path)
    if suffix == ".pdbqt":
        return _scan_pdbqt_fallback(path)
    # MOL/MDL/MOL2 reach the import through their PDB rendering; scan that same rendering, or
    # the import keeps nothing of a structure its scan never listed.
    from amdockvs.io.formats import as_pdb

    try:
        with as_pdb(path) as rendered:
            scan = _scan_with_gemmi(rendered)
    except (ValueError, RuntimeError, OSError):
        return _unsupported_scan(path)
    return {**scan, "file_path": str(path), "name": path.stem}


def build_receptor_import_maps(
    file_paths,
    *,
    base_options: ReceptorImportOptions,
    per_file: dict[str, dict] | None = None,
    scans: dict[str, dict] | None = None,
    build_specs: bool = True,
) -> tuple[dict[str, dict], dict[str, list[dict]]]:
    """Raw receptor-import intent -> the (extra_data_patch, binding_site_specs) maps the import job
    consumes. This is the single owner of that assembly: the UI hands over raw selections and the
    API calls this, so headless and UI imports produce identical results (same preview builder).

    ``per_file[path]``: optional per-file selections (selected_chain_ids, selected_assembly,
    selected_reference_ligands, selected_cocrystal_key, activity). ``scans[path]``: a pre-computed
    scan (the UI's cache) to skip re-reading the file; scanned on demand when absent.
    ``build_specs=False`` emits the minimal patch without scanning — bulk imports that skip
    per-file binding-site derivation on the submit thread (the worker still preps each file).
    """
    per_file = per_file or {}
    scans = scans or {}
    extra_data_patch_by_file: dict[str, dict] = {}
    binding_site_specs_by_file: dict[str, list[dict]] = {}
    problems: list[str] = []
    for raw_path in file_paths:
        path = resolved_path(raw_path)
        if not build_specs:
            extra_data_patch_by_file[path] = {
                "structure": {
                    "import_profile": {
                        "use_biological_assembly": bool(base_options.use_biological_assembly),
                        "remove_non_structural_waters": bool(base_options.remove_non_structural_waters),
                        "create_binding_sites_from_components": bool(base_options.create_binding_sites_from_components),
                        "remove_cofactors": bool(base_options.remove_cofactors),
                        "remove_altloc": bool(base_options.remove_altloc),
                        "binding_site_box_size": float(base_options.binding_site_box_size),
                        "grid_box_metals": _as_list(base_options.grid_box_metals),
                    }
                },
                "workflow": {
                    "import_mode": str(base_options.import_mode or "receptor"),
                    "selected_cocrystal_key": "",
                    "activity": "",
                    "ligand_candidates": [],
                },
            }
            continue
        scan = scans.get(path) or scans.get(str(raw_path)) or scan_receptor_structure(path)
        state = per_file.get(path) or per_file.get(str(raw_path)) or {}
        problems.extend(f"{Path(path).name}: {problem}" for problem in _unknown_selections(scan, state))
        refs = state.get("selected_reference_ligands")
        options = replace(
            base_options,
            selected_cocrystal_key=str(state.get("selected_cocrystal_key", "")),
            activity_text=str(state.get("activity", "")),
            selected_chain_ids=tuple(state.get("selected_chain_ids") or ()),
            selected_assembly=str(state.get("selected_assembly", "")),
            selected_reference_ligands=None if refs is None else tuple(refs),
            selected_metals=None if state.get("selected_metals") is None else tuple(state["selected_metals"]),
            selected_waters=None if state.get("selected_waters") is None else tuple(state["selected_waters"]),
            selected_cofactors=None if state.get("selected_cofactors") is None else tuple(state["selected_cofactors"]),
        )
        preview = build_receptor_import_preview(scan, options)
        extra_data_patch_by_file[path] = {
            "__scan": dict(scan or {}),
            "structure": dict(preview.get("structure") or {}),
            "precheck": dict(preview.get("precheck") or {}),
            "workflow": dict(preview.get("workflow") or {}),
        }
        binding_site_specs_by_file[path] = list(preview.get("binding_site_specs") or [])
    if problems:
        raise ValueError("Unknown receptor selection - " + "; ".join(problems))
    return extra_data_patch_by_file, binding_site_specs_by_file


def _unknown_selections(scan: dict[str, Any], state: dict[str, Any]) -> list[str]:
    """What ``state`` asks for that the structure does not have.

    Every selection narrows the import, and one that names nothing (a typo, the wrong file) is
    otherwise dropped in silence: an unknown chain or assembly falls back to the whole structure,
    an unknown metal or ligand to nothing. The dialog only offers what the scan found, so this
    only ever stops a headless caller.
    """
    components = list(scan.get("components") or [])

    def of_class(*classes: str) -> list[str]:
        return [str(c.get("selector") or "") for c in components if c.get("component_class") in classes]

    available = {
        "selected_chain_ids": ("chain", [str(chain.get("label")) for chain in list(scan.get("chains") or [])]),
        "selected_metals": ("metal", of_class("metal")),
        "selected_reference_ligands": ("reference ligand", of_class("ligand")),
        "selected_waters": ("water", of_class("water")),
        "selected_cofactors": ("cofactor", of_class("cofactor")),
    }
    problems = []
    for key, (label, known) in available.items():
        wanted = state.get(key)
        unknown = [str(item) for item in (wanted or ()) if str(item) not in set(known)]
        if unknown:
            problems.append(f"no {label} {', '.join(unknown)} (has: {', '.join(known) or 'none'})")
    assemblies = [str(name) for name in list(scan.get("assemblies") or [])]
    assembly = str(state.get("selected_assembly") or "")
    if assembly and assembly not in assemblies:
        problems.append(f"no assembly {assembly} (has: {', '.join(assemblies) or 'none'})")
    cocrystal = str(state.get("selected_cocrystal_key") or "")
    if cocrystal and cocrystal not in {str(c.get("selector") or "") for c in components}:
        problems.append(f"no component {cocrystal} to select as the co-crystal ligand")
    return problems


def build_receptor_import_preview(scan: dict[str, Any], options: ReceptorImportOptions) -> dict[str, Any]:
    path = Path(str(scan.get("file_path") or "")).expanduser().resolve()
    if not bool(scan.get("supported", False)):
        return _unsupported_preview(path, options)

    chains = [dict(item) for item in list(scan.get("chains") or [])]
    components = deepcopy(list(scan.get("components") or []))
    assemblies = list(scan.get("assemblies") or [])
    altloc_values = list(scan.get("altloc_values") or [])

    # Unit (asymmetric unit vs a biological assembly) narrows the candidate chains; the chain
    # selection then keeps a subset of those — everything (ligands/metals/waters) on dropped
    # chains goes too, so downstream only offers what will actually be kept.
    all_chain_labels = [str(chain.get("label")) for chain in chains]
    assembly_chains = {str(name): [str(label) for label in labels] for name, labels in dict(scan.get("assembly_chains") or {}).items()}
    chosen_assembly = str(options.selected_assembly or "")
    if not chosen_assembly and options.use_biological_assembly and assemblies:
        chosen_assembly = str(assemblies[0])  # legacy: the old bool checkbox meant "first assembly"
    if chosen_assembly and chosen_assembly in assembly_chains:
        unit_chains = [label for label in all_chain_labels if label in set(assembly_chains[chosen_assembly])]
    else:
        chosen_assembly = ""  # asymmetric unit (or unknown assembly) → all chains
        unit_chains = list(all_chain_labels)
    selected_chain_ids = [str(chain_id) for chain_id in (options.selected_chain_ids or ())]
    kept_chains = _resolve_kept_chains(unit_chains, selected_chain_ids)
    if kept_chains != set(all_chain_labels):
        chains = [chain for chain in chains if str(chain.get("label")) in kept_chains]
        components = [comp for comp in components if str(comp.get("chain_id") or "") in kept_chains]
    missing_residues = int(scan.get("missing_residues") or 0)
    missing_atoms = int(scan.get("missing_atoms") or 0)
    atom_count = int(scan.get("atom_count") or 0)

    metal_candidates = [component["selector"] for component in components if component["component_class"] == "metal"]
    if options.selected_metals is not None:  # the metals the user took off this receptor go here
        kept_metals = set(options.selected_metals)
        components = [comp for comp in components if comp["component_class"] != "metal" or comp["selector"] in kept_metals]

    # Cofactors as metals: every one on the kept chains is offered, and one taken off leaves.
    cofactor_candidates = [comp["selector"] for comp in components if comp["component_class"] == "cofactor"]
    if options.remove_cofactors:
        components = [comp for comp in components if comp["component_class"] != "cofactor"]
    elif options.selected_cofactors is not None:
        kept_cofactors = set(options.selected_cofactors)
        components = [comp for comp in components if comp["component_class"] != "cofactor" or comp["selector"] in kept_cofactors]

    water_candidates = [comp["selector"] for comp in components if comp["component_class"] == "water" and comp.get("is_structural")]
    kept_waters = None if options.selected_waters is None else set(options.selected_waters)
    for component in components:
        if component["component_class"] == "water":
            if component.get("is_structural"):
                component["is_selected"] = kept_waters is None or component["selector"] in kept_waters
            else:
                component["is_selected"] = not options.remove_non_structural_waters

    # Reference-ligand selection: which cocrystals to keep (None = all). Artifact copies get
    # dropped here, so they neither become references nor spawn a binding site.
    candidate_selectors = [component["selector"] for component in components if component["component_class"] == "ligand"]
    if options.selected_reference_ligands is None:
        reference_ligands = list(candidate_selectors)
    else:
        wanted = set(options.selected_reference_ligands)
        reference_ligands = [selector for selector in candidate_selectors if selector in wanted]

    binding_site_specs = (
        binding_site_specs_from_components(
            components,
            box_size=options.binding_site_box_size,
            reference_ligands=reference_ligands,
            metal_codes=options.grid_box_metals,
        )
        if options.create_binding_sites_from_components
        else []
    )
    workflow = _build_workflow_payload(components, options)
    workflow["reference_ligands"] = list(reference_ligands)
    workflow["metal_candidates"] = metal_candidates
    workflow["water_candidates"] = water_candidates
    workflow["cofactor_candidates"] = cofactor_candidates
    status, messages = _build_status(
        atom_count=atom_count,
        missing_residues=missing_residues,
        missing_atoms=missing_atoms,
        altloc_values=altloc_values,
    )

    ligand_labels = [component["label"] for component in components if component["component_class"] == "ligand"]
    metal_labels = [component["label"] for component in components if component["component_class"] == "metal"]
    water_components = [component for component in components if component["component_class"] == "water"]
    waters_structural = sum(1 for component in water_components if component.get("is_structural"))
    waters_selected = sum(1 for component in water_components if component.get("is_selected"))
    selected_assembly = f"BioAsm {chosen_assembly}" if chosen_assembly else "Complete"

    structure = {
        "import_profile": {
            "use_biological_assembly": bool(chosen_assembly),
            "remove_non_structural_waters": bool(options.remove_non_structural_waters),
            "waters_detected": len(water_components),
            "waters_structural": waters_structural,
            "waters_selected": waters_selected,
            "create_binding_sites_from_components": bool(options.create_binding_sites_from_components),
            "remove_cofactors": bool(options.remove_cofactors),
            "remove_altloc": bool(options.remove_altloc),
            "selected_chain_ids": selected_chain_ids,
            "selected_assembly": chosen_assembly,
            "selected_reference_ligands": None if options.selected_reference_ligands is None else list(options.selected_reference_ligands),
            "selected_metals": _as_list(options.selected_metals),
            "selected_waters": _as_list(options.selected_waters),
            "selected_cofactors": _as_list(options.selected_cofactors),
            "grid_box_metals": _as_list(options.grid_box_metals),
        },
        "assembly": {
            "mode": "biological" if chosen_assembly else "complete",
            "selected": selected_assembly,
            "available_ids": assemblies,
        },
        "chains": chains,
        "components": {
            "ligands": [_component_payload(component) for component in components if component["component_class"] == "ligand"],
            "metals": [_component_payload(component) for component in components if component["component_class"] == "metal"],
            "ions": [_component_payload(component) for component in components if component["component_class"] == "ion"],
            "cofactors": [_component_payload(component) for component in components if component["component_class"] == "cofactor"],
            "additives": [_component_payload(component) for component in components if component["component_class"] == "additive"],
            "waters": {
                "count": len(water_components),
                "structural_count": waters_structural,
                "selected_count": waters_selected,
                "selected_residues": [component["selector"] for component in water_components if component.get("is_selected")],
            },
        },
        "altloc": {
            "present": bool(altloc_values),
            "values": altloc_values,
            "selection_policy": "A_or_highest_occupancy" if options.remove_altloc else "keep_all",
        },
    }
    precheck = {
        "missing_residues": {"count": missing_residues, "present": missing_residues > 0},
        "missing_atoms": {"count": missing_atoms, "present": missing_atoms > 0},
        "status": status,
        "messages": messages,
        "valid_for_binding_site": bool(ligand_labels or metal_labels),
    }
    summary = {
        "name": str(scan.get("name") or path.stem),
        "assembly": selected_assembly,
        "chains": ",".join(chain["label"] for chain in chains) or "-",
        "ligands": len(ligand_labels),
        "ligand_labels": ligand_labels,
        "metals": len(metal_labels),
        "metal_labels": metal_labels,
        "waters": waters_selected,
        "status": status,
        "selected_cocrystal_key": workflow.get("selected_cocrystal_key", ""),
    }
    return {
        "file_path": str(path),
        "name": str(scan.get("name") or path.stem),
        "structure": structure,
        "precheck": precheck,
        "workflow": workflow,
        "binding_site_specs": binding_site_specs,
        "summary": summary,
    }


def model_source_of(structure: gemmi.Structure, header: bytes = b"") -> str:
    """Whether an imported structure is a prediction, and from where.

    ``header`` is the start of the file as it came in: the databases name themselves there
    (``data_AF-…`` / ``ALPHAFOLD … PREDICTION``, ``ESMFOLD … PREDICTION FOR MGYP…``), and a
    conversion to PDB keeps none of it. A model with no such name is told by its B-factors:
    pLDDT is one value per residue on a 0-100 scale (0-1 for ESMFold), where an experimental
    column varies atom by atom. An experimental method in the header settles it first, since
    low-resolution refinements do write one B per residue.
    """
    head = bytes(header[:4096]).upper()
    if head.startswith(b"DATA_AF-") or b"ALPHAFOLD" in head:
        return ModelSource.ALPHAFOLD_DB
    if b"ESMFOLD" in head and b"MGYP" in head:
        return ModelSource.ESM_ATLAS
    if "_exptl.method" in structure.info or not len(structure):
        return ModelSource.IMPORTED
    residues = [[round(atom.b_iso, 2) for atom in residue]
                for chain in structure[0] for residue in chain if residue.het_flag == "A" and len(residue)]
    values = [value for residue in residues for value in residue]
    if not values or min(values) < 0 or max(values) > 100 or min(values) == max(values):
        return ModelSource.IMPORTED  # a constant column is P2Rank's own case, not a model
    if max(values) <= 1:
        return ModelSource.UNKNOWN_MODEL
    uniform = sum(1 for residue in residues if min(residue) == max(residue))
    return ModelSource.UNKNOWN_MODEL if uniform >= 0.95 * len(residues) else ModelSource.IMPORTED


def write_processed_receptor(
    source_file: str | Path,
    output_path: str | Path,
    *,
    scan: dict[str, Any],
    options: ReceptorImportOptions,
    header: bytes = b"",
) -> dict[str, Any]:
    path = Path(source_file).expanduser().resolve()
    output = Path(output_path).expanduser().resolve()
    suffix = path.suffix.lower()
    if suffix not in {".pdb", ".cif", ".mmcif"}:
        if path != output:
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(path.read_text(encoding="utf-8", errors="ignore"), encoding="utf-8")
        return {"selected_chain_ids": [], "removed_component_selectors": []}

    structure = gemmi.read_structure(str(path))
    if len(structure) == 0:
        raise ValueError(f"No models found in receptor structure: {path}")
    model_source = model_source_of(structure, header)
    assembly_names = {str(assembly.name) for assembly in structure.assemblies}
    chosen_assembly = str(options.selected_assembly or "")
    if not chosen_assembly and options.use_biological_assembly and structure.assemblies:
        chosen_assembly = str(structure.assemblies[0].name)  # legacy bool → first assembly

    workflow = build_receptor_import_preview(scan, options).get("workflow") or {}
    selected_cocrystal_key = str(workflow.get("selected_cocrystal_key") or "")
    selected_chain_ids = _selected_chain_ids(scan, selected_cocrystal_key, options.selected_chain_ids)
    removable_components = _components_to_remove(scan, options, selected_cocrystal_key)
    component_keys = {tuple(item) for item in removable_components}
    receptor_codes = {
        str(component.get("resname") or "").upper()
        for component in list(scan.get("components") or [])
        if component.get("component_class") == "receptor"
    }

    # The chain and component choices name the file's own chains, so they are applied before
    # the assembly is built. transform_to_assembly renames the copies (the translated copy of
    # A comes out as "B"): filtering by name afterwards dropped every copy of a selected chain,
    # and a copy's components matched no removal key, so its cofactors survived "Remove".
    _drop_unselected(structure[0], selected_chain_ids, component_keys)
    if chosen_assembly and chosen_assembly in assembly_names:
        _restrict_assembly_to_model(structure, chosen_assembly)
        structure.transform_to_assembly(chosen_assembly, gemmi.HowToNameCopiedChain.Short)
        if not structure[0].count_atom_sites():
            raise ValueError(
                f"Biological assembly {chosen_assembly} of {path.name} contains none of the "
                f"selected chains ({', '.join(selected_chain_ids)})."
            )
    model = structure[0]

    processed = gemmi.Structure()
    processed.cell = structure.cell
    processed.spacegroup_hm = structure.spacegroup_hm
    processed_model = gemmi.Model("1")

    for chain in model:
        new_chain = gemmi.Chain(chain.name)
        for residue in chain:
            resname = str(residue.name or "").strip().upper()
            # What survives is decided by _components_to_remove() above (that is where the
            # cofactors taken off / "Remove non-structural waters" options are applied, and
            # _drop_unselected() has already taken those residues out). Here we only classify
            # by resname. Anything the scan could not classify came out "ligand", so it was
            # removed above, or it falls through to the last `continue`.
            if _is_polymer_residue(resname) or resname in _COORDINATION_METAL_CODES:
                new_chain.add_residue(residue.clone())
            elif resname in _WATER_CODES or resname in _COFACTOR_CODES or resname in receptor_codes:
                new_chain.add_residue(residue.clone())
        if len(new_chain):
            processed_model.add_chain(new_chain)

    # gemmi keeps one atom per name in a residue, altloc or not: a PDBQT names its atoms by
    # element, so on a model with no altlocs this would keep one C, one N and one O of a ligand.
    if options.remove_altloc and _has_altlocs(processed_model):
        processed_model.remove_alternative_conformations()
    if processed_model.count_atom_sites() == 0:
        raise ValueError(f"{path.name}: nothing is left of the receptor after the import options are applied.")
    processed.add_model(processed_model)
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.suffix.lower() in {".cif", ".mmcif"}:
        # mmCIF is the archive format: no 62-chain / 99,999-atom / 3-character-resname ceiling.
        processed.setup_entities()
        processed.make_mmcif_document().write_file(str(output))
    else:
        processed.write_pdb(str(output))
    return {
        "model_source": model_source,
        "selected_chain_ids": selected_chain_ids,
        "selected_cocrystal_key": str(workflow.get("selected_cocrystal_key") or ""),
        "retained_structural_waters": [
            str(component.get("selector") or "")
            for component in list(scan.get("components") or [])
            if str(component.get("component_class") or "") == "water"
            and bool(component.get("is_structural"))
            and (not selected_chain_ids or str(component.get("chain_id") or "") in selected_chain_ids)
        ],
        "retained_metals": [
            str(component.get("selector") or "")
            for component in list(scan.get("components") or [])
            if str(component.get("component_class") or "") == "metal"
            and (not selected_chain_ids or str(component.get("chain_id") or "") in selected_chain_ids)
        ],
    }


def extract_component_to_pdb(
    source_file: str | Path,
    output_path: str | Path,
    *,
    selector: str,
    use_biological_assembly: bool = False,
) -> dict[str, Any] | None:
    path = Path(source_file).expanduser().resolve()
    output = Path(output_path).expanduser().resolve()
    suffix = path.suffix.lower()
    if suffix not in {".pdb", ".cif", ".mmcif"}:
        return None
    selector_parts = _parse_selector(selector)
    if selector_parts is None:
        return None
    resname, chain_name, resseq, icode = selector_parts
    structure = gemmi.read_structure(str(path))
    if len(structure) == 0:
        return None
    if use_biological_assembly and structure.assemblies:
        structure.transform_to_assembly(structure.assemblies[0].name, gemmi.HowToNameCopiedChain.Short)
    model = structure[0]

    output_structure = gemmi.Structure()
    output_structure.cell = structure.cell
    output_structure.spacegroup_hm = structure.spacegroup_hm
    output_model = gemmi.Model("1")
    atom_count = 0
    center = (0.0, 0.0, 0.0)

    for chain in model:
        if str(chain.name or "-") != chain_name:
            continue
        new_chain = gemmi.Chain(chain.name)
        for residue in chain:
            if (
                str(residue.name or "").strip().upper() == resname
                and str(residue.seqid.num) == resseq
                and str(residue.seqid.icode or "").strip() == icode
            ):
                new_chain.add_residue(residue.clone())
                atoms = list(residue)
                atom_count = len(atoms)
                center = _gemmi_center(atoms)
                break
        if len(new_chain):
            output_model.add_chain(new_chain)
            break
    if len(output_model) == 0:
        return None
    output_structure.add_model(output_model)
    output.parent.mkdir(parents=True, exist_ok=True)
    output_structure.write_pdb(str(output))
    return {
        "resname": resname,
        "chain_id": chain_name,
        "resseq": resseq,
        "icode": icode,
        "atom_count": atom_count,
        "center": center,
    }


def _parse_modres_codes(lines: list[str]) -> set[str]:
    """Modified-residue HET codes declared by MODRES records (PDB). These are covalently
    part of the chain (e.g. SUI in 1gvt), not free cocrystal ligands, so they must not be
    offered as ligand candidates — prep (meeko) substitutes/strips them."""
    codes: set[str] = set()
    for line in lines:
        if line.startswith("MODRES"):
            code = line[12:15].strip().upper()
            if code:
                codes.add(code)
    return codes


def _scan_with_gemmi(path: Path) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    modres_codes = _parse_modres_codes(lines)
    structure = gemmi.read_structure(str(path))
    model = structure[0] if len(structure) else None
    if model is None:
        return _unsupported_scan(path)

    chains_map: dict[str, dict[str, Any]] = {}
    grouped_components: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    polymer_points: list[tuple[float, float, float]] = []
    polymer_polar_points: list[tuple[float, float, float]] = []
    altloc_values: set[str] = set()

    for chain in model:
        chain_name = str(chain.name or "-")
        for residue in chain:
            resname = str(residue.name or "").strip().upper()
            atoms = list(residue)
            if not atoms:
                continue
            for atom in atoms:
                altloc = str(atom.altloc or "").replace("\x00", "").strip()
                if altloc:
                    altloc_values.add(altloc)

            is_polymer = _is_polymer_residue(resname)
            if is_polymer:
                payload = chains_map.setdefault(
                    chain_name,
                    {"label": chain_name, "polymer_type": _polymer_type_for_resname(resname), "residues": set()},
                )
                payload["residues"].add((resname, str(residue.seqid.num), str(residue.seqid.icode or "").strip()))
                for atom in atoms:
                    polymer_points.append((atom.pos.x, atom.pos.y, atom.pos.z))
                    if str(atom.element.name or "").upper() in {"O", "N", "S"}:
                        polymer_polar_points.append((atom.pos.x, atom.pos.y, atom.pos.z))
                continue

            resseq = str(residue.seqid.num)
            icode = str(residue.seqid.icode or "").strip()
            selector = f"{resname}:{chain_name}:{resseq}{icode}"
            key = (resname, chain_name, resseq, icode)
            center = _gemmi_center(atoms)
            component_class = _classify_component(resname, [atom.element.name.upper() for atom in atoms])
            # MODRES residues are modified chain residues, not free ligands — keep them out
            # of the ligand candidates so prep handles them instead of docking against them.
            if resname in modres_codes:
                component_class = "modified_residue"
            grouped_components[key] = {
                "label": f"{resname} ({chain_name}:{resseq}{icode})",
                "selector": selector,
                "resname": resname,
                "chain_id": chain_name,
                "resseq": resseq,
                "icode": icode,
                "component_class": component_class,
                "atom_count": len(atoms),
                "center": center,
                "elements": sorted({atom.element.name.upper() for atom in atoms if atom.element.name}),
                "atom_points": [(atom.pos.x, atom.pos.y, atom.pos.z) for atom in atoms],
                "atom_elements": [str(atom.element.name or "").upper() for atom in atoms],
                "is_structural": False,
                "is_selected": component_class != "water",
                "is_coordinated": False,
            }

    components = list(grouped_components.values())
    _claim_for_the_receptor(components, has_polymer=bool(chains_map))
    polar_by_ligand = [
        _points_array([point for point, element in zip(component["atom_points"], component["atom_elements"]) if element in {"O", "N", "S"}])
        for component in components
        if component["component_class"] == "ligand"
    ]
    metal_centers = [_points_array(component["center"]) for component in components if component["component_class"] == "metal"]
    polymer_polar = _points_array(polymer_polar_points)
    # A structural water bridges the polymer and a ligand or metal. Only waters inside the box of a
    # ligand or metal are measured against it, and only those that touch one against the polymer.
    waters = [component for component in components if component["component_class"] == "water"]
    centers = _points_array([water["center"] for water in waters])
    structural = _near_any(centers, polar_by_ligand, 3.2) | _near_any(centers, metal_centers, 2.8)
    bridging = np.flatnonzero(structural)
    structural[bridging] = _near_any(centers[bridging], [polymer_polar], 3.2)
    for water, flag in zip(waters, structural):
        water["is_structural"] = bool(flag)
    for component in components:
        if component["component_class"] != "metal" or component["resname"] not in _COORDINATION_METAL_CODES:
            continue
        donors = _points_array(
            [
                point
                for comp in components
                if comp is not component
                for point, element in zip(comp["atom_points"], comp["atom_elements"])
                if element in {"O", "N", "S"}
            ]
            + polymer_polar_points
        )
        distances = _distances(component["center"], donors)
        component["is_coordinated"] = int(((distances > 0.1) & (distances <= 2.8)).sum()) >= 2

    for component in components:
        component.pop("atom_elements", None)
        component.pop("atom_points", None)

    chains = [
        {
            "label": chain_id,
            "polymer_type": payload["polymer_type"],
            "residue_count": len(payload["residues"]),
        }
        for chain_id, payload in sorted(chains_map.items())
    ]
    assemblies = [str(assembly.name or index + 1) for index, assembly in enumerate(structure.assemblies)]
    # A PDB names the chains of an assembly; an mmCIF names their parts (label_asym_id), one for
    # the polymer and one for each ligand and for the waters: both are the chains they sit in.
    chain_of_part = {str(residue.subchain): str(chain.name or "-") for chain in model for residue in chain}
    assembly_chains = {
        str(assembly.name or index + 1): sorted(
            {str(chain) for generator in assembly.generators for chain in generator.chains}
            | {chain_of_part[part] for generator in assembly.generators for part in generator.subchains if part in chain_of_part}
        )
        for index, assembly in enumerate(structure.assemblies)
    }
    if not assemblies:
        assemblies = _detect_bioassemblies(lines)
    return {
        "file_path": str(path),
        "name": path.stem,
        "supported": True,
        "chains": chains,
        "components": components,
        "assemblies": assemblies,
        "assembly_chains": assembly_chains,
        "altloc_values": sorted(altloc_values),
        "missing_residues": _count_missing_remark(lines, "465"),
        "missing_atoms": _count_missing_remark(lines, "470"),
        "atom_count": len(polymer_points) + sum(component["atom_count"] for component in components),
    }


def _scan_pdbqt_fallback(path: Path) -> dict[str, Any]:
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    atoms = [_parse_pdb_like_line(line) for line in lines if line.startswith(("ATOM", "HETATM"))]
    atoms = [atom for atom in atoms if atom is not None]
    polymer_points: list[tuple[float, float, float]] = []
    chains_map: dict[str, dict[str, Any]] = {}
    grouped_components: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    altloc_values = sorted({atom["altloc"] for atom in atoms if atom["altloc"]})
    for atom in atoms:
        if atom["is_polymer"]:
            payload = chains_map.setdefault(
                atom["chain_id"],
                {"label": atom["chain_id"], "polymer_type": _polymer_type_for_resname(atom["resname"]), "residues": set()},
            )
            payload["residues"].add((atom["resname"], atom["resseq"], atom["icode"]))
            polymer_points.append((atom["x"], atom["y"], atom["z"]))
            continue
        key = (atom["resname"], atom["chain_id"], atom["resseq"], atom["icode"])
        payload = grouped_components.setdefault(
            key,
            {
                "label": f"{atom['resname']} ({atom['chain_id']}:{atom['resseq']}{atom['icode']})",
                "selector": f"{atom['resname']}:{atom['chain_id']}:{atom['resseq']}{atom['icode']}",
                "resname": atom["resname"],
                "chain_id": atom["chain_id"],
                "resseq": atom["resseq"],
                "icode": atom["icode"],
                "component_class": _classify_component(atom["resname"], [atom["element"]]),
                "atom_count": 0,
                "center": (0.0, 0.0, 0.0),
                "elements": set(),
                "atom_points": [],
                "is_structural": False,
                "is_selected": True,
                "is_coordinated": False,
            },
        )
        payload["atom_count"] += 1
        payload["elements"].add(atom["element"])
        payload["atom_points"].append((atom["x"], atom["y"], atom["z"]))
    components = []
    for payload in grouped_components.values():
        payload["center"] = _center_from_points(payload["atom_points"])
        payload["elements"] = sorted(payload["elements"])
        payload["is_selected"] = payload["component_class"] != "water"
        components.append(payload)
    _claim_for_the_receptor(components, has_polymer=bool(chains_map))
    ligand_centers = [component["center"] for component in components if component["component_class"] == "ligand"]
    metal_centers = [component["center"] for component in components if component["component_class"] == "metal"]
    for component in components:
        if component["component_class"] == "water":
            center = component["center"]
            component["is_structural"] = any(_distance(center, target) <= 3.5 for target in ligand_centers + metal_centers)
        elif component["component_class"] == "metal":
            center = component["center"]
            points = [point for comp in components for point in comp["atom_points"] if comp is not component]
            component["is_coordinated"] = sum(1 for point in points if 0.1 < _distance(center, point) <= 3.0) >= 2
        component.pop("atom_points", None)
    chains = [
        {"label": chain_id, "polymer_type": payload["polymer_type"], "residue_count": len(payload["residues"])}
        for chain_id, payload in sorted(chains_map.items())
    ]
    return {
        "file_path": str(path),
        "name": path.stem,
        "supported": True,
        "chains": chains,
        "components": components,
        "assemblies": _detect_bioassemblies(lines),
        "altloc_values": altloc_values,
        "missing_residues": _count_missing_remark(lines, "465"),
        "missing_atoms": _count_missing_remark(lines, "470"),
        "atom_count": len(atoms),
    }


def _unsupported_scan(path: Path) -> dict[str, Any]:
    return {
        "file_path": str(path),
        "name": path.stem,
        "supported": False,
        "chains": [],
        "components": [],
        "assemblies": [],
        "altloc_values": [],
        "missing_residues": 0,
        "missing_atoms": 0,
        "atom_count": 0,
    }


def _unsupported_preview(path: Path, options: ReceptorImportOptions) -> dict[str, Any]:
    return {
        "file_path": str(path),
        "name": path.stem,
        "structure": {
            "import_profile": {
                "use_biological_assembly": False,
                "remove_non_structural_waters": bool(options.remove_non_structural_waters),
                "waters_detected": 0,
                "waters_structural": 0,
                "waters_selected": 0,
                "create_binding_sites_from_components": bool(options.create_binding_sites_from_components),
                "remove_cofactors": bool(options.remove_cofactors),
                "remove_altloc": bool(options.remove_altloc),
            },
            "assembly": {"mode": "complete", "selected": "Complete", "available_ids": []},
            "chains": [],
            "components": {
                "ligands": [],
                "metals": [],
                "ions": [],
                "cofactors": [],
                "additives": [],
                "waters": {"count": 0, "structural_count": 0, "selected_count": 0, "selected_residues": []},
            },
            "altloc": {"present": False, "values": [], "selection_policy": "keep_all"},
        },
        "precheck": {
            "missing_residues": {"count": 0, "present": False},
            "missing_atoms": {"count": 0, "present": False},
            "status": "Sequence" if path.suffix.lower() == ".fasta" else "Review",
            "messages": [
                "Sequence only: no 3D until predicted (Compute › Proteins › 3D generation)"
                if path.suffix.lower() == ".fasta"
                else f"Structural preview is not implemented for {path.suffix or 'this format'}"
            ],
            "valid_for_binding_site": False,
        },
        "workflow": {
            "import_mode": str(options.import_mode or "receptor"),
            "selected_cocrystal_key": str(options.selected_cocrystal_key or ""),
            "activity": str(options.activity_text or "").strip(),
            "ligand_candidates": [],
        },
        "binding_site_specs": [],
        "summary": {
            "name": path.stem,
            "assembly": "Complete",
            "chains": "-",
            "ligands": 0,
            "ligand_labels": [],
            "metals": 0,
            "metal_labels": [],
            "waters": 0,
            "status": "Review",
            "selected_cocrystal_key": "",
        },
    }


def _component_payload(component: dict[str, Any]) -> dict[str, Any]:
    return {
        "label": component["label"],
        "selector": component["selector"],
        "resname": component["resname"],
        "chain_id": component["chain_id"],
        "resseq": component["resseq"],
        "icode": component["icode"],
        "atom_count": component["atom_count"],
        "is_coordinated": bool(component.get("is_coordinated")),
    }


def _is_polymer_residue(resname: str) -> bool:
    return resname in _AMINO_ACIDS or resname in _NUCLEOTIDE_CODES


def _polymer_type_for_resname(resname: str) -> str:
    if resname in _AMINO_ACIDS:
        return "protein"
    if resname in _NUCLEOTIDE_CODES:
        return "nucleotide"
    return "polymer"


def _has_altlocs(model: gemmi.Model) -> bool:
    return any(atom.has_altloc() for chain in model for residue in chain for atom in residue)


def _claim_for_the_receptor(components: list[dict[str, Any]], *, has_polymer: bool) -> None:
    """With no polymer around them, the hetero groups are the receptor, not what binds to it.

    A host (cyclodextrin, cucurbituril) or any small-molecule target has nothing but HETATM
    residues. Classified as co-crystal ligands they are stripped, and the stored receptor is an
    empty model. Waters and metals keep their own rules.
    """
    if has_polymer:
        return
    for component in components:
        if component["component_class"] not in {"water", "metal"}:
            component["component_class"] = "receptor"


def _classify_component(resname: str, elements: list[str]) -> str:
    if resname in _WATER_CODES:
        return "water"
    if resname in _COFACTOR_CODES:
        return "cofactor"
    if resname in _ADDITIVE_CODES:
        return "additive"
    if resname in _ION_CODES:
        return "ion"
    if resname in _COORDINATION_METAL_CODES and len(elements) <= 2:
        return "metal"
    unique_elements = {str(element or "").upper() for element in elements if str(element or "").strip()}
    if len(unique_elements) == 1 and next(iter(unique_elements), "") in _COORDINATION_METAL_CODES:
        return "metal"
    if resname in _ION_CODES:
        return "ion"
    return "ligand"


def _gemmi_center(atoms: list[gemmi.Atom]) -> tuple[float, float, float]:
    points = [(atom.pos.x, atom.pos.y, atom.pos.z) for atom in atoms]
    return _center_from_points(points)


def _center_from_points(points: list[tuple[float, float, float]]) -> tuple[float, float, float]:
    if not points:
        return (0.0, 0.0, 0.0)
    count = float(len(points))
    return (
        sum(point[0] for point in points) / count,
        sum(point[1] for point in points) / count,
        sum(point[2] for point in points) / count,
    )


def _parse_pdb_like_line(line: str) -> dict[str, Any] | None:
    try:
        record_type = line[0:6].strip()
        atom_name = line[12:16].strip()
        altloc = line[16:17].strip()
        resname = line[17:20].strip().upper()
        chain_id = line[21:22].strip() or "-"
        resseq = line[22:26].strip()
        icode = line[26:27].strip()
        x = float((line[30:38] or "0").strip() or 0.0)
        y = float((line[38:46] or "0").strip() or 0.0)
        z = float((line[46:54] or "0").strip() or 0.0)
        element = (line[76:78].strip() or atom_name[:2].strip()).upper()
    except Exception:
        return None
    return {
        "record_type": record_type,
        "atom_name": atom_name,
        "altloc": altloc,
        "resname": resname,
        "chain_id": chain_id,
        "resseq": resseq,
        "icode": icode,
        "x": x,
        "y": y,
        "z": z,
        "element": element,
        "is_polymer": _is_polymer_residue(resname),
    }


def _build_workflow_payload(components: list[dict[str, Any]], options: ReceptorImportOptions) -> dict[str, Any]:
    ligand_candidates = [component for component in components if component["component_class"] == "ligand"]
    selected_key = str(options.selected_cocrystal_key or "").strip()
    if not selected_key and ligand_candidates and options.import_mode in {"redocking", "rescoring"}:
        selected_key = ligand_candidates[0]["selector"]
    payload = {
        "import_mode": str(options.import_mode or "receptor"),
        "selected_cocrystal_key": selected_key,
        "activity": str(options.activity_text or "").strip(),
        "ligand_candidates": [component["selector"] for component in ligand_candidates],
    }
    if options.remove_cofactors:
        payload["remove_cofactors"] = True
    if options.remove_altloc:
        payload["remove_altloc"] = True
    return payload


def _resolve_kept_chains(all_labels: list[str], selected: list[str]) -> set[str]:
    """Effective chains to keep: the selected subset, or all when nothing (or everything) is picked."""
    if not selected:
        return set(all_labels)
    kept = {label for label in all_labels if label in set(selected)}
    return kept or set(all_labels)


def _selected_chain_ids(scan: dict[str, Any], selected_cocrystal_key: str, explicit: tuple[str, ...] = ()) -> list[str]:
    # An explicit user chain selection wins (proper subset only; all/empty falls through).
    explicit_list = [str(chain_id) for chain_id in (explicit or ())]
    if explicit_list:
        all_labels = [str(chain.get("label")) for chain in list(scan.get("chains") or [])]
        kept = [label for label in all_labels if label in set(explicit_list)]
        if kept and len(kept) < len(all_labels):
            return kept
    selector_parts = _parse_selector(selected_cocrystal_key)
    if selector_parts is not None:
        return [selector_parts[1]]
    chains = list(scan.get("chains") or [])
    if len(chains) == 1:
        return [str(chains[0].get("label") or "-")]
    return []


def _drop_unselected(model: gemmi.Model, chain_ids: list[str], component_keys: set[tuple[str, ...]]) -> None:
    """Remove, in place, the chains not in `chain_ids` (empty = keep all) and the residues
    whose (resname, chain, resseq, icode) is in `component_keys`. Run on the file's own
    chains, before any assembly copies them under new names."""
    for chain_index in reversed(range(len(model))):
        chain = model[chain_index]
        chain_name = str(chain.name or "-")
        if chain_ids and chain_name not in chain_ids:
            del model[chain_index]
            continue
        for residue_index in reversed(range(len(chain))):
            residue = chain[residue_index]
            key = (
                str(residue.name or "").strip().upper(),
                chain_name,
                str(residue.seqid.num),
                str(residue.seqid.icode or "").strip(),
            )
            if key in component_keys:
                del chain[residue_index]


def _restrict_assembly_to_model(structure: gemmi.Structure, assembly_name: str) -> None:
    """Point the assembly's operators only at chains/subchains still in model 0: gemmi refuses
    to build an assembly that names a chain the user dropped (an A+B dimer, B deselected)."""
    model = structure[0]
    chains = {str(chain.name) for chain in model}
    subchains = {str(residue.subchain) for chain in model for residue in chain}
    for assembly in structure.assemblies:
        if str(assembly.name) != assembly_name:
            continue
        for generator in assembly.generators:
            generator.chains = [name for name in generator.chains if name in chains]
            generator.subchains = [name for name in generator.subchains if name in subchains]


def _components_to_remove(scan: dict[str, Any], options: ReceptorImportOptions, selected_cocrystal_key: str) -> list[tuple[str, str, str, str]]:
    removable: list[tuple[str, str, str, str]] = []
    for component in list(scan.get("components") or []):
        component_class = str(component.get("component_class") or "")
        selector = str(component.get("selector") or "")
        if selector == selected_cocrystal_key:
            selector_parts = _parse_selector(selector)
            if selector_parts is not None:
                removable.append(selector_parts)
            continue
        if component_class in {"ligand", "additive", "ion"}:
            selector_parts = _parse_selector(selector)
            if selector_parts is not None:
                removable.append(selector_parts)
            continue
        if component_class == "metal" and options.selected_metals is not None and selector not in options.selected_metals:
            selector_parts = _parse_selector(selector)
            if selector_parts is not None:
                removable.append(selector_parts)
            continue
        if component_class == "water":
            structural = bool(component.get("is_structural"))
            dropped = (
                options.remove_non_structural_waters if not structural
                else options.selected_waters is not None and selector not in options.selected_waters
            )
            selector_parts = _parse_selector(selector)
            if dropped and selector_parts is not None:
                removable.append(selector_parts)
            continue
        if component_class == "cofactor" and (
            options.remove_cofactors
            or (options.selected_cofactors is not None and selector not in options.selected_cofactors)
        ):
            selector_parts = _parse_selector(selector)
            if selector_parts is not None:
                removable.append(selector_parts)
    return removable


def _as_list(values) -> list[str] | None:
    return None if values is None else [str(value) for value in values]


def _parse_selector(selector: str) -> tuple[str, str, str, str] | None:
    text = str(selector or "").strip()
    if text.count(":") < 2:
        return None
    try:
        resname, chain_name, residue = text.split(":", 2)
    except ValueError:
        return None
    residue_text = str(residue or "").strip()
    if not residue_text:
        return None
    resseq = "".join(char for char in residue_text if char.isdigit() or char == "-")
    icode = residue_text[len(resseq):]
    return (str(resname or "").upper(), str(chain_name or "-"), resseq, str(icode or "").strip())


def _build_status(*, atom_count: int, missing_residues: int, missing_atoms: int, altloc_values: list[str]) -> tuple[str, list[str]]:
    messages: list[str] = []
    if atom_count <= 0:
        return "Invalid", ["No structural atoms detected"]
    if missing_residues > 0:
        messages.append(f"Missing residues: {missing_residues}")
    if missing_atoms > 0:
        messages.append(f"Missing atoms: {missing_atoms}")
    if altloc_values:
        messages.append(f"AltLoc detected: {','.join(altloc_values)}")
    if messages:
        return "Review", messages
    return "OK", []


def _count_missing_remark(lines: list[str], remark_code: str) -> int:
    count = 0
    prefix = f"REMARK {remark_code}"
    for line in lines:
        if not line.startswith(prefix):
            continue
        payload = line[len(prefix):].strip()
        if not payload:
            continue
        if payload.startswith(("M RES", "M RES C SSSEQI", "M RES CSSEQI", "M ATOM")):
            continue
        count += 1
    return count


def _detect_bioassemblies(lines: list[str]) -> list[str]:
    ids: list[str] = []
    for line in lines:
        if line.startswith("REMARK 350") and "BIOMOLECULE:" in line:
            payload = line.split("BIOMOLECULE:", 1)[1]
            for item in payload.replace(",", " ").split():
                token = str(item or "").strip()
                if token and token not in ids:
                    ids.append(token)
    return ids


def _points_array(points) -> np.ndarray:
    return np.asarray(points, dtype=float).reshape(-1, 3)


def _near_any(points: np.ndarray, groups, cutoff: float) -> np.ndarray:
    """Per point: is an atom of any group within `cutoff`? A group's box (its extent plus `cutoff`)
    picks the points worth measuring, and their box the atoms worth measuring them against."""
    near = np.zeros(len(points), dtype=bool)
    for atoms in groups:
        if not len(atoms) or not len(points):
            continue
        inside = np.flatnonzero(((points >= atoms.min(0) - cutoff) & (points <= atoms.max(0) + cutoff)).all(1))
        if not inside.size:
            continue
        box = points[inside]
        atoms = atoms[((atoms >= box.min(0) - cutoff) & (atoms <= box.max(0) + cutoff)).all(1)]
        distances = np.sqrt(((box[:, None, :] - atoms[None, :, :]) ** 2).sum(-1))
        near[inside] |= (distances <= cutoff).any(1)
    return near


def _distances(center, points: np.ndarray) -> np.ndarray:
    return np.sqrt(((points - np.asarray(center, dtype=float)) ** 2).sum(axis=1))


def _distance(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return sqrt(((a[0] - b[0]) ** 2) + ((a[1] - b[1]) ** 2) + ((a[2] - b[2]) ** 2))


__all__ = [
    "COORDINATION_METAL_CODES",
    "ReceptorImportOptions",
    "build_receptor_import_maps",
    "build_receptor_import_preview",
    "extract_component_to_pdb",
    "preview_receptor_import",
    "scan_receptor_structure",
    "model_source_of",
    "write_processed_receptor",
]
