"""Materializing a PDB/CIF structure: the receptor, its cofactors and its co-crystal ligands."""
from __future__ import annotations

import tempfile
from pathlib import Path
from typing import Any, Callable, Iterable

from amdockvs.io.payloads import ImportBatchPayload
from amdockvs.io.receptor_preview import (
    ReceptorImportOptions,
    build_receptor_import_preview,
    extract_component_to_pdb,
    scan_receptor_structure,
    write_processed_receptor,
)
from amdockvs.core.vocab import BindingSiteSource, ModelSource, MoleculeType, MoleculeUsageClass
from amdockvs.io.import_stats import IMPORTED, UNREADABLE, bump
from amdockvs.io.formats import canonical_suffix, normalized_suffix, to_canonical, to_pdb
from amdockvs.core.constants import SERIES_PREPARED, SERIES_REFERENCES
from amdockvs.core.payloads import series_for, structure_payload
from amdockvs.core.paths import molecule_storage_key
from amdockvs.io.rows import active_small_molecule_criteria, htp_mol_filter
from amdockvs.io.transformers.rows import (
    _build_row,
    share_current,
    _progress_update,
    record_rows,
)


def _materialize_structure_rows(
    *,
    batch: ImportBatchPayload,
    entries: list[dict[str, Any]],
    progress_cb: Callable[[float], None] | None = None,
    tally: dict[str, int] | None = None,
) -> Iterable[dict[str, Any]]:
    """The tools read paths, so what they produce goes through a scratch folder that dies with
    the batch: only its bytes leave, as payloads."""
    with tempfile.TemporaryDirectory(prefix="amdock_import_") as scratch:
        yield from _structure_rows(
            batch=batch, entries=entries, progress_cb=progress_cb, tally=tally, scratch=Path(scratch)
        )


def _structure_rows(
    *,
    batch: ImportBatchPayload,
    entries: list[dict[str, Any]],
    progress_cb: Callable[[float], None] | None,
    tally: dict[str, int] | None,
    scratch: Path,
) -> Iterable[dict[str, Any]]:
    tally = tally if tally is not None else {}
    criteria = active_small_molecule_criteria(batch.prefilter, batch.molecule_kind)
    htp_passes = htp_mol_filter(batch.prefilter, batch.molecule_kind)
    resolved_entries = entries or [{"source_index": 0, "source_file": str(batch.file_path)}]
    total_entries = len(resolved_entries)
    for index, entry in enumerate(resolved_entries, start=1):
        source_index = int(entry.get("source_index") or 0)
        source_file = Path(entry.get("source_file") or batch.file_path).expanduser().resolve()
        suffix = source_file.suffix.lower() or ".dat"
        if (batch.primary_role or batch.kind) == "receptor":
            current_suffix = canonical_suffix(batch.molecule_kind or MoleculeType.PROTEIN)
        elif str(batch.primary_role or batch.kind).strip().lower() == "ligand" and str(batch.molecule_kind or "").strip().lower() == MoleculeType.SMALL_MOLECULE:
            current_suffix = ".sdf"
        else:
            # Stored like a receptor: in the canonical format of its kind, not under the source's
            # suffix (a polymer from a .cif held the PDB rendering in a payload labelled CIF).
            current_suffix = canonical_suffix(batch.molecule_kind or "")
        metadata = dict(batch.extra_data_patch or {})
        scan_payload = dict(metadata.pop("__scan", {}) or {})
        is_receptor = (batch.primary_role or batch.kind) == "receptor"
        binding_site_specs = list(batch.binding_site_specs or [])
        small_molecule_ligand = (
            not is_receptor
            and str(batch.primary_role or batch.kind).strip().lower() == "ligand"
            and str(batch.molecule_kind or "").strip().lower() == MoleculeType.SMALL_MOLECULE
        )
        structure_source: Path | None = None
        if not small_molecule_ligand:
            # A PDBQT is an engine artifact, not a structure format: the scanners get a PDB.
            # Rendered once per entry, and a file with nothing to render (empty, not a
            # structure, a CIF with no usable atoms) is unreadable: stored, it was a "molecule"
            # with 0 atoms and has_3d=True that nothing downstream could use.
            structure_source = _render_pdb(source_file, scratch / f"{index}_source.pdb")
            if structure_source is None or not _count_atoms_from_structure_lines(structure_source):
                bump(tally, UNREADABLE)
                _progress_update(progress_cb, index, total_entries)
                continue
        if is_receptor and not scan_payload:
            # A bulk import comes with no preview: derive here what the import dialog would have
            # (selected waters, reference ligands, binding sites) from the global options.
            scan_payload = scan_receptor_structure(structure_source)
            preview = build_receptor_import_preview(scan_payload, _receptor_import_options_from_patch(metadata))
            metadata.update({key: dict(preview.get(key) or {}) for key in ("structure", "precheck", "workflow")})
            binding_site_specs = list(preview.get("binding_site_specs") or [])
        options = _receptor_import_options_from_patch(metadata) if is_receptor else None
        molecule_key = molecule_storage_key(
            batch.primary_role or batch.kind, source_file, source_index, _receptor_import_variant(options)
        )
        current_path = scratch / f"{index}_current{current_suffix}"
        series = series_for(batch.primary_role or batch.kind)
        source_bytes = source_file.read_bytes()
        source_kind = normalized_suffix(source_file) or "dat"
        original = structure_payload(source_bytes, source_kind, series)
        processing_summary: dict[str, Any] = {}
        ligand_mol = None
        if small_molecule_ligand:
            # Its current form is an SDF written from the Mol. No Mol, no molecule: copying the
            # source's PDB rendering under an .sdf name stored a 0-atom row nothing can re-read.
            ligand_mol = _load_small_molecule_from_path(source_file)
            if ligand_mol is None:
                bump(tally, UNREADABLE)
                _progress_update(progress_cb, index, total_entries)
                continue
        elif options is not None:
            processing_summary = write_processed_receptor(
                structure_source,
                current_path,
                scan=scan_payload,
                options=options,
                header=source_bytes[:4096],
            )
        elif not to_canonical(source_file, current_path, molecule_kind=str(batch.molecule_kind or "")):
            bump(tally, UNREADABLE)
            _progress_update(progress_cb, index, total_entries)
            continue
        if ligand_mol is None and not _count_atoms_from_structure_lines(current_path):
            # Processing can still leave nothing (every chain deselected, only waters removed).
            bump(tally, UNREADABLE)
            _progress_update(progress_cb, index, total_entries)
            continue
        model_source = processing_summary.pop("model_source", ModelSource.IMPORTED)
        metadata = {
            **metadata,
            "processing": processing_summary,
        }
        # Every structure format here carries coordinates; only SMILES-like inputs do not.
        has_3d = current_suffix in {".pdb", ".pdbqt", ".mol2", ".cif", ".sdf"}
        metadata["state"] = {
            "has_3d": has_3d,
            "has_hs": ".pdbqt" in {current_suffix, suffix},
            "conformer_count": 1 if has_3d else 0,
        }
        def finish(row: dict[str, Any]) -> dict[str, Any]:
            """What a structure row carries beyond the molecule: provenance, artifacts, sites."""
            row["model_source"] = model_source
            if suffix == ".pdbqt":
                # The imported file already is what preparation would have produced: register it
                # as the ad4 artifact so the molecule is dockable without re-preparing it.
                prep_role = str(batch.primary_role or batch.kind).strip().lower()
                row["prep_specs"] = [
                    {
                        "role_type": prep_role,
                        "family": "ad4",
                        # Its own copy: re-preparing releases it without touching the original.
                        # A ligand's goes into the preparation container (`LigandPrepStore`).
                        **({"payload_id": structure_payload(source_bytes, source_kind, SERIES_PREPARED)}
                           if prep_role == "receptor" else {"pdbqt": bytes(source_bytes)}),
                    }
                ]
            row["binding_site_specs"] = [
                {
                    "name": str(item.get("name") or ""),
                    "source": str(item.get("source") or BindingSiteSource.MANUAL),
                    "source_ref": str(item.get("source_ref") or ""),
                    "center": tuple(item.get("center") or (None, None, None)),
                    "size": tuple(item.get("size") or (None, None, None)),
                    "extra_data": dict(item.get("extra_data") or {}),
                }
                for item in binding_site_specs
            ]
            workflow = dict(metadata.get("workflow") or {})
            active_position = _active_binding_site_position(
                row["binding_site_specs"],
                selected_source_ref=str(workflow.get("selected_cocrystal_key") or "").strip(),
                reference_ligands=workflow.get("reference_ligands"),
            )
            if active_position is not None:
                row["active_binding_site_position"] = active_position
            return row

        def make_row(n_atoms: int) -> dict[str, Any]:
            return finish(_build_row(
                source_file=source_file,
                source_index=source_index,
                name=source_file.stem,
                n_atoms=n_atoms,
                import_batch_id=batch.import_batch_id,
                stored=original,
                current=None,
                metadata=metadata,
                molecule_kind=batch.molecule_kind,
                primary_role=batch.primary_role,
                primary_context=batch.primary_context,
            ))

        if ligand_mol is not None:
            # A small-molecule ligand takes the path every ligand format takes: the same
            # filters, its current form from the kept fragment, then the split.
            yield from record_rows(
                batch=batch, mol=ligand_mol, name=source_file.stem, source_index=source_index,
                make_row=lambda: make_row(0), current=None, criteria=criteria, htp_passes=htp_passes,
                parent_key=molecule_key, source_properties=None, tally=tally,
            )
            _progress_update(progress_cb, index, total_entries)
            continue
        row = make_row(_count_atoms_from_structure_lines(current_path))
        share_current(row, structure_payload(current_path.read_bytes(), current_suffix, series))
        bump(tally, IMPORTED)
        yield row
        if options is not None:
            workflow = dict(metadata.get("workflow") or {})
            ligand_specs_list = _cocrystal_ligand_specs(
                batch=batch,
                source_file=source_file,
                source_index=source_index,
                workflow=workflow,
                options=options,
                scratch=scratch,
            )
            # One frozen receptor snapshot for every complex of this receptor.
            reference_receptor = (
                structure_payload(current_path.read_bytes(), current_suffix, SERIES_REFERENCES)
                if ligand_specs_list
                else None
            )
            for ligand_specs in ligand_specs_list:
                # Freeze the native ligand pose alongside the receptor snapshot so redocking
                # RMSD has a stable reference that prep/3D regen can't move later.
                ligand_current = Path(ligand_specs["path"])
                ligand_bytes = ligand_current.read_bytes()
                ligand_row = _build_row(
                    source_file=source_file,
                    source_index=int(ligand_specs["source_index"]),
                    name=str(ligand_specs["name"] or f"{source_file.stem}_ligand"),
                    n_atoms=int(ligand_specs["n_atoms"] or 0),
                    import_batch_id=batch.import_batch_id,
                    stored=structure_payload(ligand_bytes, "pdb"),
                    current=None,
                    metadata={
                        "state": {"has_3d": True, "has_hs": False, "conformer_count": 1},
                        "workflow_origin": {
                            "receptor_source": str(source_file),
                            "selected_cocrystal_key": str(ligand_specs["selector"] or ""),
                        },
                    },
                    molecule_kind=MoleculeType.SMALL_MOLECULE,
                    primary_role="ligand",
                    primary_context="cocrystal",
                    usage_class=MoleculeUsageClass.REFERENCE,
                )
                share_current(ligand_row, structure_payload(ligand_bytes, "pdb"))
                # This row skips _finalize_ligand_row_from_mol (the receptor route has no ligand
                # Mol), so without this its descriptors stay NULL and any table filter on them
                # drops the reference ligand silently. A .cif source gives all of them (deposited
                # bond orders); a .pdb source gives only PDB_SAFE_DESCRIPTORS.
                ligand_row.update(
                    cocrystal_ligand_descriptors(
                        ligand_current,
                        source_file=source_file,
                        resname=str(ligand_specs["selector"] or "").split(":")[0],
                    )
                )
                ligand_row["complex_spec"] = {
                    "name": f"{source_file.stem}_{ligand_specs['selector']}",
                    "receptor_ref": f"molecule::{source_file}::{source_index}",
                    "reference_receptor_payload_id": reference_receptor,
                    "reference_ligand_payload_id": structure_payload(ligand_bytes, "pdb", SERIES_REFERENCES),
                    "binding_site_position": row.get("active_binding_site_position"),
                    "purpose": "reference",
                    "metadata": {
                        "selected_cocrystal_key": str(ligand_specs.get("selector") or ""),
                    },
                }
                yield ligand_row
        _progress_update(progress_cb, index, total_entries)

def _render_pdb(source_file: Path, target: Path) -> Path | None:
    """`source_file` as a PDB path (itself when it already is one), or None when it can't be
    rendered. What `as_pdb` does, minus the context: the batch's scratch folder outlives it."""
    if normalized_suffix(source_file) == ".pdb":
        return source_file
    return target if to_pdb(source_file, target) else None


def _count_atoms_from_structure_lines(path: Path) -> int:
    count = 0
    with path.open("r", encoding="utf-8", errors="ignore") as handle:
        for line in handle:
            if line.startswith("ATOM") or line.startswith("HETATM"):
                count += 1
    return count

def _cocrystal_ligand_specs(
    *,
    batch: ImportBatchPayload,
    source_file: Path,
    source_index: int,
    workflow: dict[str, Any],
    options: ReceptorImportOptions,
    scratch: Path,
) -> list[dict[str, Any]]:
    # The user-selected cocrystal ligands become references (artifact copies were deselected in the
    # Ligands chips). Fall back to all candidates if an older patch has no explicit selection.
    chosen = workflow.get("reference_ligands")
    if chosen is None:
        chosen = workflow.get("ligand_candidates") or []
    selectors = [str(selector).strip() for selector in list(chosen) if str(selector).strip()]
    specs: list[dict[str, Any]] = []
    for offset, selector in enumerate(selectors, start=1):
        ligand_index = (int(source_index) * 1000) + offset
        ligand_path = scratch / f"cocrystal_{ligand_index}.pdb"
        extracted = extract_component_to_pdb(
            source_file,
            ligand_path,
            selector=selector,
            use_biological_assembly=False,  # extract the cocrystal pose as deposited (ASU coords)
        )
        if extracted is None:
            continue
        resname = str(extracted.get("resname") or "ligand").strip().upper()
        chain_id = str(extracted.get("chain_id") or "").strip()
        resseq = str(extracted.get("resseq") or "").strip()
        ligand_name = "_".join(part for part in (source_file.stem, resname, chain_id, resseq) if part)
        specs.append(
            {
                "name": ligand_name,
                "source_index": ligand_index,
                "path": ligand_path,
                "n_atoms": int(extracted.get("atom_count") or 0),
                "selector": selector,
                "center": tuple(extracted.get("center") or (None, None, None)),
            }
        )
    return specs

# CONECT records, so RDKit perceives connectivity by proximity and every bond comes out single.
# Measured by round-tripping 6 drug-like molecules through a CONECT-less PDB
# (test/test_cocrystal_descriptors.py): these five match the true value 6/6, while
# mw/logp/tpsa/hbd/aromatic_ring_count/fraction_csp3 match 0/6.
# ponytail: the rest stays NULL — a wrong MW is worse than no MW once a table filter reads it.
# This is the last resort: cocrystal_ligand_descriptors tries the CCD first and only lands here for
# a residue name the CCD does not know (a ligand drawn by a tool, named UNL/LIG).
PDB_SAFE_DESCRIPTORS = (
    "fragment_count",
    "ring_count",
    "hetero_atom_count",
    "heavy_atom_count",
    "formal_charge",
)


def cocrystal_ligand_descriptors(
    path: Path, *, source_file: Path | None = None, resname: str = ""
) -> dict[str, Any]:
    """Descriptors for an extracted cocrystal ligand: all of them from a CIF, five from a PDB.

    Bond orders come from the entry mmCIF if the receptor arrived as one, else from the CCD
    component for ``resname`` (cached, ~10 KB). Only if both miss does this fall back to
    PDB_SAFE_DESCRIPTORS, because a PDB alone cannot say.
    """
    from amdockvs.chemistry.descriptors import calculate_basic_descriptors
    from amdockvs.io.ccd_bonds import ccd_component_file, ligand_from_cif

    if not path.exists():
        return {}
    for lookup in (lambda: source_file, lambda: ccd_component_file(resname)):
        cif = lookup()
        if cif is None:
            continue
        mol = ligand_from_cif(cif, path, resname)
        if mol is not None:
            return calculate_basic_descriptors(mol)
    try:
        mol = _load_small_molecule_from_path(path)
    except (OSError, ValueError):  # unreadable or malformed — descriptors are not worth an abort
        return {}
    if mol is None:
        return {}
    values = calculate_basic_descriptors(mol)
    return {key: values[key] for key in PDB_SAFE_DESCRIPTORS if key in values}

def _receptor_import_variant(options: ReceptorImportOptions | None) -> str:
    """Storage-key variant for the options that change the processed file.

    Without it the key is only `source_file::source_index`, so importing one PDB twice with
    different chains (or a different assembly) reuses the key and the second import overwrites
    the first one's `current_path`.
    """
    if options is None:
        return ""
    variant = (
        options.import_mode,
        options.selected_assembly,
        options.use_biological_assembly,
        tuple(options.selected_chain_ids),
        options.remove_non_structural_waters,
        options.remove_cofactors,
        options.remove_altloc,
        options.selected_cocrystal_key,
        None if options.selected_reference_ligands is None else tuple(options.selected_reference_ligands),
        options.selected_metals,
        options.selected_waters,
    )
    # Appended only when chosen: every key written before the cofactor selection existed (and
    # every import that keeps all its cofactors) stays the same, so a re-import still matches.
    if options.selected_cofactors is not None:
        variant += (options.selected_cofactors,)
    return repr(variant)


def _receptor_import_options_from_patch(extra_data_patch: dict[str, Any]) -> ReceptorImportOptions:
    structure = dict(extra_data_patch.get("structure") or {})
    workflow = dict(extra_data_patch.get("workflow") or {})
    import_profile = dict(structure.get("import_profile") or {})
    return ReceptorImportOptions(
        use_biological_assembly=bool(import_profile.get("use_biological_assembly", True)),
        remove_non_structural_waters=bool(import_profile.get("remove_non_structural_waters", True)),
        create_binding_sites_from_components=bool(import_profile.get("create_binding_sites_from_components", False)),
        remove_cofactors=bool(import_profile.get("remove_cofactors", False)),
        remove_altloc=bool(import_profile.get("remove_altloc", True)),
        import_mode=str(workflow.get("import_mode") or "receptor"),
        binding_site_box_size=float(
            import_profile.get("binding_site_box_size")
            or workflow.get("binding_site_box_size")
            or ReceptorImportOptions().binding_site_box_size
        ),
        selected_cocrystal_key=str(workflow.get("selected_cocrystal_key") or ""),
        activity_text=str(workflow.get("activity") or "").strip(),
        selected_chain_ids=tuple(str(chain_id) for chain_id in (import_profile.get("selected_chain_ids") or ())),
        selected_assembly=str(import_profile.get("selected_assembly") or ""),
        selected_reference_ligands=(
            None
            if import_profile.get("selected_reference_ligands") is None
            else tuple(str(selector) for selector in import_profile.get("selected_reference_ligands") or ())
        ),
        selected_metals=_optional_tuple(import_profile.get("selected_metals")),
        grid_box_metals=_optional_tuple(import_profile.get("grid_box_metals")),
        selected_waters=_optional_tuple(import_profile.get("selected_waters")),
        selected_cofactors=_optional_tuple(import_profile.get("selected_cofactors")),
    )


def _optional_tuple(values) -> tuple[str, ...] | None:
    return None if values is None else tuple(str(value) for value in values)

def _active_binding_site_position(
    specs: list[dict[str, Any]],
    *,
    selected_source_ref: str = "",
    reference_ligands: list[str] | tuple[str, ...] | None = None,
) -> int | None:
    """Which of the receptor sites ends up active, by position in its own list.

    None of them has an id yet — they are inserted after the molecule — so the position is the
    only handle available. The sink turns it into a `$ref` and closes the FK with a final UPDATE.
    """
    if not specs:
        return None
    selected = str(selected_source_ref or "").strip()
    if not selected and reference_ligands is not None:
        refs = [str(value).strip() for value in reference_ligands if str(value).strip()]
        if len(refs) == 1:
            selected = refs[0]
    if selected:
        for position, item in enumerate(specs):
            if str(item.get("source_ref") or "") == selected:
                return position
    ligand_positions = [
        position
        for position, item in enumerate(specs)
        if str(item.get("source") or "").strip().lower() == "ligand"
    ]
    if len(ligand_positions) == 1:
        return ligand_positions[0]
    return None

def _load_small_molecule_from_path(path: Path):
    from amdockvs.io.formats import read_mol

    return read_mol(path)
