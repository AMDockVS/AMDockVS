"""Split a raw library into shards, without materializing a single molecule row.

An `htpvs` import is the normal import minus the expensive half: the feed is the same cheap
byte-level record splitter (`loaders.stream_import_payload_batches`), but the records end up
in shard containers instead of being parsed into rows of the project database.

Workers do the whole of it: each filters its span, encodes the survivors and writes them as a
part (`write_ligand_span`); the parent only commits the parts (`ShardImportWriter`). A record's
id is planned, not counted: its ordinal in the source file times F (`fan_out`), and a fragment
split off it the next ids. So the ids depend neither on which task finished first nor on what a
filter dropped, and a killed import resumes without duplicates. A filter leaves holes.

A shard is not a file in the source's format: it is a container (`ms_flow.core.data.shard`)
holding the raw record bytes, with the format in its header. Nothing downstream sniffs an
extension. The ordinal also stays in the `source_index` column.
"""

from __future__ import annotations

import io
import json
from collections.abc import Mapping
from pathlib import Path
from typing import Any, Iterator
from uuid import uuid4

from ms_flow.core.data.shard import SUFFIX
from amdockvs.core.constants import ShardKind

from amdockvs.io.import_stats import (FILTERED_PREFILTER, IMPORTED, MULTI_MODEL_PDBQT, TOO_MANY_FRAGMENTS,
                                      UNREADABLE, bump, write_import_stats)
from amdockvs.io.parsers import iter_record_span
from amdockvs.io.loaders import verify_source_version
from amdockvs.io.payloads import ImportBatchPayload
from amdockvs.io.rows import cull_mol, htp_mol_filter
from amdockvs.core.vocab import FileFormat

SHARD_SUFFIX = SUFFIX  # an Arrow container: X.arrows with X.arrows.index beside it

# Records per shard. Not a setting: the shard is the unit of retry and of the smallest task an
# engine is handed (a GPU engine stacks several per task), and storage cost is flat across sizes
# (measured 2026-11-19, docs/pending_stack_2026-11-19.md). A user value of 10 once turned a 3.8M
# library into 385k shards. Callers that need another size (tests) pass `shard_size=`.
SHARD_RECORDS = 256

# What the container stamps in the header so a reader knows how to parse a record's bytes.
_PAYLOAD_KIND = {
    FileFormat.SDF: ShardKind.SDF,
    FileFormat.SMILES: ShardKind.SMILES,
    FileFormat.PDBQT: ShardKind.PDBQT,
}


def payload_kind_for(input_format: str) -> int:
    return _PAYLOAD_KIND.get(str(input_format or ""), ShardKind.BYTES)


FORMAT_FOR_KIND = {kind: fmt for fmt, kind in _PAYLOAD_KIND.items()}

# A library record has a local id (its position in its import, the `id` column of its shard) and
# a project-wide one: the import's ranges (`ms_flow.strata.reserve`) map one to the other, from the
# same sequence the molecules take theirs from. So one int tells a library record from a molecule,
# and the project-wide id is what a table, a set, a fingerprint matrix or a prediction file keeps.


def library_id(ranges, local_id: int) -> int:
    """The project-wide id of a record, from its import's ranges (`RecordRanges.for_scope`)."""
    from ms_flow.strata import record_id

    found = record_id(tuple(ranges), int(local_id))
    if found is None:
        raise KeyError(f"library record {local_id} has no project-wide id")
    return found


def shard_number(row: Any) -> int | None:
    """A catalog shard's number inside its file, as `Shard.open(shard=)` takes it (ids restart per
    import, so they are no address); None = the whole file. Takes a shard row
    (`ms_flow.core.data.catalog.shards`), a dict or an object."""
    get = row.get if isinstance(row, Mapping) else (lambda key: getattr(row, key, None))
    number = get("shard_index")
    return None if number is None else int(number)


def mol_from_record(raw: str, input_format: str):
    """One record's raw text -> an RDKit molecule, or None. Shared with the shard pipeline,
    which is the other place that has to turn a stored record back into chemistry."""
    from rdkit import Chem

    if input_format == FileFormat.SDF:
        supplier = Chem.ForwardSDMolSupplier(io.BytesIO(str(raw).encode()), sanitize=True, removeHs=False)
        return next(iter(supplier), None)
    if input_format == FileFormat.MOL2:
        from amdockvs.io.formats import mol_from_mol2_block

        return mol_from_mol2_block(raw)
    if input_format == FileFormat.SMILES:
        tokens = str(raw).strip().split(maxsplit=1)
        if not tokens:
            return None
        mol = Chem.MolFromSmiles(tokens[0])
        # The rest of the line is the record's name, and a shard has no row to keep it in:
        # identity has to travel inside the molecule or it is gone after the first transform.
        if mol is not None and len(tokens) > 1:
            mol.SetProp("_Name", tokens[1].strip())
        return mol
    return None


def smiles_record(raw: str, parse_config: dict[str, Any]) -> str:
    """One SMILES-table line -> `SMILES name`, which is what a shard record has to be.

    A shard header says SMILES and nothing else: the source's delimiter, column order and
    header do not travel with it. So the dialect is applied once, here, on the way in — and
    every reader downstream (`mol_from_record`, the preparation step, the cluster script) gets
    a line it can parse with no knowledge of where it came from.
    """
    from amdockvs.io.transformers.smiles import smiles_table_columns, smiles_tokens

    tokens = smiles_tokens(raw, parse_config or {})
    if not tokens:
        return ""
    smiles_col, name_col = smiles_table_columns(parse_config or {})
    smiles = tokens[smiles_col] if 0 <= smiles_col < len(tokens) else tokens[0]
    name = tokens[name_col] if name_col is not None and 0 <= name_col < len(tokens) else ""
    return f"{smiles} {name}".strip()


def _sdf_record(mol) -> str:
    from rdkit import Chem

    if mol is None:
        return ""
    buffer = io.StringIO()
    with Chem.SDWriter(buffer) as writer:
        writer.write(mol)
    return buffer.getvalue()


def stored_record_format(input_format: str) -> str:
    """The format a shard stores a record of `input_format` in.

    A container holds molecules, as SDF or as SMILES, and nothing else: everything that is not a
    SMILES table is stored as the SDF it parses to. This is not always the format the record was
    read in, which is what makes it worth naming - parsing a converted record back in its source
    format fails every time, and the header would promise a format the bytes are not in.
    """
    return FileFormat.SMILES if input_format == FileFormat.SMILES else FileFormat.SDF


def _span_candidates(batch: ImportBatchPayload) -> Iterator[tuple[int, str, Any, dict | None]]:
    """The records of a byte range of a library file (SDF, mol2, SMILES table), each with the
    extra columns of a SMILES table (None for the other formats: their tags are on the molecule)."""
    from amdockvs.io.transformers.smiles import smiles_table_columns, smiles_tokens

    config = dict(batch.parse_config or {})
    header = [str(name or "").strip() for name in config.get("header_names") or ()]
    used = set(smiles_table_columns(config))
    for record in iter_record_span(
        file_path=batch.file_path,
        input_format=batch.input_format,
        offset=batch.span_offset,
        end=batch.span_end,
        first_index=batch.span_first_index,
        delimiter=str((batch.parse_config or {}).get("delimiter") or " "),
    ):
        raw = str(record.get("raw") or "")
        mol, columns = None, None
        if batch.input_format == FileFormat.SMILES:
            tokens = smiles_tokens(raw, config) if header else ()
            columns = {name: tokens[i] for i, name in enumerate(header)
                       if name and i not in used and i < len(tokens) and tokens[i]}
            raw = smiles_record(raw, config)
        if batch.input_format == FileFormat.MOL2:
            # Parsed once: the molecule the filter judges is the one that was written out, so
            # the filter decides on chemistry and a filtered import stores what an unfiltered
            # one would.
            mol = mol_from_record(raw, FileFormat.MOL2)
            raw = _sdf_record(mol)
        yield int(record["source_index"]), raw, mol, columns


def _structure_candidates(batch: ImportBatchPayload) -> Iterator[tuple[int, str, Any, None]]:
    """The records of a feed that carries no byte range.

    A format with no record separator — one mol/mdl block, a PDB, a PDBQT, an mmCIF — is fed as
    entries rather than as a byte range, so `span_offset` is -1. There is no offset to seek to
    (seeking to -1 is the `OSError: [Errno 22]` this used to raise), and no span reader knows how
    to cut the file into records. It is read here with the reader the row import uses, and each
    molecule is stored as SDF, so the shard route accepts every format the ligand dialog offers.
    """
    from amdockvs.io.formats import is_readable, read_mols

    if not is_readable(batch.file_path):
        raise ValueError(
            f"{batch.file_path.name} cannot be stored as a screening-library shard: a shard holds "
            f"molecules and '{batch.input_format}' is not a molecular format this import reads. "
            "Import it into the project's molecules instead of as a library."
        )
    first_index = int((list(batch.records) or list(batch.entries) or [{}])[0].get("source_index") or 0)
    stored = 0
    for position, mol in enumerate(read_mols(batch.file_path)):
        if mol is not None and not (mol.HasProp("_Name") and mol.GetProp("_Name").strip()):  # a PDB(QT) names none
            mol.SetProp("_Name", Path(batch.file_path).stem)
        record = _sdf_record(mol)
        if not record:
            continue
        stored += 1
        yield first_index + position, record, mol, None
    if not stored:
        # Silence here would be an import that completes with nothing in it: this file is the
        # whole record, so failing to read it is a failed import, not a filtered-out molecule.
        raise ValueError(
            f"No molecule could be read from {batch.file_path.name}: there is nothing to store "
            "as a shard record."
        )


def filter_ligand_span(payload: dict[str, Any]) -> list[dict[str, Any]]:
    """One span of a source file -> the records that survive the prefilter.

    The worker half of the import: parsing (and therefore the filter) is where the CPU goes,
    so it runs in parallel; the surviving bytes travel back to the parent, which is the only
    process that writes shards.
    """
    from amdockvs.io.transformers.sdf import _mol_source_properties

    batch = ImportBatchPayload.model_validate(payload)
    passes = htp_mol_filter(batch.prefilter, batch.molecule_kind)
    record_format = stored_record_format(batch.input_format)  # what each candidate's bytes are in
    stored_format = record_format
    prepare = _preparation(batch.prefilter)
    if prepare is not None and _needs_sdf(batch.prefilter):
        stored_format = FileFormat.SDF  # explicit Hs and 3D coordinates don't survive a SMILES
    spanned = batch.span_count > 0 and batch.span_offset >= 0
    small = str(batch.molecule_kind or "small_molecule") == "small_molecule"
    records: list[tuple[int, str]] = []
    info: list[dict[str, Any]] = []  # per record: its structure fields, properties and activities
    tally: dict[str, int] = {}
    identity = batch.prefilter.identity_keys() if batch.prefilter else ()
    # A PDBQT file already is the ad4 input: kept to register it as prepared (no re-preparation).
    pdbqt = FileFormat.PDBQT if str(batch.input_format) == FileFormat.PDBQT and not spanned else None
    if pdbqt and _pdbqt_models(batch.file_path) > 1:
        # Several models of one molecule are poses, a docking result: not a ligand to screen.
        return [{"import_batch_id": batch.import_batch_id, "input_format": stored_format,
                 "records": [], "info": [], "tally": {MULTI_MODEL_PDBQT: 1}}]
    for source_index, raw, mol, columns in (_span_candidates(batch) if spanned else _structure_candidates(batch)):
        if not raw:
            continue
        # Every record is parsed, filter or not: one that does not read is not a molecule, and
        # a library that looks clean but isn't costs more at docking time than the parse here.
        mol = mol if mol is not None else mol_from_record(raw, record_format)
        if mol is None or not mol.GetNumAtoms():  # an empty block parses, but is no molecule
            bump(tally, UNREADABLE)
            continue
        properties = columns if columns is not None else _mol_source_properties(mol)
        kept = passes is None or passes(cull_mol(mol, batch))
        if prepare is None:
            if not kept:
                bump(tally, FILTERED_PREFILTER)
                continue
            out = [(_largest_fragment(mol) if small else mol, True)]
        else:
            # Each molecule of the record is judged on its own, as a row import judges it: the
            # record's own may be filtered out while a fragment split off it is kept.
            out, reason = prepare(mol, batch.molecule_kind, keep_record=kept, passes=passes)
            if not kept or reason:
                bump(tally, reason or FILTERED_PREFILTER)
        for stored, own in out:
            text = raw if stored is mol and stored_format == record_format else _stored_record(stored, stored_format)
            if not text:
                continue
            records.append((source_index, text))
            info.append(_record_info(stored, properties, prefilter=batch.prefilter if own else None))
            if identity:
                from amdockvs.io.rows import identity_fields

                info[-1]["identity"] = identity_fields(stored, identity)
            # Only the file's own molecule, unchanged: a cut or a preparation made another one.
            info[-1]["prepared"] = pdbqt and stored is mol and prepare is None
    if pdbqt and len(info) == 1 and info[0]["prepared"]:
        info[0]["prepared"] = Path(batch.file_path).read_text()
    else:
        for item in info:
            item["prepared"] = None
    return [
        {
            "import_batch_id": batch.import_batch_id,
            "input_format": stored_format,
            "records": records,
            "info": info,
            "tally": tally,
        }
    ]


def _pdbqt_models(path) -> int:
    import re

    return len(re.findall(rb"^MODEL\b", Path(path).read_bytes(), flags=re.MULTILINE))


def _record_info(mol, properties: dict[str, str], *, prefilter) -> dict[str, Any]:
    """What a molecule row keeps of a stored molecule besides its bytes: the structure fields
    (read off the molecule already parsed: no extra parse), the record's properties (SD tags or
    a table's extra columns: external ids, assay values) and, for the record's own molecule, the
    activities the import maps from them."""
    from amdockvs.chemistry.state import molecule_state_metadata

    state = molecule_state_metadata(mol)["state"]
    activities = []
    if prefilter is not None and properties:
        listed = [{"key": key, "value_text": value} for key, value in properties.items()]
        activities = [spec for spec in prefilter.activity_specs_from_properties(listed) or ()
                      if spec.get("value") is not None]
    return {"n_atoms": int(mol.GetNumAtoms()), "has_3d": bool(state["has_3d"]),
            "has_hs": bool(state["has_hs"]), "conformer_count": int(state["conformer_count"]),
            "properties": properties, "activities": activities}


def _preparation(prefilter):
    """The record -> prepared records step when the import asked for any preparation, else None.

    It is what a row import does to a small molecule (`io/rows.evaluate_ligand_mol` and
    `transformers/rows._split_fragment_rows`): keep the largest ligand fragment, add Hs /
    3D / canonical tautomer to it, and with `split_fragments` add each co-component worth
    keeping as its own record, named `<name> [fragNN]` and prepared the same way. Without
    any of these the shard keeps the raw bytes, which is the cheap path a library import is for.
    """
    if prefilter is None or not (prefilter.prep_active() or prefilter.split_fragments):
        return None

    def prepare(mol, molecule_kind: str, *, keep_record: bool = True, passes=None):
        """-> ([(molecule, is the record's own)], why the record's own was dropped or None).
        ``keep_record``: the record's own molecule passed the filter. ``passes`` is that
        filter, which every split-off fragment has to pass on its own too."""
        from amdockvs.io.rows import evaluate_ligand_mol, prep_ligand_mol
        from amdockvs.molecules.fragments import extra_fragment_molecules

        name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
        out, reason = [], None
        if keep_record:
            decision, reason = evaluate_ligand_mol(mol=mol, metadata=None, prefilter=prefilter, molecule_kind=molecule_kind)
            if decision is not None:
                kept = decision.kept_mol
                for key in mol.GetPropNames():  # the record's SD tags (activity, ids) stay on what it keeps
                    if not kept.HasProp(key):
                        kept.SetProp(key, mol.GetProp(key))
                kept.SetProp("_Name", name)
                out.append((kept, True))
        if prefilter.split_fragments:
            for fragment_index, fragment in extra_fragment_molecules(mol):
                if passes is not None and not passes(fragment):
                    continue
                fragment = prep_ligand_mol(fragment, prefilter)
                fragment.SetProp("_Name", f"{name} [frag{fragment_index:02d}]")
                out.append((fragment, False))
        return out, reason

    return prepare


def _largest_fragment(mol):
    """The molecule itself when it is one, else its largest ligand fragment (the one a row
    import keeps, `largest_ligand_fragment`) with the record's name and SD tags."""
    from rdkit import Chem

    from amdockvs.molecules.fragments import largest_ligand_fragment

    if len(Chem.GetMolFrags(mol, sanitizeFrags=False)) <= 1:
        return mol
    kept = largest_ligand_fragment(mol)
    if kept is mol:
        return mol
    for key in mol.GetPropNames():
        if not kept.HasProp(key):
            kept.SetProp(key, mol.GetProp(key))
    if mol.HasProp("_Name"):
        kept.SetProp("_Name", mol.GetProp("_Name"))
    return kept


def _needs_sdf(prefilter) -> bool:
    return bool(prefilter.add_hs or prefilter.gen_3d)


def _stored_record(mol, stored_format: str) -> str:
    if stored_format == FileFormat.SMILES:
        from rdkit import Chem

        name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
        return f"{Chem.MolToSmiles(mol)} {name}".strip()
    return _sdf_record(mol)


# Ids a record may take: its own and its fragments' (ordinal * F + k). F = 1 without fan-out.
FAN_OUT = 8
STRATA_BLOCK = 65_536  # Local positions reserved when an input grows beyond its estimate.
_ID_LIMIT = 1 << 32  # local ids of one import (the project-wide ones are int64)


def fan_out(prefilter) -> int:
    return FAN_OUT if prefilter is not None and getattr(prefilter, "split_fragments", False) else 1


def write_ligand_span(payload: dict[str, Any], progress_cb=None) -> list[dict[str, Any]]:
    """One span of a source file -> one part of molecule rows, written here; its receipt goes back.

    ``payload["part"]``: where (``dir``), as what (``id``, ``role``, ``generation_id``), how big
    (``shard_records`` rows a shard) and the import's id ranges (``ranges``: [start, stop, first
    id] of its local ids, reserved by the feed). A row's project id is its local one (ordinal * F
    + k) through those ranges, so it depends neither on task order nor on what a filter dropped.
    More than F molecules from one record: the record is skipped, the import goes on.
    """
    from ms_flow.core.data.catalog import file_row
    from ms_flow.strata import RecordRange, record_id

    from amdockvs.core.vocab import MoleculeType, MoleculeUsageClass
    from amdockvs.project.molecule_schema import ROLE_LIGAND, write_part

    payload = dict(payload)
    part = dict(payload.pop("part"))
    batch = ImportBatchPayload.model_validate(payload)
    version = part.get("source_version")
    if version is not None:
        verify_source_version(batch.file_path, version)
    width = fan_out(batch.prefilter)
    if batch.span_count > 0 and batch.span_offset >= 0:
        end = batch.span_first_index + batch.span_count
        if end * width > _ID_LIMIT:
            raise ValueError(_over_the_bits(batch.file_path, end, width))
    (group,) = filter_ligand_span(payload)
    if version is not None:
        verify_source_version(batch.file_path, version)
    records, info, tally = group["records"], group["info"], group["tally"]
    fmt = group["input_format"]
    scope = int(batch.import_batch_id)
    ranges = tuple(RecordRange(scope, *map(int, item)) for item in part["ranges"])
    mtype = str(batch.molecule_kind or MoleculeType.SMALL_MOLECULE)
    from amdockvs.io.rows import identity_representations

    rows, activities, preps, representations, at = [], [], [], [], 0
    while at < len(records):
        ordinal, first = records[at][0], at
        while at < len(records) and records[at][0] == ordinal:
            at += 1
        if at - first > width:  # its ids would run into the next record's
            bump(tally, TOO_MANY_FRAGMENTS)
            continue
        for k in range(at - first):
            text, fields = records[first + k][1], info[first + k]
            mid = record_id(ranges, ordinal * width + k)
            if mid is None:
                raise ValueError(f"{Path(batch.file_path).name}: record {ordinal} has no reserved id")
            name, smiles = _record_name(text, fmt)
            properties = fields["properties"]
            rows.append({
                "id": mid, "name": name, "molecule_type": mtype, "usage_class": MoleculeUsageClass.GENERAL,
                "role_mask": ROLE_LIGAND, "format": fmt, "record": text.encode("utf-8"),
                "import_batch_id": scope, "source_index": ordinal, "n_atoms": fields["n_atoms"],
                "has_3d": fields["has_3d"], "has_hs": fields["has_hs"], "is_minimized": False,
                "conformer_count": fields["conformer_count"], "extra_data_json": "{}", "smiles": smiles,
                "inchikey": "", "properties_json": json.dumps(properties) if properties else None,
            })
            activities += [{**spec, "molecule_id": mid} for spec in fields["activities"]]
            representations += identity_representations(fields.get("identity") or {}, molecule_id=mid)
            if fields.get("prepared"):
                preps.append({"molecule_id": mid, "family": "ad4", "pdbqt": fields["prepared"]})
    bump(tally, IMPORTED, len(rows))
    # ponytail: a retried span counts twice, as in the rows path; count in the sink if that matters
    write_import_stats(batch.storage_dir, tally)
    if not rows:
        return []
    path = Path(part["dir"]) / f".part-{uuid4().hex[:16]}.arrows"
    path.parent.mkdir(parents=True, exist_ok=True)
    write_part(path, rows, molecule_type=mtype, shard_size=max(1, int(part["shard_records"])), scope=scope)
    receipt = file_row(path, part=str(part["id"]), role=str(part["role"]), generation_id=part["generation_id"])
    receipt["import_batch_id"] = scope
    if activities:
        receipt["activities"] = activities
    if preps:
        receipt["preps"] = preps
    if representations:
        receipt["representations"] = representations
    return [receipt]


def _record_name(text: str, fmt: str) -> tuple[str, str]:
    """(name, smiles) read off a stored record's text, without parsing it."""
    if fmt == FileFormat.SMILES:
        tokens = text.strip().split(maxsplit=1)
        return (tokens[1].strip() if len(tokens) > 1 else ""), (tokens[0] if tokens else "")
    return text.split("\n", 1)[0].strip(), ""


def _over_the_bits(path, records: int, width: int) -> str:
    return (f"{Path(path).name}: {records} records do not fit the record ids of one source "
            f"(at most {_ID_LIMIT // width} with {width} id(s) a record). Split the file.")


class ShardImportWriter:
    """The import's sink: the parts the workers wrote, committed into the molecule containers of
    their ``(version, role)`` (one `catalog.ContainerWriter` each), idempotent by part id. Holds
    no row.

    A batch's `n_imported` is what its committed shards hold, read from the catalog when the job
    ends or stops: set, never added to, so a replay or a resume counts nothing twice.
    """

    def __init__(self, *, project_db: Any, generation_id: int | None, prefix: str = "") -> None:
        self._project_db, self._generation_id, self._prefix = project_db, generation_id, prefix
        self._writers: dict[tuple[int, str], Any] = {}
        self._batches: set[int] = set()
        self._role: str | None = None
        self._activities: dict[tuple[int, str], dict] = {}  # by (molecule, endpoint): a replay adds none
        self.failed: list[str] = []

    def write(self, results: list) -> None:
        from ms_flow.core.data import catalog

        from amdockvs.project.molecule_schema import ROLE_LIGAND
        from amdockvs.project.strata_store import _molecule_index_summary

        groups: dict[tuple[int, str], list[dict]] = {}
        activities: dict[str, list[dict]] = {}
        preps: dict[str, list[dict]] = {}
        representations: dict[str, list[dict]] = {}
        for result in results:
            for receipt in list(result or []):
                if receipt.get("activities") or receipt.get("preps") or receipt.get("representations"):
                    receipt = dict(receipt)
                    activities[str(receipt["part"])] = receipt.pop("activities", None) or []
                    preps[str(receipt["part"])] = receipt.pop("preps", None) or []
                    representations[str(receipt["part"])] = receipt.pop("representations", None) or []
                if receipt.get("import_batch_id") is not None:
                    self._batches.add(int(receipt["import_batch_id"]))
                groups.setdefault((int(receipt["generation_id"]), str(receipt["role"])), []).append(receipt)
                self._role = str(receipt["role"])
        for (version, role), receipts in groups.items():
            writer = self._writers.get((version, role))
            if writer is None:
                writer = self._writers[(version, role)] = catalog.ContainerWriter(
                    self._project_db, Path(receipts[0]["path"]).parent, generation_id=version, role=role,
                    prefix=self._prefix, index_summary=_molecule_index_summary)
            done = writer.commit_parts(receipts)
            self.failed += [r["error"] for r in done if r.get("error")]
            for r in done:
                for spec in activities.get(str(r["part"]), ()) if not r.get("error") else ():
                    self._activities[(int(spec["molecule_id"]), str(spec.get("activity_type") or ""))] = spec
            committed = [str(r["part"]) for r in done if not r.get("error")]
            self._store_preps([p for part in committed for p in preps.get(part, ())])
            identity = [row for part in committed for row in representations.get(part, ())]
            if identity:  # where the alerts job and the rows path put them, so every reader finds them
                from amdockvs.project.strata_store import MoleculeRepresentationStore

                MoleculeRepresentationStore(self._project_db).upsert(identity)
            files = {catalog.split_shard_id(s)[0] for r in done for s in r.get("shards") or ()}
            if files:
                catalog.or_container_role_mask(self._project_db, files, ROLE_LIGAND)

    def _store_preps(self, preps: list[dict]) -> None:
        """Imported PDBQT files, registered as their molecules' ad4 preparation, as the rows path
        does. Written as they commit, not held: a PDBQT library is all of them."""
        if not preps:
            return
        from amdockvs.core.constants import SERIES_PREPARED
        from amdockvs.core.payloads import structure_payload
        from amdockvs.project.strata_sinks import _put_payloads
        from amdockvs.project.strata_store import LigandPrepStore

        # ponytail: a replayed part stores its PDBQT again (the older payload becomes dead bytes)
        rows = [{"molecule_id": p["molecule_id"], "family": p["family"],
                 "payload_id": structure_payload(p["pdbqt"], "pdbqt", SERIES_PREPARED)} for p in preps]
        _put_payloads(self._project_db, rows)
        LigandPrepStore(self._project_db).upsert(rows)

    def handle(self, chunk_id: str, result: Any) -> None:
        self.write([result])

    def on_error(self, chunk_id: str, error: str) -> None:
        """A failed span wrote no part: nothing to undo, a resume runs it again."""

    def flush(self) -> None:
        try:
            self.close()
            if self.failed:
                raise RuntimeError(f"{len(self.failed)} part(s) not committed, first: {self.failed[0]}")
        finally:
            self._count()

    def close(self) -> None:
        """What a stopped job keeps: what committed, counted."""
        for writer in self._writers.values():
            writer.close()
        self._writers.clear()
        if self._activities:  # the import's activities, as the rows path stores them
            from amdockvs.project.strata_store import ActivityStore

            ActivityStore(self._project_db).upsert(list(self._activities.values()))
            self._activities.clear()
        self._count()

    def _count(self) -> None:
        from amdockvs.io.batches import set_imported

        if self._role is not None:
            set_imported(self._project_db, self._batches, role=self._role, generation_id=self._generation_id)


def shard_import_writer(params: dict, config: dict) -> ShardImportWriter:
    """`result_handler_factory` of the import."""
    return ShardImportWriter(project_db=config["project_db"], generation_id=params.get("generation_id"),
                             prefix=f"{params.get('run') or ''}:")


__all__ = [
    "FORMAT_FOR_KIND",
    "SHARD_SUFFIX",
    "ShardImportWriter",
    "fan_out",
    "library_id",
    "filter_ligand_span",
    "mol_from_record",
    "payload_kind_for",
    "shard_import_writer",
    "write_ligand_span",
    "smiles_record",
]
