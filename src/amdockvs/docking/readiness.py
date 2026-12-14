"""Non-visual readiness evaluation for docking and redocking."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable, Mapping

from amdockvs.molecules.scopes import MoleculeScope
from amdockvs.docking.planning import DockingProtocol
from amdockvs.docking.engines.programs import get_docking_program
from amdockvs.core.vocab import MoleculeType


ACTIVE_JOB_STATUSES = ("pending", "running", "staging", "cancel_requested")


@dataclass(frozen=True)
class EntityReadiness:
    total: int = 0
    ready: int = 0
    failed: int = 0
    no_site: int = 0  # receptors left out of a run for having no binding site
    no_site_ids: tuple[int, ...] = ()  # which ones, so a warning can name them
    needs_selection: bool = False
    ready_ids: tuple[int, ...] = ()

    def as_mapping(self) -> dict[str, Any]:
        payload = {
            "needs_selection": self.needs_selection,
            "total": self.total,
            "ready": self.ready,
            "failed": self.failed,
            "no_site": self.no_site,
            "no_site_ids": list(self.no_site_ids),
        }
        if self.ready_ids or not self.needs_selection:
            payload["ready_ids"] = list(self.ready_ids)
        return payload


@dataclass(frozen=True)
class PairReadiness:
    total: int = 0
    already: int = 0
    to_run: int = 0
    by_program: tuple[tuple[str, int], ...] = ()  # (program, pairs to run) per selected protocol

    def as_mapping(self) -> dict[str, Any]:
        return {"total": self.total, "already": self.already, "to_run": self.to_run,
                "by_program": list(self.by_program)}


@dataclass(frozen=True)
class DockingReadiness:
    mode: str
    ligands: EntityReadiness
    receptors: EntityReadiness
    pairs: PairReadiness = field(default_factory=PairReadiness)
    ready_complex_ids: tuple[int, ...] = ()
    total_complexes: int = 0

    @property
    def ready(self) -> bool:
        if self.mode == "redocking":
            return bool(self.ready_complex_ids)
        return (
            not self.ligands.needs_selection
            and self.ligands.ready > 0
            and not self.receptors.needs_selection
            and bool(self.receptors.ready_ids)
        )

    def as_mapping(self) -> dict[str, Any]:
        return {
            "mode": self.mode,
            "ligands": self.ligands.as_mapping(),
            "receptors": self.receptors.as_mapping(),
            "ready_receptor_ids": list(self.receptors.ready_ids),
            "ready_complex_ids": list(self.ready_complex_ids),
            "total_complexes": self.total_complexes,
            "pairs": self.pairs.as_mapping(),
            "ready": self.ready,
        }


class DockingReadinessService:
    """Resolve preparation, grids, failures and already-docked pairs via runtime APIs."""

    def __init__(self, runtime):
        self.runtime = runtime

    def preparation(self, scope: MoleculeScope, *, role_type: str, engine: str) -> EntityReadiness:
        summary = self.runtime.docking.preparation_summary(
            scope,
            role_type=role_type,
            engine=engine,
        )
        return EntityReadiness(
            total=int(summary.get("total") or 0),
            ready=int(summary.get("ready") or 0),
            failed=int(summary.get("failed") or 0),
        )

    def receptors(self, scope: MoleculeScope, *, program: str) -> EntityReadiness:
        program_spec = get_docking_program(program)
        status = self.runtime.docking.check_receptors(program=program, receptor_set=scope)
        counts = dict(status.get("counts") or {})
        receptor_ids = tuple(int(value) for value in (status.get("receptor_ids") or ()) if int(value) > 0)
        missing = dict(status.get("missing") or {})
        no_prep = {int(value) for value in (missing.get("receptors_prepared") or ())}
        no_grid = {int(value) for value in (missing.get("receptor_binding_sites") or ())}
        ready_ids = tuple(value for value in receptor_ids if value not in no_prep and value not in no_grid)
        prep = (
            self.preparation(scope, role_type="receptor", engine=str(program_spec.preparation_engine))
            if program_spec.requires_receptor_preparation
            else EntityReadiness()
        )
        return EntityReadiness(
            total=int(counts.get("receptors_total") or 0),
            ready=int(counts.get("receptors_ready") or 0),
            failed=prep.failed,
            no_site=len(no_grid),
            no_site_ids=tuple(sorted(no_grid)),
            ready_ids=ready_ids,
        )

    def pairs(
        self,
        *,
        ligand_count: int,
        receptor_ids: Iterable[int],
        protocols: Iterable[DockingProtocol],
        skip_existing: bool,
        ligand_scope: MoleculeScope | None = None,
        program: str | None = None,
    ) -> PairReadiness:
        receptors = tuple(sorted({int(value) for value in receptor_ids if int(value) > 0}))
        selected_protocols = tuple(protocols)
        count = max(0, int(ligand_count))
        total = count * len(receptors) if not selected_protocols else 0
        if program:
            primary = get_docking_program(program)
            ready_counts = {(primary.requires_ligand_preparation, primary.preparation_engine): count}
        else:
            ready_counts = {}
        already, by_program = 0, []
        for protocol in selected_protocols:
            spec = get_docking_program(protocol.program)
            key = spec.requires_ligand_preparation, spec.preparation_engine
            if ligand_scope is not None and key not in ready_counts:
                ready_counts[key] = (self.preparation(ligand_scope, role_type="ligand", engine=str(key[1])).ready
                                     if key[0] else self.runtime.molecules.count(ligand_scope))
            each = ready_counts.get(key, count) * len(receptors)
            total += each
            docked = 0
            if each:
                # Under the hash the run will skip with: an older project's, for an unchanged
                # configuration (`check_protocol`), not the one the editor computes.
                stored = self.runtime.docking.stored_protocol_hash(
                    program=protocol.program, protocol_hash=protocol.hash) if protocol.hash else ""
                docked = min(each, self.runtime.docking.count_docked_pairs(
                    engine=str(spec.docking_engine),
                    receptor_ids=list(receptors),
                    protocol_hash=stored or None,
                    program=protocol.program,
                    **({"ligand_scope": ligand_scope} if ligand_scope is not None else {}),
                ))
            already += docked
            by_program.append((protocol.program, each - docked if skip_existing else each))
        already = min(already, total)
        return PairReadiness(
            total=total,
            already=already,
            to_run=max(0, total - already) if skip_existing else total,
            by_program=tuple(by_program),
        )

    def evaluate(
        self,
        *,
        ligand_scope: MoleculeScope | None,
        receptor_scope: MoleculeScope | None,
        protocols: Iterable[DockingProtocol],
        program: str,
        skip_existing: bool,
        ligand_needs_selection: bool = False,
        receptor_needs_selection: bool = False,
    ) -> DockingReadiness:
        selected_protocols = tuple(protocols)
        program_spec = get_docking_program(program)
        prep_engine = str(program_spec.preparation_engine)
        ligand_count = (
            int(self.runtime.molecules.count(ligand_scope))
            if ligand_scope is not None and not program_spec.requires_ligand_preparation
            else 0
        )
        ligands = (
            EntityReadiness(needs_selection=True)
            if ligand_needs_selection or ligand_scope is None
            else (
                self.preparation(ligand_scope, role_type="ligand", engine=prep_engine)
                if program_spec.requires_ligand_preparation
                else EntityReadiness(total=ligand_count, ready=ligand_count)
            )
        )
        receptors = (
            EntityReadiness(needs_selection=True)
            if receptor_needs_selection or receptor_scope is None
            else self.receptors(receptor_scope, program=program)
        )
        pairs = self.pairs(
            ligand_count=0 if ligands.needs_selection else ligands.ready,
            receptor_ids=() if receptors.needs_selection else receptors.ready_ids,
            protocols=selected_protocols,
            skip_existing=skip_existing,
            ligand_scope=None if ligands.needs_selection else ligand_scope,
            program=program,
        )
        return DockingReadiness(
            mode="docking",
            ligands=ligands,
            receptors=receptors,
            pairs=pairs,
        )

    def evaluate_redocking(
        self,
        *,
        program: str,
        ligand_type: str = MoleculeType.SMALL_MOLECULE,
        receptor_type: str = MoleculeType.PROTEIN,
        ligand_ids: Iterable[int] = (),
        receptor_ids: Iterable[int] = (),
    ) -> DockingReadiness:
        """The original pairs a redocking would run. Picked ligands and receptors narrow the
        pairs, never break them: a pair is in when its ligand (and its receptor) is picked."""
        picked_ligands = {int(value) for value in ligand_ids}
        picked_receptors = {int(value) for value in receptor_ids}
        complexes = tuple(
            row for row in self.runtime.complexes.stream(purpose="redocking,reference")
            if (not picked_ligands or int(getattr(row, "ligand_molecule_id", 0) or 0) in picked_ligands)
            and (not picked_receptors or int(getattr(row, "receptor_molecule_id", 0) or 0) in picked_receptors)
        )
        pair_ligands = sorted({int(getattr(row, "ligand_molecule_id", 0) or 0) for row in complexes})
        pair_receptors = sorted({int(getattr(row, "receptor_molecule_id", 0) or 0) for row in complexes})
        program_spec = get_docking_program(program)
        prep_engine = str(program_spec.preparation_engine)
        ligand_scope = self.runtime.molecules.filter(
            self.runtime.molecules.all(),
            filters={
                "id__in": pair_ligands or [0],
                "is_ligand": True,
                "molecule_type": ligand_type,
                "excluded": False,
            },
        )
        prepared_ligand_scope = (
            self.runtime.molecules.filter(
                ligand_scope,
                filters={"prepared": True, "prepared_engine_key": prep_engine},
            )
            if program_spec.requires_ligand_preparation
            else ligand_scope
        )
        prepared_ligand_ids = {
            int(value)
            for value in self.runtime.molecules.stream_ids(prepared_ligand_scope)
            if int(value) > 0
        }
        receptor_scope = self.runtime.molecules.filter(
            self.runtime.molecules.all(),
            filters={
                "id__in": pair_receptors or [0],
                "is_receptor": True,
                "molecule_type": receptor_type,
                "excluded": False,
            },
        )
        receptor_status = self.receptors(receptor_scope, program=program)
        ready_receptors = set(receptor_status.ready_ids)
        ready_complex_ids = tuple(
            int(getattr(row, "id", 0) or 0)
            for row in complexes
            if int(getattr(row, "id", 0) or 0) > 0
            and int(getattr(row, "ligand_molecule_id", 0) or 0) in prepared_ligand_ids
            and int(getattr(row, "receptor_molecule_id", 0) or 0) in ready_receptors
        )
        ligand_prep = (
            self.preparation(ligand_scope, role_type="ligand", engine=prep_engine)
            if program_spec.requires_ligand_preparation
            else EntityReadiness()
        )
        ligands = EntityReadiness(
            total=len(pair_ligands),
            ready=len(prepared_ligand_ids),
            failed=ligand_prep.failed,
        )
        receptors = EntityReadiness(  # distinct receptors: one can hold several reference ligands
            total=len(pair_receptors),
            ready=len(ready_receptors),
            failed=receptor_status.failed,
            ready_ids=receptor_status.ready_ids,
        )
        return DockingReadiness(
            mode="redocking",
            ligands=ligands,
            receptors=receptors,
            ready_complex_ids=ready_complex_ids,
            total_complexes=len(complexes),
        )

    def conflict(
        self,
        signature: str,
        launched_signatures: Mapping[str, str],
        programs: Iterable[str] = (),
        launched_programs: Mapping[str, frozenset] | None = None,
    ) -> tuple[str, str]:
        """Only an identical run is refused. A run of other programs than the active ones goes
        without a word: the engine runs both, or queues one, by what each asks of the executor.
        One that shares a program with an active run (or with one launched elsewhere) asks."""
        active = [
            job
            for job in self.runtime.list_jobs(statuses=ACTIVE_JOB_STATUSES)
            if "docking" in str(job.task_type or "").lower()
        ]
        if not active:
            return ("none", "")
        known = {launched_signatures.get(str(job.job_id)) for job in active}
        if signature in known:
            return ("error", "An identical docking job (same molecules and settings) is already queued or running.")
        if launched_programs is None:
            return ("warning", "Another docking job is already queued or running with different settings.")
        wanted = set(programs)
        shared = set()
        for job in active:
            theirs = launched_programs.get(str(job.job_id))
            if theirs is None:  # launched elsewhere or in an earlier session: its programs are not known here
                return ("warning", "Another docking job is already queued or running with different settings.")
            shared |= wanted & set(theirs)
        if not shared:
            return ("none", "")
        return ("warning", f"A docking job of {', '.join(sorted(shared))} is already queued or running "
                           "with different settings; this one shares its executor's resources.")


__all__ = [
    "ACTIVE_JOB_STATUSES",
    "DockingReadiness",
    "DockingReadinessService",
    "EntityReadiness",
    "PairReadiness",
]
