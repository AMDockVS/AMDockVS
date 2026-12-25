from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence
import math
from uuid import uuid4

from amdockvs.chemistry.conformers import DEFAULT_EMBED_TIMEOUT_S, normalize_embed_timeout
from amdockvs.chemistry.pipeline import LIGAND_STEPS, normalize_steps
from amdockvs.chemistry.protonation import GpuSupport, known_pkasso_gpu_support, pkasso_gpu_support
from amdockvs.project.strata_query import strata_count as db_count

from amdockvs.chemistry.jobs import (
    LigandChemistryJobParams,
    ReceptorChemistryJobParams,
    ReceptorPredictionJobParams,
    ligand_chemistry_job,
    prediction_scope_spec,
    receptor_chemistry_job,
    receptor_prediction_job,
)
from amdockvs.chemistry.tools.esmfold import ESM_TOKEN_ENV, FAST_MODEL, api_token
from amdockvs.core.configuration import auto_chunk_size
from amdockvs.core.constants import DEFAULT_LOCAL_CPU_EXECUTOR
from amdockvs.molecules.api import ensure_molecule_set_ref
from amdockvs.project.sets import MoleculeSetRef
from amdockvs.project.summaries import JobStatus
from amdockvs.molecules.scopes import MoleculeScope, is_molecule_scope, scope_payload
from amdockvs.integrations.envs import (
    ProtonationToolStatus,
    install_protonation_tool,
    protonation_tool_status,
)


@dataclass
class ChemistryAPI:
    runtime: Any

    def small_molecule_protonation_tool_status(self, name: str) -> ProtonationToolStatus:
        return protonation_tool_status(self.runtime, name)

    def receptor_protonation_tool_status(self, name: str) -> ProtonationToolStatus:
        if str(name).strip().lower() not in {"reduce", "pdb2pqr", "openmm"}:
            raise ValueError("Protein preparation uses reduce, pdb2pqr or openmm.")
        return protonation_tool_status(self.runtime, name)

    def install_small_molecule_protonation_tool(self, name: str) -> ProtonationToolStatus:
        return install_protonation_tool(self.runtime, name)

    def pkasso_gpu_support(self) -> GpuSupport:
        """Whether pKasso's Uni-pKa can run on this machine's GPU. Takes seconds the first time
        for an installation (it starts PyTorch and CUDA there): not on a GUI thread."""
        status = protonation_tool_status(self.runtime, "pkasso")
        if not status.installed or status.command is None:
            return GpuSupport(False, "pKasso is not installed.")
        return pkasso_gpu_support(status.command)

    def _estimate_scope_count(
        self,
        *,
        role: str,
        source: MoleculeSetRef | MoleculeScope | int | None,
    ) -> int | None:
        try:
            if is_molecule_scope(source):
                if str(role).strip():
                    role_key = "is_ligand" if str(role).strip() == "ligand" else "is_receptor"
                    scope = self.runtime.molecules.filter(source, filters={role_key: True})
                else:
                    scope = source
                return int(self.runtime.molecules.count(scope))
            scope = self.runtime.molecules.select(source=source, role=str(role).strip() or None)
            return int(self.runtime.molecules.count(scope))
        except Exception:
            return None

    def _submit_ligand_operation(
        self,
        operation: str | list[Any],
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        params: dict[str, Any] | None = None,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        self.runtime._require_active_project()
        operation_label = "+".join(name for name, _ in normalize_steps(operation))
        ligand_set_ref = None if ligands is None or is_molecule_scope(ligands) else ensure_molecule_set_ref(self.runtime, ligands, name=f"chemistry_{operation_label}_input")
        ligand_scope = scope_payload(ligands) if is_molecule_scope(ligands) else {}
        ligand_filters = dict(ligand_scope.get("filters") or {})
        if "molecule_type" not in ligand_filters:
            # A scope stated by molecular type has already said what to act on; forcing the
            # role on top of it is what drops molecules whose type carries no role flag.
            ligand_filters["is_ligand"] = True
        if ligand_scope.get("limit") is not None:
            ligand_filters["_limit"] = ligand_scope.get("limit")
        total_items = self._estimate_scope_count(role="ligand", source=ligands)
        batch_size = int(batch_size or auto_chunk_size(total_items))
        total_chunks = None if total_items is None else max(1, math.ceil(total_items / max(1, int(batch_size))))
        operation_params = dict(params or {})
        operation_params["structure_source"] = str(structure_source or "current")
        operation_params["run_id"] = uuid4().hex
        job_id = self.runtime.submit_job(
            ligand_chemistry_job,
            params=LigandChemistryJobParams(
                operation=operation,
                batch_size=batch_size,
                ligand_set_id=None if ligand_set_ref is None else int(ligand_set_ref.id),
                ligand_filters=ligand_filters,
                params=operation_params,
            ).model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
            total_chunks=total_chunks,
        )
        if total_items:
            self.runtime.track_chunk_items(job_id, total_items, max(1, int(batch_size)), unit="ligands")
        if wait:
            return self.runtime.wait_for_job(job_id)
        return job_id

    def _submit_receptor_operation(
        self,
        operation: str,
        *,
        receptors: MoleculeSetRef | MoleculeScope | int | None = None,
        params: dict[str, Any] | None = None,
        structure_source: str = "current",
        batch_size: int = 32,
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        self.runtime._require_active_project()
        receptor_set_ref = None if receptors is None or is_molecule_scope(receptors) else ensure_molecule_set_ref(self.runtime, receptors, name=f"chemistry_receptor_{operation}_input")
        receptor_scope = scope_payload(receptors) if is_molecule_scope(receptors) else {}
        receptor_filters = dict(receptor_scope.get("filters") or {})
        if "molecule_type" not in receptor_filters:
            receptor_filters["is_receptor"] = True  # same rule as ligands above
        if receptor_scope.get("limit") is not None:
            receptor_filters["_limit"] = receptor_scope.get("limit")
        total_items = self._estimate_scope_count(role="receptor", source=receptors)
        total_chunks = None if total_items is None else max(1, math.ceil(total_items / max(1, int(batch_size))))
        operation_params = dict(params or {})
        operation_params["structure_source"] = str(structure_source or "current")
        operation_params["run_id"] = uuid4().hex
        job_id = self.runtime.submit_job(
            receptor_chemistry_job,
            params=ReceptorChemistryJobParams(
                operation=operation,
                batch_size=batch_size,
                receptor_set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
                receptor_filters=receptor_filters,
                params=operation_params,
            ).model_dump(mode="python"),
            executor_name=executor_name,
            depends_on=depends_on,
            total_chunks=total_chunks,
        )
        if total_items:
            self.runtime.track_chunk_items(job_id, total_items, max(1, int(batch_size)), unit="receptors")
        if wait:
            return self.runtime.wait_for_job(job_id)
        return job_id

    def run_ligand_pipeline(
        self,
        steps: Sequence[str | tuple[str, dict[str, Any]]],
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        """Run several chemistry steps in one pass over ligands (None = every ligand).

        `run_ligand_pipeline(["standardize", "protonate", "generate_3d"])` reads and writes every
        ligand once; the three single-step jobs read and rewrite the whole library three times.

        Protonate and minimize steps are checked as their single-step methods check them (pH
        range, method and force-field names, tool installs). ponytail: the other steps' params go
        through as given and the worker raises.
        """
        normalized = normalize_steps(steps)
        if not normalized:
            raise ValueError("run_ligand_pipeline needs at least one step.")
        for name, _params in normalized:
            if name not in LIGAND_STEPS:
                raise ValueError(f"Unsupported ligand chemistry operation: {name}")
        normalized = [(name, self._step_params(name, params)) for name, params in normalized]
        return self._submit_ligand_operation(
            [[name, params] for name, params in normalized],
            ligands=ligands,
            params={},
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def standardize_ligands(
        self,
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        fragment_parent: bool = True,
        fragment_mode: str | None = None,
        neutralize: bool = True,
        canonicalize_tautomer: bool = False,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        return self._submit_ligand_operation(
            "standardize",
            ligands=ligands,
            params={
                "fragment_parent": bool(fragment_parent),
                "fragment_mode": None if fragment_mode is None else str(fragment_mode),
                "neutralize": bool(neutralize),
                "canonicalize_tautomer": bool(canonicalize_tautomer),
            },
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def protonate_ligands(
        self,
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        method: str = "dimorphite",
        ph: float = 7.4,
        model: str = "molgpka",
        threads: int = 1,
        gpu: bool = False,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        return self._submit_ligand_operation(
            "protonate",
            ligands=ligands,
            params=self._protonate_params(method=method, ph=ph, model=model, threads=threads, gpu=gpu),
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def _protonate_params(
        self,
        *,
        method: str = "dimorphite",
        ph: float = 7.4,
        model: str = "molgpka",
        threads: int = 1,
        gpu: bool = False,
        **_resolved: Any,
    ) -> dict[str, Any]:
        """Validate protonation settings and resolve the external tool, for any caller.

        Shared by `protonate_ligands` and the pipelines, so a step list gets the same checks
        (and the same `tool_command`) as the single-step call.
        """
        normalized_method = str(method or "dimorphite").strip().lower()
        if normalized_method not in {"dimorphite", "openbabel", "pkasso", "explicit_hs"}:
            raise ValueError(f"Unsupported small-molecule protonation method: {method}")
        if not 0.0 <= float(ph) <= 14.0:
            raise ValueError("pH must be between 0 and 14.")
        normalized_model = str(model or "molgpka").strip().lower()
        if normalized_model not in {"molgpka", "mixed"}:
            raise ValueError("pKasso model must be 'molgpka' or 'mixed'.")
        use_gpu = bool(gpu and normalized_method == "pkasso" and normalized_model == "mixed")
        params: dict[str, Any] = {
            "method": normalized_method,
            "ph": float(ph),
            "model": normalized_model,
            "threads": max(1, int(threads)),
            "gpu": use_gpu,
        }
        if normalized_method in {"openbabel", "pkasso"}:
            status = protonation_tool_status(self.runtime, normalized_method)
            if not status.installed or status.command is None:
                raise RuntimeError(f"{status.message} Install its runtime from Compute first.")
            params["tool_command"] = str(status.command)
            # A GPU pKasso's PyTorch cannot run on would only be held idle: the bridge puts
            # Uni-pKa on the CPU then. So a known "no" frees it. Only a known answer, never the
            # probe itself: it takes seconds and this runs on Run's GUI thread. Unasked -- a
            # script that never opened Build -- the GPU stays requested and the bridge decides.
            known = known_pkasso_gpu_support(status.command) if use_gpu else None
            if known is not None and not known.usable:
                params["gpu"] = False
        return params

    @staticmethod
    def _minimize_params(*, forcefield: str = "mmff", **rest: Any) -> dict[str, Any]:
        """Validate minimization settings for `minimize_ligands` and the pipelines alike."""
        from amdockvs.chemistry.tools.ligands import normalize_ligand_forcefield

        return {**rest, "forcefield": normalize_ligand_forcefield(forcefield)}

    def _step_params(self, name: str, params: dict[str, Any]) -> dict[str, Any]:
        """A pipeline step's params, checked the way its single-step method checks them."""
        if name == "protonate":
            return self._protonate_params(**params)
        if name == "minimize":
            return self._minimize_params(**params)
        if name in {"generate_3d", "conformers"} and "timeout_s" in params:
            return {**params, "timeout_s": normalize_embed_timeout(params["timeout_s"])}
        return params

    def generate_3d_ligands(
        self,
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        random_seed: int = 0xF00D,
        method: str = "etkdgv3",
        attempts: int = 1,
        timeout_s: int = DEFAULT_EMBED_TIMEOUT_S,
        fragment_mode: str = "keep",
        filter_metals: bool = False,
        filter_simple_ions: bool = False,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        """Generate 3D models with a per-ligand embedding limit in seconds (0 disables it)."""
        return self._submit_ligand_operation(
            "generate_3d",
            ligands=ligands,
            params={
                "random_seed": random_seed,
                "method": str(method),
                "attempts": int(attempts),
                "timeout_s": normalize_embed_timeout(timeout_s),
                "fragment_mode": str(fragment_mode or "largest_organic"),
                "filter_metals": filter_metals,
                "filter_simple_ions": filter_simple_ions,
            },
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def minimize_ligands(
        self,
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        forcefield: str = "mmff",
        max_iters: int = 200,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        return self._submit_ligand_operation(
            "minimize",
            ligands=ligands,
            params=self._minimize_params(forcefield=forcefield, max_iters=int(max_iters)),
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def generate_ligand_conformers(
        self,
        *,
        ligands: MoleculeSetRef | MoleculeScope | int | None = None,
        num_conformers: int = 20,
        random_seed: int = 0xF00D,
        prune_rms_thresh: float = 0.5,
        optimize: bool = True,
        timeout_s: int = DEFAULT_EMBED_TIMEOUT_S,
        structure_source: str = "current",
        batch_size: int | None = None,  # None -> automatic from the scope size
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        return self._submit_ligand_operation(
            "conformers",
            ligands=ligands,
            params={
                "num_conformers": int(num_conformers),
                "random_seed": int(random_seed),
                "prune_rms_thresh": float(prune_rms_thresh),
                "optimize": bool(optimize),
                "timeout_s": normalize_embed_timeout(timeout_s),
            },
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def protonate_receptors(
        self,
        *,
        receptors: MoleculeSetRef | MoleculeScope | int | None = None,
        method: str = "reduce",
        ph: float = 7.0,
        forcefield: str = "AMBER",
        structure_source: str = "current",
        batch_size: int = 32,
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        tool_command: str = "",
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        method = str(method).strip().lower()
        if method not in {"reduce", "pdb2pqr"}:
            raise ValueError("Protein protonation uses reduce or pdb2pqr.")
        # Locating a tool runs its version command, which costs ~300ms for pdb2pqr. A caller
        # that already did it off its UI thread passes the result; the worker re-verifies it
        # and falls back to its own installation, so an unusable path costs nothing here.
        command = str(tool_command or "").strip()
        if not command or not Path(command).expanduser().is_file():
            status = self.receptor_protonation_tool_status(method)
            if not status.installed:
                raise RuntimeError(
                    f"{status.message} Install it from Settings → External tools → Protein preparation."
                )
            command = str(status.command)
        return self._submit_receptor_operation(
            "protonate",
            receptors=receptors,
            params={"method": method, "ph": float(ph), "forcefield": str(forcefield),
                    "tool_command": command},
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def minimize_receptors(
        self,
        *,
        receptors: MoleculeSetRef | MoleculeScope | int | None = None,
        forcefields: tuple[str, ...] = ("amber14-all.xml",),
        max_iterations: int = 500,
        tolerance_kj_mol: float = 10.0,
        structure_source: str = "current",
        batch_size: int = 8,
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        return self._submit_receptor_operation(
            "minimize",
            receptors=receptors,
            params={
                "forcefields": tuple(forcefields),
                "max_iterations": int(max_iterations),
                "tolerance_kj_mol": float(tolerance_kj_mol),
            },
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def fix_receptors(
        self,
        *,
        receptors: MoleculeSetRef | MoleculeScope | int | None = None,
        add_missing_residues: bool = True,
        add_missing_atoms: bool = True,
        replace_nonstandard: bool = True,
        remove_heterogens: bool = False,
        keep_water: bool = True,
        structure_source: str = "current",
        batch_size: int = 8,
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        depends_on: list[str] | None = None,
        wait: bool = False,
    ) -> str | JobStatus:
        return self._submit_receptor_operation(
            "fix",
            receptors=receptors,
            params={
                "add_missing_residues": bool(add_missing_residues),
                "add_missing_atoms": bool(add_missing_atoms),
                "replace_nonstandard": bool(replace_nonstandard),
                "remove_heterogens": bool(remove_heterogens),
                "keep_water": bool(keep_water),
            },
            structure_source=structure_source,
            batch_size=batch_size,
            executor_name=executor_name,
            depends_on=depends_on,
            wait=wait,
        )

    def predict_receptors(
            self,
            *,
            receptors: MoleculeSetRef | MoleculeScope | int | None = None,
            model: str = FAST_MODEL,
            force: bool = False,
            depends_on: list[str] | None = None,
            wait: bool = False,
    ) -> str | JobStatus:
        """Predict protein structures from sequence with the ESMFold API (thread executor).

        Only proteins without 3D by default; `force=True` predicts again and points the current structure
        to the new model. The token comes from ESM_API_KEY and is never stored.
        """
        self.runtime._require_active_project()
        if not api_token():
            raise RuntimeError(f"{ESM_TOKEN_ENV} is not set: paste your Biohub API token first.")
        receptor_set_ref = None if receptors is None or is_molecule_scope(receptors) else ensure_molecule_set_ref(self.runtime, receptors, name="chemistry_receptor_predict_input")
        receptor_scope = scope_payload(receptors) if is_molecule_scope(receptors) else {}
        receptor_filters = dict(receptor_scope.get("filters") or {})
        if "molecule_type" not in receptor_filters:
            receptor_filters["is_receptor"] = True
        if receptor_scope.get("limit") is not None:
            receptor_filters["_limit"] = receptor_scope.get("limit")
        params = ReceptorPredictionJobParams(
            model=model,
            force=bool(force),
            receptor_set_id=None if receptor_set_ref is None else int(receptor_set_ref.id),
            receptor_filters=receptor_filters if force else {**receptor_filters, "has_3d": False},
        )
        project_db = self.runtime.workspace.project_db
        total_items = db_count(project_db, prediction_scope_spec(params))
        # An empty scope with proteins in it means they all have 3D already. An empty scope with
        # no proteins at all may be an import still running: submit and let the job wait for it.
        if total_items == 0 and not force and db_count(project_db, prediction_scope_spec(params.model_copy(update={"receptor_filters": receptor_filters}))):
            raise ValueError("Every protein in scope already has a 3D structure; tick Force to predict again.")
        job_id = self.runtime.submit_job(
            receptor_prediction_job,
            params=params.model_dump(mode="python"),
            executor_name="thread",
            depends_on=depends_on,
            total_chunks=total_items or None,
        )
        if total_items:
            self.runtime.track_chunk_items(job_id, total_items, 1, unit="proteins")
        if wait:
            return self.runtime.wait_for_job(job_id)
        return job_id


__all__ = ["ChemistryAPI"]
