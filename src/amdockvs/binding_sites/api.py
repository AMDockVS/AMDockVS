"""Public AMDock backend API for binding sites.

Every source of a `BindingSite` row ends here — manual boxes, reference ligands,
components kept at receptor import, and P2Rank predictions. Docking reads sites
through this API and never writes them.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Iterable, Literal, Mapping
from uuid import uuid4

from ms_flow.selection import Selection

from amdockvs.core.configuration import DEFAULT_P2RANK_BATCH_SIZE, DEFAULT_P2RANK_PROFILE, app_config
from amdockvs.core.constants import DEFAULT_LOCAL_CPU_EXECUTOR, RESOURCE_POCKET_PREDICTIONS
from amdockvs.core.vocab import ComplexPurpose
from amdockvs.models import BindingSite, MoleculeRecord
from amdockvs.models.docking import box_error
from amdockvs.binding_sites.boxes import box_from_coords
from amdockvs.binding_sites.jobs import (
    P2RankPredictionParams, missing_structure_message, normalize_run_id, p2rank_prediction_job,
)
from amdockvs.binding_sites.p2rank import (
    P2RANK_PROFILES,
    P2RANK_VERSION,
    P2RankInstallation,
    ensure_p2rank,
    p2rank_status,
)
from amdockvs.binding_sites.repository import set_active as set_active_site_row
from amdockvs.binding_sites.repository import set_site_active as set_site_active_row
from amdockvs.binding_sites.scopes import BindingSiteScope
from amdockvs.project.strata_store import (
    ROLE_RECEPTOR,
    BindingSiteStore,
    ComplexStore,
    StrataMoleculeStore,
)


def defined_reference_ligands(extra_data: Any) -> list[str]:
    """Return receptor ligands explicitly retained during receptor import."""
    metadata = dict(extra_data or {}) if isinstance(extra_data, dict) else {}
    workflow = metadata.get("workflow")
    workflow = dict(workflow or {}) if isinstance(workflow, dict) else {}
    values = workflow.get("reference_ligands")
    if not isinstance(values, (list, tuple, set)):
        return []
    return [str(value) for value in values if str(value or "").strip()]


def _read_atom_coords(text: str, kind: str) -> list[tuple[float, float, float]]:
    """Atom coordinates from a stored structure. Fixed columns for PDB/PDBQT, RDKit for the rest."""
    from amdockvs.chemistry.structures import mol_from_bytes

    if kind in {"pdb", "pdbqt"}:
        # Columns, not a parser: a box only needs coordinates, and this reads a structure the
        # CCD does not know (UNL/LIG) just as well as one it does.
        coords: list[tuple[float, float, float]] = []
        for line in text.splitlines():
            if not (line.startswith("ATOM") or line.startswith("HETATM")):
                continue
            try:
                coords.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            except (ValueError, IndexError):
                continue
        return coords
    mol = mol_from_bytes(text, kind, sanitize=False, remove_hs=False)
    if mol is None or mol.GetNumConformers() == 0:
        return []
    conf = mol.GetConformer()
    return [
        (float(p.x), float(p.y), float(p.z))
        for p in (conf.GetAtomPosition(i) for i in range(mol.GetNumAtoms()))
    ]


def _profile_matches(extra_data: dict, requested: str) -> bool:
    """Whether a stored site's profile answers a request for ``requested``.

    An "auto" run records why it chose on every site; reading that back is what keeps a reused
    auto run from looking stale, since what is stored ("default"/"alphafold") never equals
    "auto". An explicit profile is answered by any site that ran that model.
    """
    if requested == "auto":
        return bool(extra_data.get("profile_reason"))
    return str(extra_data.get("profile") or "default") == requested


def _latest_run(sites: list[BindingSite]) -> list[BindingSite]:
    """Sites from the receptor's most recent run, or [] if none declares a run."""
    runs: dict[str, list[BindingSite]] = {}
    for site in sites:
        run_id = str(dict(site.extra_data or {}).get("run_id") or "").strip()
        if run_id:
            runs.setdefault(run_id, []).append(site)
    if not runs:
        return []
    return max(runs.values(), key=lambda group: max(int(site.id or 0) for site in group))


@dataclass
class P2RankPredictionPlan:
    receptor_ids: tuple[int, ...]
    recalculate_receptor_ids: tuple[int, ...]
    reused_receptor_ids: tuple[int, ...]
    # Requested, but with nothing P2Rank can read: a sequence-only receptor, say.
    missing_structure_ids: tuple[int, ...] = ()
    missing_structure_names: tuple[str, ...] = ()


@dataclass
class BindingSiteAPI:
    runtime: Any

    def _selection(self, scope: BindingSiteScope) -> Selection[BindingSite]:
        return Selection(
            scope=scope,
            _stream=lambda: self._stream_scope(scope),
            _count=lambda: sum(1 for _ in self._stream_scope(scope)),
        )

    def _stream_scope(self, scope: BindingSiteScope):
        self.runtime._require_active_project()
        if scope.limit is not None and scope.limit <= 0:
            return
        db = self.runtime.workspace.project_db
        rows = BindingSiteStore(db).list_records(
            molecule_id=scope.molecule_id,
            source=scope.source,
        )
        matched = 0
        for row in rows:
            if scope.run_id is not None and str((row.extra_data or {}).get("run_id") or "") != scope.run_id:
                continue
            yield row
            matched += 1
            if scope.limit is not None and matched >= scope.limit:
                return

    def select(
        self,
        *,
        molecule_id: int | None = None,
        source: str | None = None,
        run_id: str | None = None,
        limit: int | None = None,
    ) -> Selection[BindingSite]:
        """Build a lazy binding-site selection."""
        self.runtime._require_active_project()
        return self._selection(BindingSiteScope(
            molecule_id=None if molecule_id is None else int(molecule_id),
            source=str(source) if source is not None else None,
            run_id=str(run_id) if run_id is not None else None,
            limit=None if limit is None else max(0, int(limit)),
        ))

    def tool_status(self) -> P2RankInstallation:
        return p2rank_status()

    def install_p2rank(self, *, archive_path: str | Path | None = None) -> P2RankInstallation:
        return ensure_p2rank(archive_path=archive_path)

    def list_receptors(self) -> list[dict[str, Any]]:
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        prediction_profiles: dict[int, str] = {}
        prediction_rows = BindingSiteStore(db).list_records(source="p2rank")
        for site in sorted(prediction_rows, key=lambda s: (int(s.molecule_id or 0), -int(s.id or 0))):
            receptor_id = int(site.molecule_id or 0)
            if receptor_id not in prediction_profiles:
                prediction_profiles[receptor_id] = str(
                    dict(site.extra_data or {}).get("profile") or "default"
                )
        mol_recs = [
            rec
            for rec in StrataMoleculeStore(db).iter_records(role_mask_any=ROLE_RECEPTOR, include_excluded=False)
            if str(rec.usage_class or "general") == "general"
        ]
        mol_recs.sort(key=lambda r: (str(r.name or ""), int(r.id or 0)))
        result = []
        for rec in mol_recs:
            defined_ligands = defined_reference_ligands(rec.extra_data)
            result.append(
                {
                    "id": int(rec.id or 0),
                    "name": str(rec.name or f"receptor_{int(rec.id or 0)}"),
                    "defined_ligands": defined_ligands,
                    "has_defined_ligands": bool(defined_ligands),
                    "p2rank_profile": prediction_profiles.get(
                        int(rec.id or 0),
                        "default",
                    ),
                }
            )
        return result

    def plan_prediction(
        self,
        *,
        receptor_ids: list[int],
        profile: str = DEFAULT_P2RANK_PROFILE,
        profiles: Mapping[int, str] | None = None,
        force: bool = False,
    ) -> P2RankPredictionPlan:
        self.runtime._require_active_project()
        normalized_ids = sorted({int(value) for value in receptor_ids if int(value) > 0})
        normalized_profile_map = {
            int(raw_id): str(raw_profile)
            for raw_id, raw_profile in dict(profiles or {}).items()
            if int(raw_id) > 0
        }
        requested_profiles = {
            receptor_id: str(
                normalized_profile_map.get(receptor_id, profile) or DEFAULT_P2RANK_PROFILE
            ).strip().lower()
            for receptor_id in normalized_ids
        }
        invalid_profiles = sorted(
            {
                value
                for value in requested_profiles.values()
                if value not in P2RANK_PROFILES
            }
        )
        if invalid_profiles:
            raise ValueError(
                f"P2Rank profiles must be one of {', '.join(P2RANK_PROFILES)}: "
                + ", ".join(invalid_profiles)
            )

        by_receptor: dict[int, list[BindingSite]] = {
            receptor_id: [] for receptor_id in normalized_ids
        }
        missing: dict[int, str] = {}
        if normalized_ids:
            db = self.runtime.workspace.project_db
            # The job's scope only reads receptors with coordinates; name the others here
            # instead of letting them drop out of the run unexplained.
            for mid, molecule in StrataMoleculeStore(db).get_many(normalized_ids).items():
                if not molecule.has_3d:
                    missing[mid] = molecule.name or f"receptor_{mid}"
            for row in BindingSiteStore(db).list_records(source="p2rank", molecule_ids=normalized_ids):
                by_receptor.setdefault(int(row.molecule_id), []).append(row)

        recalculate: list[int] = []
        reused: list[int] = []
        for receptor_id in normalized_ids:
            if receptor_id in missing:
                continue
            # Prediction is additive, so a receptor can accumulate runs. Consistency is judged
            # only on the latest one: the earlier ones are history the user keeps.
            sites = _latest_run(by_receptor.get(receptor_id, []))
            ranks = [str(site.source_ref or "") for site in sites]
            coherent = bool(sites) and len(ranks) == len(set(ranks))
            coherent = coherent and all(
                _profile_matches(dict(site.extra_data or {}), requested_profiles[receptor_id])
                and str(dict(site.extra_data or {}).get("version") or "")
                == P2RANK_VERSION
                and Path(
                    str(dict(site.extra_data or {}).get("predictions_path") or "")
                ).is_file()
                and Path(
                    str(dict(site.extra_data or {}).get("points_path") or "")
                ).is_file()
                for site in sites
            )
            if force or not coherent:
                recalculate.append(receptor_id)
            else:
                reused.append(receptor_id)
        return P2RankPredictionPlan(
            receptor_ids=tuple(normalized_ids),
            recalculate_receptor_ids=tuple(recalculate),
            reused_receptor_ids=tuple(reused),
            missing_structure_ids=tuple(missing),
            missing_structure_names=tuple(missing.values()),
        )

    def list_predictions(
        self,
        *,
        receptor_id: int | None = None,
        run_id: str | None = None,
    ) -> list[BindingSite]:
        return list(self.select(molecule_id=receptor_id, source="p2rank", run_id=run_id))

    def _reject_overwriting_run_id(self, run_id: str, receptor_ids: Iterable[int]) -> None:
        """Refuse a named run that would predict a receptor it has already predicted.

        A run's P2Rank outputs live in one directory per receptor named after the run
        (``pockets/<run_id>/receptor_<id>``), while sites are only ever appended. Predicting
        the same receptor under the same run id therefore wrote the new CSV and points over
        the files the first batch of sites was parsed from, leaving two batches claiming the
        same run and rank with different scores, all pointing at whichever ran last.

        Only the receptors being recalculated are checked: adding further receptors to a named
        run writes its own directory and collides with nothing. Leaving ``run_id`` unset keeps
        its own fresh run, so this never stands in the way of a plain re-prediction.
        """
        pending = {int(value) for value in receptor_ids}
        clashing = sorted({
            int(site.molecule_id)
            for site in self.select(source="p2rank", run_id=str(run_id))
            if int(site.molecule_id) in pending
        })
        if not clashing:
            return
        names = ", ".join(str(self.get_receptor(receptor_id).name or receptor_id)
                          for receptor_id in clashing)
        raise ValueError(
            f"P2Rank run '{run_id}' already has predictions for {names}; its outputs would be "
            "overwritten while the existing sites stayed. Choose another run id (or leave it "
            "unset), or delete those sites first."
        )

    def delete_sites(self, binding_site_ids: Iterable[int]) -> int:
        """Deletes sites by id. The counterpart of prediction being additive."""
        self.runtime._require_active_project()
        from amdockvs.project.deletion import delete_binding_sites

        return delete_binding_sites(self.runtime.workspace.project_db, binding_site_ids)

    def get_receptor(self, receptor_id: int) -> MoleculeRecord:
        self.runtime._require_active_project()
        row = StrataMoleculeStore(self.runtime.workspace.project_db).get_record(int(receptor_id))
        if row is None or not bool(row.is_receptor):
            raise ValueError(f"Receptor {receptor_id} does not exist.")
        return row

    def predict(
        self,
        *,
        receptor_ids: list[int],
        profile: str = DEFAULT_P2RANK_PROFILE,
        profiles: Mapping[int, str] | None = None,
        threads: int | Literal["auto"] = "auto",
        batch_size: int = DEFAULT_P2RANK_BATCH_SIZE,
        executor_name: str = DEFAULT_LOCAL_CPU_EXECUTOR,
        run_id: str | None = None,
        depends_on: list[str] | None = None,
        force: bool = False,
    ) -> str:
        self.runtime._require_active_project()
        normalized_receptor_ids = sorted(
            {int(value) for value in receptor_ids if int(value) > 0}
        )
        if not normalized_receptor_ids:
            raise ValueError("P2Rank prediction requires at least one receptor id.")
        receptor_id_set = set(normalized_receptor_ids)
        normalized_profiles = {
            int(receptor_id): str(receptor_profile)
            for receptor_id, receptor_profile in dict(profiles or {}).items()
            if int(receptor_id) in receptor_id_set
        }
        plan = self.plan_prediction(
            receptor_ids=normalized_receptor_ids,
            profile=profile,
            profiles=normalized_profiles,
            force=force,
        )
        if plan.missing_structure_ids:
            # A run over part of the scope would report "completed" for receptors it never saw.
            raise ValueError(missing_structure_message(plan.missing_structure_names))
        named = run_id is not None and str(run_id) != ""
        # Normalized here, once, and submitted as it was checked: the params normalize the run
        # id too, so checking the raw text would let ` baseline ` past a guard that `baseline`
        # fails and then write over that run's outputs.
        resolved_run_id = normalize_run_id(run_id) if named else uuid4().hex
        if named:  # a named run, so it may already hold these receptors
            self._reject_overwriting_run_id(resolved_run_id, plan.recalculate_receptor_ids)
        executor = self.runtime._run_on(p2rank_prediction_job, executor_name)
        settings = self.runtime.workspace.settings_manager.settings
        target = settings.executors.get(executor)
        local = target is None or (target.kind != "queue" and target.hosts == ["local"])
        installation = p2rank_status() if local else None
        if installation is not None and (not installation.installed or (installation.java_version or 0) < 17):
            raise RuntimeError(
                f"{installation.message} Install P2Rank from Molecule Tools before running."
            )
        count = len(plan.recalculate_receptor_ids)
        if batch_size < 1:
            raise ValueError("P2Rank batch size must be at least 1.")
        threads_auto = threads == "auto"
        if threads_auto:
            threads = 1
            if count > 1 and batch_size > 1 and executor != "thread":
                budget = self._prediction_cpu_budget(executor, target, settings)
                threads = min(128, count, batch_size, max(1, budget // 2))
        output_dir = self.runtime.get_project_resource_path(RESOURCE_POCKET_PREDICTIONS)
        params = P2RankPredictionParams(
            receptor_ids=normalized_receptor_ids,
            profile=profile,
            profiles=normalized_profiles,
            recalculate_receptor_ids=list(plan.recalculate_receptor_ids),
            threads=max(1, int(threads)),
            threads_auto=threads_auto,
            batch_size=batch_size,
            run_id=resolved_run_id,
            output_dir=str(output_dir),
            p2rank_command=str(installation.command) if installation else "",
            java_command=str(installation.java_command or "") if installation else "",
            version=P2RANK_VERSION,
        )
        return self.runtime.submit_job(
            p2rank_prediction_job,
            params=params.model_dump(mode="python"),
            executor_name=executor,
            depends_on=depends_on,
            cpu_required=params.threads,
            total_chunks=max(1, (count + batch_size - 1) // batch_size),
        )

    def _prediction_cpu_budget(self, executor, target, settings) -> int:
        asks = self.runtime._asks(executor)
        try:
            nodes = self.runtime.workspace.engine.executor_node_resources(executor, **asks)
        except AttributeError:  # installed ms_flow predates executor_node_resources
            nodes = None
        if nodes:
            cpus = [int(cpu) for cpu, _, _ in nodes if cpu is not None and cpu >= 1]
            return min(cpus, default=1)
        if target is not None and target.kind == "queue":
            return int(asks.get("resources", {}).get("cpus", target.cpus) or 1)
        if target is not None and target.hosts == ["local"]:
            from ms_flow.core.settings.models import share
            from ms_flow.engine.tokens import usable_cpus

            return share(settings.hosts["local"].cpus, usable_cpus(), 1)
        return 1

    def list_sites(self, *, molecule_id: int) -> list[BindingSite]:
        return list(self.select(molecule_id=molecule_id))

    def save_site(
            self,
            *,
            molecule_id: int,
            name: str = "",
            source: str = "manual",
            source_ref: str = "",
            center: tuple[float, float, float],
            size: tuple[float, float, float],
            binding_site_id: int | None = None,
            set_active: bool = False,
            extra_data: dict[str, Any] | None = None,
    ) -> BindingSite:
        """Saves a site. Without `binding_site_id` it creates a new one; with it, rewrites that one."""
        self.runtime._require_active_project()
        if (problem := box_error(center, size)) is not None:
            raise ValueError(problem)
        db = self.runtime.workspace.project_db
        molecule = StrataMoleculeStore(db).get_record(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        store = BindingSiteStore(db)
        existing = None if binding_site_id is None else store.get(int(binding_site_id))
        if existing is not None and int(existing.molecule_id) != int(molecule_id):
            raise ValueError(
                f"Binding site {binding_site_id} belongs to molecule {existing.molecule_id}."
            )
        row: dict[str, Any] = {
            "molecule_id": int(molecule_id),
            "is_active": bool(existing.is_active) if existing is not None else False,
            "name": str(name or ""),
            "source": str(source or "manual"),
            "source_ref": str(source_ref or ""),
            "center_x": float(center[0]),
            "center_y": float(center[1]),
            "center_z": float(center[2]),
            "size_x": float(size[0]),
            "size_y": float(size[1]),
            "size_z": float(size[2]),
            "flex_residues": list(existing.flex_residues or []) if existing is not None else [],
            "extra_data": dict(extra_data or {}),
        }
        if existing is not None and existing.id is not None:
            row["id"] = int(existing.id)
        site_id = store.upsert([row])[0]
        if set_active:
            set_active_site_row(db, int(molecule_id), int(site_id))
        saved = store.get(int(site_id))
        assert saved is not None
        return saved

    def reference_ligands(self, receptor_id: int) -> list[tuple[int, str]]:
        """(id, name) of the reference ligands that came with this receptor's structure: the
        co-crystal ligands its import paired with it. Library (screening) ligands never are,
        so this is the short, meaningful list to build a box from."""
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        complexes = ComplexStore(db).list_records(
            receptor_molecule_id=int(receptor_id),
            purposes=[ComplexPurpose.REFERENCE],
        )
        lig_ids = sorted({int(c.ligand_molecule_id) for c in complexes if int(c.ligand_molecule_id or 0) > 0})
        if not lig_ids:
            return []
        mols = StrataMoleculeStore(db).get_many(lig_ids)
        return [(mid, str(mols[mid].name or "")) for mid in lig_ids if mid in mols]

    def suggest_box_from_ligand(
            self,
            *,
            ligand_id: int,
            scale: float | None = None,
            padding: float | None = None,
    ) -> dict[str, Any]:
        """Auto box from a reference ligand: center = its centroid, size = cubic box
        derived from the ligand's radius of gyration. Returns {center, size, rg}.

        `scale`/`padding` default to the configured geometry (settings > binding_sites)."""
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        ligand = StrataMoleculeStore(db).get_record(int(ligand_id))
        if ligand is None:
            raise ValueError(f"Molecule {ligand_id} does not exist.")
        from amdockvs.chemistry.structures import molecule_structure

        structure = molecule_structure(db, ligand)
        if not structure[0]:
            raise ValueError(f"Ligand {ligand_id} has no stored structure.")
        coords = _read_atom_coords(bytes(structure[0]).decode(errors="replace"), structure[1])
        if not coords:
            raise ValueError(f"No atom coordinates found in ligand {ligand_id}.")
        geometry = app_config(self.runtime).binding_sites
        return box_from_coords(
            coords,
            scale=geometry.box_scale if scale is None else float(scale),
            padding=geometry.box_padding if padding is None else float(padding),
            minimum=geometry.box_min_edge,
            maximum=geometry.box_max_edge,
        )

    def set_active_site(self, *, molecule_id: int, binding_site_id: int | None) -> None:
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        molecule = StrataMoleculeStore(db).get_record(int(molecule_id))
        if molecule is None:
            raise ValueError(f"Molecule {molecule_id} does not exist.")
        if binding_site_id is not None:
            site = BindingSiteStore(db).get(int(binding_site_id))
            if site is None or int(site.molecule_id) != int(molecule_id):
                raise ValueError(
                    f"Binding site {binding_site_id} does not belong to molecule {molecule_id}."
                )
        set_active_site_row(db, int(molecule_id), binding_site_id)

    def set_site_active(self, *, binding_site_id: int, active: bool) -> None:
        """Turn one site on or off on its own: several sites of a receptor may be active, and
        each of them is a docking target."""
        self.runtime._require_active_project()
        db = self.runtime.workspace.project_db
        if BindingSiteStore(db).get(int(binding_site_id)) is None:
            raise ValueError(f"Binding site {binding_site_id} does not exist.")
        set_site_active_row(db, int(binding_site_id), bool(active))

    def active_site_id(self, molecule_id: int) -> int | None:
        """The id of the molecule's active site, None without one."""
        self.runtime._require_active_project()
        sites = BindingSiteStore(self.runtime.workspace.project_db).list_records(
            molecule_id=int(molecule_id),
            is_active=True,
        )
        return int(sites[0].id) if sites and sites[0].id is not None else None


__all__ = [
    "P2RankPredictionPlan",
    "BindingSiteAPI",
    "defined_reference_ligands",
]
