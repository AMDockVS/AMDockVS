"""Reading a model's predictions and using them as a filter: list, join with names, and cut."""
from __future__ import annotations

from typing import Any, Sequence

from amdockvs.models import QSARModelRecord, QSARPredictionRecord
from amdockvs.project.sets import QSARModelRef
from amdockvs.project.strata_query import strata_query_rows, strata_query_scalar
from amdockvs.project.strata_store import QSARPredictionStore, StrataMoleculeStore
from amdockvs.qsar.tasks import PREDICTION_COLUMNS


class ResultsMixin:
    def _is_classifier(self, model_id: int) -> bool:
        with self.runtime.workspace.project_db.get_session() as session:
            record = session.get(QSARModelRecord, model_id)
        if record is None:
            raise ValueError(f"Unknown QSAR model id: {model_id}")
        return record.task == "classification"

    def list_predictions(
        self,
        *,
        model: QSARModelRef | int | None = None,
        ligand_ids: Sequence[int] | None = None,
    ) -> list[QSARPredictionRecord]:
        self.runtime._require_active_project()
        records = QSARPredictionStore(self.runtime.workspace.project_db).list_records(
            model_id=None if model is None else self._model_id(model),
            molecule_ids=None if ligand_ids is None else [int(i) for i in ligand_ids],
        )
        records.sort(key=lambda r: int(r.id or 0))
        return records

    def prediction_rows(self, *, model: QSARModelRef | int) -> list[dict[str, Any]]:
        """Predictions joined with the ligand name, for the Predictions table:
        [{molecule_id, name, value, confidence, positive_probability, ad_similarity}] ordered by
        ligand id. Excluded ligands are left
        out, as in every other ligand listing."""
        self.runtime._require_active_project()
        model_id = self._model_id(model)
        rows = strata_query_rows(
            self.runtime.workspace.project_db,
            "SELECT p.molecule_id, m.name, p.value, p.confidence, "
            "       p.positive_probability, p.ad_similarity "
            "FROM amd_qsar_predictions p "
            "JOIN amd_molecules m ON m.id = p.molecule_id "
            "WHERE p.model_id = ? AND m.excluded = FALSE "
            "ORDER BY p.molecule_id",
            [model_id],
        )
        return [
            {
                "molecule_id": int(r["molecule_id"]),
                "name": str(r["name"] or ""),
                **{key: r.get(key) for key in PREDICTION_COLUMNS},
            }
            for r in rows
        ]

    def cut_predictions(
        self,
        *,
        model: QSARModelRef | int,
        top_n: int | None = None,
        cutoff: float | None = None,
        higher_is_better: bool = True,
        exclude_rest: bool = False,
        ids_limit: int = 0,
    ) -> dict[str, Any]:
        """Use a model's predictions as a filter: keep the ligands at or beyond ``cutoff`` (>= when
        higher is better, <= otherwise) and, of those, at most the ``top_n`` best (ties break by
        id). With ``exclude_rest`` every other ligand the model scored is marked excluded
        (reversible); ligands it could not score, and ligands already excluded, are left alone.

        Binary classifiers rank/filter by P(the higher-valued class), not the predicted class
        label or max-class confidence.

        Returns {"kept": n, "rest": n, "excluded": how many were marked,
        "ids": the first ``ids_limit`` kept, best first}."""
        if top_n is None and cutoff is None:
            raise ValueError("cut_predictions needs top_n and/or cutoff.")
        self.runtime._require_active_project()
        model_id = self._model_id(model)
        classification = self._is_classifier(model_id)
        db = self.runtime.workspace.project_db
        val_col = "p.positive_probability" if classification else "p.value"
        if classification:
            missing_prob = strata_query_scalar(
                db,
                "SELECT 1 FROM amd_qsar_predictions p "
                "JOIN amd_molecules m ON m.id = p.molecule_id "
                "WHERE p.model_id = ? AND m.excluded = FALSE AND p.positive_probability IS NULL "
                "LIMIT 1",
                [model_id],
            )
            if missing_prob is not None:
                raise ValueError(
                    "Classifier ranking requires positive-class probabilities: multiclass or "
                    "non-probabilistic classifiers cannot use this ranking."
                )

        scored_rows = strata_query_rows(
            db,
            "SELECT p.molecule_id FROM amd_qsar_predictions p "
            "JOIN amd_molecules m ON m.id = p.molecule_id "
            "WHERE p.model_id = ? AND m.excluded = FALSE",
            [model_id],
        )
        scored_ids = [int(r["molecule_id"]) for r in scored_rows]
        n_scored = len(scored_ids)

        order_dir = "DESC" if higher_is_better else "ASC"
        kept_sql = (
            "SELECT p.molecule_id FROM amd_qsar_predictions p "
            "JOIN amd_molecules m ON m.id = p.molecule_id "
            "WHERE p.model_id = ? AND m.excluded = FALSE"
        )
        kept_params: list[Any] = [model_id]
        if cutoff is not None:
            cmp_op = ">=" if higher_is_better else "<="
            kept_sql += f" AND {val_col} {cmp_op} ?"
            kept_params.append(float(cutoff))
        kept_sql += f" ORDER BY {val_col} {order_dir}, p.molecule_id ASC"
        if top_n is not None:
            kept_sql += " LIMIT ?"
            kept_params.append(max(0, int(top_n)))

        kept_ids = [int(r["molecule_id"]) for r in strata_query_rows(db, kept_sql, kept_params)]
        n_kept = len(kept_ids)
        ids = kept_ids[: min(int(ids_limit), n_kept)] if ids_limit else []

        how = (f"top {int(top_n)}" if top_n is not None else "") + (
            f"{' ' if top_n is not None else ''}{'>=' if higher_is_better else '<='} {float(cutoff):g}"
            if cutoff is not None else "")
        excluded = 0
        if exclude_rest and n_kept < n_scored:
            kept_set = set(kept_ids)
            to_exclude = [mid for mid in scored_ids if mid not in kept_set]
            if to_exclude:
                reason = f"qsar: outside the cut of model #{model_id} ({how})"
                StrataMoleculeStore(db).update([
                    {"id": mid, "excluded": True, "exclusion_reason": reason}
                    for mid in to_exclude
                ])
                excluded = len(to_exclude)
        return {"kept": n_kept, "rest": n_scored - n_kept, "excluded": excluded, "ids": ids}
