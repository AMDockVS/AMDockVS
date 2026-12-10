"""Simple QSAR model templates over scikit-learn.

Deliberately a thin catalogue of ready-to-use estimators — not a pycaret/chemprop.
Each algorithm is a one-line builder; scale-sensitive ones get a StandardScaler in a
Pipeline, tree ensembles don't. Models are pickled whole (estimator + metadata) with
joblib so predict() needs no schema re-derivation.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import numpy as np

SKLEARN_MISSING = (
    "QSAR models need scikit-learn, which is not installed. Install it from Settings > External "
    "tools (scikit-learn), or run: pip install 'amdockvs[qsar]'."
)


def require_sklearn() -> None:
    """Raise the install hint when scikit-learn is missing. It is an optional dependency, installed
    on demand into this environment: no restart, every sklearn import here is lazy."""
    try:
        import sklearn  # noqa: F401
    except ImportError:
        raise RuntimeError(SKLEARN_MISSING) from None


# Algorithms that benefit from feature scaling -> get a StandardScaler in the pipeline.
_SCALE_SENSITIVE = frozenset(
    {"linear_regression", "ridge", "lasso", "svr", "knn", "logistic_regression", "svc"}
)
# Classifiers that accept class_weight='balanced' — the honest default for imbalanced endpoints
# (e.g. Tox21: 96% inactive). kNN/baseline don't take it, so they're excluded.
_BALANCEABLE = frozenset({"logistic_regression", "random_forest", "svc", "gradient_boosting"})

# 'gradient_boosting' now trains a histogram-based model, whose parameters are named differently
# from the exact GradientBoosting it replaced. A model trained before the swap has the old names
# stored in its settings (build.py keeps hyperparams, and they are part of the model's identity),
# so re-training, cross-validating or y-scrambling it would die on a bare TypeError from sklearn.
# Translate what maps, and name the replacement for what does not.
_HISTGB_RENAMED = {"n_estimators": "max_iter"}
_HISTGB_UNSUPPORTED = {
    "subsample": "it bins the data instead of subsampling rows",
    "min_samples_split": "set min_samples_leaf",
    "criterion": "splits are scored by binned gain, with no choice of criterion",
    "init": "it has no initial estimator",
    "ccp_alpha": "limit tree size with max_leaf_nodes or min_samples_leaf",
    "min_impurity_decrease": "set min_samples_leaf or max_leaf_nodes",
    "min_weight_fraction_leaf": "set min_samples_leaf",
    "alpha": "only the quantile loss takes a quantile, set as quantile=",
}
# The losses were renamed with the implementation. Whatever is left unmapped sklearn itself
# rejects by name, listing what it does take, which is help enough.
_HISTGB_LOSSES = {"ls": "squared_error", "lad": "absolute_error", "deviance": "log_loss"}
_HISTGB_LOSSES_GONE = {
    "huber": "it has no huber loss; absolute_error is the robust one it does take",
    "exponential": "it has no exponential loss; log_loss is the only classification loss",
}


def _histgb_hyperparams(hyperparams: dict[str, Any]) -> dict[str, Any]:
    """``hyperparams`` in the histogram-based model's vocabulary, or a readable error."""
    out = dict(hyperparams)
    for old, new in _HISTGB_RENAMED.items():
        if old in out:
            out.setdefault(new, out.pop(old))  # an explicit new name wins, the old one still goes
    refused = {name: _HISTGB_UNSUPPORTED[name] for name in out if name in _HISTGB_UNSUPPORTED}
    loss = out.get("loss")
    if loss in _HISTGB_LOSSES_GONE:
        refused["loss"] = _HISTGB_LOSSES_GONE[loss]
    elif loss in _HISTGB_LOSSES:
        out["loss"] = _HISTGB_LOSSES[loss]
    if refused:
        raise ValueError(
            "gradient_boosting trains a histogram-based model, which does not take "
            + "; ".join(f"'{name}' ({why})" for name, why in sorted(refused.items()))
            + "."
        )
    return out


def _build_estimator(
    algorithm: str,
    task: str,
    hyperparams: dict[str, Any],
    *,
    feature_kind: str = "rdkit2d",
    corr_threshold: float = 0.95,
):
    """The estimator as a leakage-safe Pipeline. For descriptor features the preprocessing
    (impute → drop zero-variance → drop correlated → scale) is *inside* the pipeline, so it
    refits per CV fold and is serialized whole with the model. Fingerprint (ecfp4) features skip
    preprocessing — binary bits don't scale and an O(n²) correlation filter over 2048 bits is silly."""
    require_sklearn()
    from sklearn.dummy import DummyClassifier, DummyRegressor
    from sklearn.ensemble import (
        HistGradientBoostingClassifier,
        HistGradientBoostingRegressor,
        RandomForestClassifier,
        RandomForestRegressor,
    )
    from sklearn.feature_selection import VarianceThreshold
    from sklearn.impute import SimpleImputer
    from sklearn.linear_model import Lasso, LinearRegression, LogisticRegression, Ridge
    from sklearn.neighbors import KNeighborsClassifier, KNeighborsRegressor
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC, SVR

    from amdockvs.qsar.correlation import CorrelationFilter

    hp = dict(hyperparams or {})
    balance = {"class_weight": "balanced"} if algorithm in _BALANCEABLE else {}
    regressors = {
        "baseline": lambda: DummyRegressor(strategy="mean"),
        "linear_regression": lambda: LinearRegression(**hp),
        "ridge": lambda: Ridge(**{"alpha": 1.0, **hp}),
        "lasso": lambda: Lasso(**{"alpha": 0.1, **hp}),
        "random_forest": lambda: RandomForestRegressor(**{"n_estimators": 300, "random_state": 0, "n_jobs": -1, **hp}),
        # Histogram-based (LightGBM-style): binned splits on all cores, ~40x faster than the exact
        # GradientBoosting on 2048-bit fingerprints, which lose nothing to binning (two values).
        "gradient_boosting": lambda: HistGradientBoostingRegressor(
            **{"random_state": 0, **_histgb_hyperparams(hp)}),
        "svr": lambda: SVR(**hp),
        "knn": lambda: KNeighborsRegressor(**hp),
    }
    classifiers = {
        "baseline": lambda: DummyClassifier(strategy="prior"),
        "logistic_regression": lambda: LogisticRegression(**{"max_iter": 1000, **balance, **hp}),
        "random_forest": lambda: RandomForestClassifier(**{"n_estimators": 300, "random_state": 0, "n_jobs": -1, **balance, **hp}),
        "gradient_boosting": lambda: HistGradientBoostingClassifier(
            **{"random_state": 0, **balance, **_histgb_hyperparams(hp)}),
        "svc": lambda: SVC(**{"probability": True, **balance, **hp}),
        "knn": lambda: KNeighborsClassifier(**hp),
    }
    table = regressors if task == "regression" else classifiers
    if algorithm not in table:
        raise ValueError(
            f"Unsupported {task} algorithm '{algorithm}'. Supported: {sorted(table)}"
        )
    model = table[algorithm]()
    if feature_kind == "ecfp4":
        return model
    steps: list[tuple[str, Any]] = [
        ("impute", SimpleImputer(strategy="median")),
        ("variance", VarianceThreshold(0.0)),
        ("correlation", CorrelationFilter(threshold=float(corr_threshold))),
    ]
    if algorithm in _SCALE_SENSITIVE:
        steps.append(("scaler", StandardScaler()))
    steps.append(("model", model))
    return Pipeline(steps)


def supported_algorithms(task: str = "regression") -> tuple[str, ...]:
    if task == "classification":
        return ("baseline", "logistic_regression", "random_forest", "gradient_boosting", "svc", "knn")
    return ("baseline", "linear_regression", "ridge", "lasso", "random_forest", "gradient_boosting", "svr", "knn")


# (what it is, when to use it, cost) per algorithm, written against the settings _build_estimator
# uses; a (regression, classification) pair where the two differ. Shown as the Build tab's help.
_ALGORITHM_HELP: dict[str, tuple[str, ...]] = {
    "baseline": (
        "Ignores the molecules and always predicts the training mean.",
        "Ignores the molecules and predicts the training class frequencies.",
        "Not a real model: it is the score any useful model must clearly beat. Train it alongside "
        "the others as a reference.",
        "Instant.",
    ),
    "linear_regression": (
        "Ordinary least squares on scaled features: one signed weight per feature.",
        "Easy to read, but with many correlated descriptors or fingerprint bits the weights become "
        "unstable and it overfits. Ridge is usually the better linear choice.",
        "Fast.",
    ),
    "ridge": (
        "Linear regression with an L2 penalty (alpha = 1) that shrinks the weights.",
        "Stable with correlated descriptors; a strong, quick linear reference model.",
        "Fast.",
    ),
    "lasso": (
        "Linear regression with an L1 penalty (alpha = 0.1) that sets many weights to exactly zero.",
        "A sparse model that also picks the descriptors that matter. On fingerprints it can drop "
        "too much and underfit.",
        "Fast.",
    ),
    "logistic_regression": (
        "Linear classifier that outputs class probabilities, with classes weighted to balance "
        "actives and inactives.",
        "A good first model, especially on fingerprints; its weights show which features push "
        "towards active.",
        "Fast.",
    ),
    "random_forest": (
        "300 decision trees, each on a bootstrap sample of the molecules, averaged together.",
        "300 decision trees, each on a bootstrap sample of the molecules, voting together; classes "
        "are weighted to balance actives and inactives.",
        "Robust, non-linear, little tuning needed, and copes with irrelevant features. Like all "
        "tree models it cannot predict values outside the training range.",
        "Moderate; uses all CPU cores.",
    ),
    "gradient_boosting": (
        "Histogram gradient boosting: small trees added one at a time, each correcting the errors "
        "of the previous ones.",
        "Histogram gradient boosting: small trees added one at a time, each correcting the errors "
        "of the previous ones; classes are weighted to balance actives and inactives.",
        "Often the most accurate on tabular data. Above 10,000 molecules it holds out 10% of the "
        "training set to stop adding trees once they no longer help. Cannot predict values "
        "outside the training range.",
        "Fast; uses all CPU cores.",
    ),
    "svr": (
        "Support vector regression with an RBF kernel on scaled features.",
        "Strong on small and medium sets with smooth structure-activity trends.",
        "Training time grows roughly with the square of the molecule count: slow above ~10,000.",
    ),
    "svc": (
        "Support vector classifier with an RBF kernel on scaled features; classes are weighted to "
        "balance actives and inactives.",
        "Strong on small and medium sets. Its probabilities come from an extra internal 5-fold "
        "calibration.",
        "Training time grows roughly with the square of the molecule count, and calibration "
        "repeats it 5 times: very slow above ~10,000.",
    ),
    "knn": (
        "Predicts from the 5 most similar training molecules (Euclidean distance; descriptors "
        "are scaled first).",
        "The similarity principle as a model: simple and transparent, but sensitive to irrelevant "
        "features and weaker on diverse sets.",
        "No training cost; prediction slows on large training sets.",
    ),
}


def algorithm_help(algorithm: str, task: str = "regression") -> str:
    """Plain-text description of ``algorithm`` for ``task``: what it does, when to use it, cost."""
    parts = _ALGORITHM_HELP.get(algorithm)
    if not parts:
        return ""
    what, *rest = parts
    if len(rest) == 3:  # a (regression, classification) pair leads
        classification_what = rest.pop(0)
        what = classification_what if task == "classification" else what
    use, cost = rest
    return f"{what}\n\nWhen to use: {use}\n\nSpeed: {cost}"


SUPPORTED_QSAR_ALGORITHMS = frozenset(supported_algorithms("regression") + supported_algorithms("classification"))


@dataclass
class FittedModel:
    estimator: Any
    task: str
    algorithm: str
    feature_names: tuple[str, ...]
    classes: tuple[Any, ...] = field(default_factory=tuple)
    residual_std: float | None = None
    # "rdkit2d" (the RDKit 2D block, by feature_names) or "ecfp4" (Morgan bit vector, rebuilt
    # from FingerprintRecord at predict time with fp_radius/fp_nbits).
    feature_kind: str = "rdkit2d"
    fp_radius: int | None = None
    fp_nbits: int | None = None
    # Applicability domain: the training molecules' Morgan bits (np.packbits rows) and the
    # radius/size they were made with; None for a model trained without them (or before).
    ad_fingerprints: Any = None
    ad_fp_radius: int | None = None
    ad_fp_nbits: int | None = None

    def training_bits(self) -> np.ndarray | None:
        """The training fingerprints as a 0/1 matrix, or None."""
        if self.ad_fingerprints is None or not len(self.ad_fingerprints):
            return None
        return np.unpackbits(np.asarray(self.ad_fingerprints, dtype=np.uint8), axis=1)[:, : int(self.ad_fp_nbits)]

    def predict(self, x_matrix: np.ndarray) -> np.ndarray:
        return np.asarray(self.estimator.predict(np.asarray(x_matrix, dtype=float)))

    def predict_confidence(self, x_matrix: np.ndarray) -> np.ndarray | None:
        """Per-sample confidence: max class probability (classification) or the model's
        residual std broadcast (regression). None when unavailable."""
        x = np.asarray(x_matrix, dtype=float)
        if self.task == "classification" and hasattr(self.estimator, "predict_proba"):
            return np.max(self.estimator.predict_proba(x), axis=1)
        if self.residual_std is not None:
            return np.full(x.shape[0], float(self.residual_std))
        return None

    def predict_positive_probability(self, x_matrix: np.ndarray) -> np.ndarray | None:
        """P(the higher-valued class) for binary classifiers; None for other models.

        Keep this separate from max-class confidence: a confident negative prediction has a
        low positive probability. Read class order from the estimator that produced the columns.
        """
        if self.task != "classification" or not hasattr(self.estimator, "predict_proba"):
            return None
        classes = np.asarray(getattr(self.estimator, "classes_", self.classes))
        if classes.size != 2:
            return None
        probabilities = np.asarray(self.estimator.predict_proba(np.asarray(x_matrix, dtype=float)))
        return probabilities[:, int(np.argmax(classes))]


def fit_model(
    x_matrix: np.ndarray,
    y_vector: np.ndarray,
    *,
    feature_names: Sequence[str],
    algorithm: str,
    task: str = "regression",
    hyperparams: dict[str, Any] | None = None,
    feature_kind: str = "rdkit2d",
    corr_threshold: float = 0.95,
    fp_radius: int | None = None,
    fp_nbits: int | None = None,
) -> FittedModel:
    if task not in {"regression", "classification"}:
        raise ValueError(f"task must be 'regression' or 'classification', got {task!r}.")
    x_matrix = np.asarray(x_matrix, dtype=float)
    if x_matrix.ndim != 2:
        raise ValueError("fit_model requires a 2D feature matrix.")
    if x_matrix.shape[0] < 2:
        raise ValueError("QSAR training requires at least two samples.")
    y_vector = np.asarray(y_vector)
    estimator = _build_estimator(
        algorithm, task, hyperparams or {}, feature_kind=feature_kind, corr_threshold=corr_threshold
    )
    y_fit = y_vector.astype(float) if task == "regression" else y_vector.astype(int)
    estimator.fit(x_matrix, y_fit)
    residual_std = None
    classes: tuple[Any, ...] = ()
    if task == "regression":
        residuals = y_fit - np.asarray(estimator.predict(x_matrix), dtype=float)
        residual_std = float(np.std(residuals, ddof=1)) if y_fit.shape[0] > 1 else None
    else:
        classes = tuple(getattr(estimator, "classes_", ()))
    return FittedModel(
        estimator=estimator,
        task=task,
        algorithm=algorithm,
        feature_names=tuple(str(n) for n in feature_names),
        classes=classes,
        residual_std=residual_std,
        feature_kind=feature_kind,
        fp_radius=fp_radius,
        fp_nbits=fp_nbits,
    )


def regression_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, Any]:
    y_true = np.asarray(y_true, dtype=float)
    y_pred = np.asarray(y_pred, dtype=float)
    n = int(y_true.shape[0])
    if n == 0:
        raise ValueError("regression_metrics requires at least one sample.")
    error = y_true - y_pred
    ss_res = float(np.sum(error ** 2))
    ss_tot = float(np.sum((y_true - np.mean(y_true)) ** 2))
    return {
        "n_samples": n,
        "mae": float(np.mean(np.abs(error))),
        "rmse": float(np.sqrt(np.mean(error ** 2))),
        "r2": None if n < 2 or ss_tot == 0.0 else float(1.0 - ss_res / ss_tot),
    }


def classification_metrics(
    y_true: np.ndarray, y_pred: np.ndarray, y_score: np.ndarray | None = None
) -> dict[str, Any]:
    from sklearn.metrics import (
        accuracy_score,
        average_precision_score,
        balanced_accuracy_score,
        f1_score,
        matthews_corrcoef,
        roc_auc_score,
    )

    y_true = np.asarray(y_true).astype(int)
    y_pred = np.asarray(y_pred).astype(int)
    n = int(y_true.shape[0])
    if n == 0:
        raise ValueError("classification_metrics requires at least one sample.")
    both_classes = len(set(y_true.tolist())) == 2
    metrics: dict[str, Any] = {
        "n_samples": n,
        "accuracy": float(accuracy_score(y_true, y_pred)),
        # MCC and balanced accuracy are the honest metrics under imbalance — accuracy inflates
        # when one class dominates (predict-all-majority already scores ~majority fraction).
        "balanced_accuracy": float(balanced_accuracy_score(y_true, y_pred)),
        "f1": float(f1_score(y_true, y_pred, average="weighted", zero_division=0)),
        "mcc": float(matthews_corrcoef(y_true, y_pred)) if both_classes else None,
    }
    # Score-based metrics need the positive-class probability and both classes present; binary only.
    if y_score is not None and both_classes:
        score = np.asarray(y_score, dtype=float)
        try:
            metrics["roc_auc"] = float(roc_auc_score(y_true, score))
        except ValueError:
            metrics["roc_auc"] = None
        try:
            metrics["pr_auc"] = float(average_precision_score(y_true, score))  # better than ROC under imbalance
        except ValueError:
            metrics["pr_auc"] = None
        metrics["enrichment_1pct"] = _enrichment_factor(y_true, score, fraction=0.01)  # virtual-screening yield
    return metrics


def _enrichment_factor(y_true: np.ndarray, y_score: np.ndarray, *, fraction: float = 0.01) -> float | None:
    """Enrichment at the top `fraction` of scores: (actives found in top-k / k) / (overall active rate).
    EF=1 is random, higher is better — the number a virtual-screening chemist actually cares about."""
    n = int(y_true.shape[0])
    k = max(1, int(round(float(fraction) * n)))
    active_rate = float(np.mean(y_true))
    if n == 0 or active_rate == 0.0:
        return None
    top = np.argsort(-np.asarray(y_score, dtype=float))[:k]
    return float(np.mean(np.asarray(y_true)[top]) / active_rate)


def cross_validation_metrics(
    x_matrix: np.ndarray,
    y_vector: np.ndarray,
    *,
    folds: np.ndarray,
    algorithm: str,
    task: str,
    hyperparams: dict[str, Any] | None = None,
    feature_kind: str = "rdkit2d",
    corr_threshold: float = 0.95,
) -> dict[str, Any]:
    """Refit the full pipeline once per fold (``folds[i]`` = the fold of row i, from
    ``splitters.assign_split``) and predict each molecule with the model that did not see it.

    Regression Q² = 1 - PRESS / sum((y - mean(y))²) over the pooled out-of-fold predictions. Mean
    fold R² is a separate, unweighted diagnostic; undefined if any fold has fewer than two or
    constant responses. Q² is undefined for a constant response. Negative scores are kept.
    Classification reports mean fold MCC.

    Also returns ``oof_predicted`` and, for binary classifiers, ``oof_probability`` (P of the
    higher-valued class): one value per row, or None when CV could not run (fewer than two folds,
    a fold whose training part holds a single class).
    """
    require_sklearn()
    from sklearn.base import clone
    from sklearn.metrics import matthews_corrcoef

    x_matrix = np.asarray(x_matrix, dtype=float)
    y_fit = np.asarray(y_vector, dtype=float if task == "regression" else int)
    folds = np.asarray(folds, dtype=int)
    if task not in {"regression", "classification"}:
        raise ValueError("CV task must be 'regression' or 'classification'.")
    if x_matrix.ndim != 2 or y_fit.ndim != 1 or not len(y_fit) == len(x_matrix) == len(folds):
        raise ValueError("CV requires a 2D feature matrix, one response and one fold per molecule.")
    result: dict[str, Any] = ({"q2": None, "cv_r2_mean": None, "cv_rmse": None, "cv_press": None}
                              if task == "regression" else {"cv_mcc": None})
    result.update(oof_predicted=None, oof_probability=None)
    fold_ids = np.unique(folds[folds >= 0])
    if len(fold_ids) < 2 or (folds < 0).any():
        return result
    estimator = _build_estimator(
        algorithm, task, hyperparams or {}, feature_kind=feature_kind, corr_threshold=corr_threshold
    )
    predictions = np.empty(len(y_fit), dtype=float)
    probability = np.full(len(y_fit), np.nan) if task == "classification" else None
    scores = []
    for fold in fold_ids:
        test = folds == fold
        if task == "classification" and np.unique(y_fit[~test]).size < 2:
            return result
        fitted = clone(estimator).fit(x_matrix[~test], y_fit[~test])
        predicted = np.asarray(fitted.predict(x_matrix[test]))
        predictions[test] = predicted
        if probability is not None and hasattr(fitted, "predict_proba") and len(fitted.classes_) == 2:
            probability[test] = np.asarray(fitted.predict_proba(x_matrix[test]))[:, int(np.argmax(fitted.classes_))]
        scores.append(regression_metrics(y_fit[test], predicted)["r2"] if task == "regression"
                      else float(matthews_corrcoef(y_fit[test], predicted)))
    if not np.all(np.isfinite(predictions)):
        return result
    result["oof_predicted"] = predictions
    if probability is not None and np.isfinite(probability).all():
        result["oof_probability"] = probability
    mean_score = (float(np.mean(scores))
                  if all(score is not None and np.isfinite(score) for score in scores) else None)
    if task == "classification":
        result["cv_mcc"] = mean_score
        return result
    press = float(np.sum((y_fit - predictions) ** 2))
    tss = float(np.sum((y_fit - np.mean(y_fit)) ** 2))
    result.update(q2=float(1 - press / tss) if tss > 0 else None, cv_r2_mean=mean_score,
                  cv_rmse=float(np.sqrt(press / len(y_fit))), cv_press=press)
    return result


def y_scramble_score(
    x_matrix: np.ndarray,
    y_vector: np.ndarray,
    *,
    folds: np.ndarray,
    algorithm: str,
    task: str,
    n_permutations: int = 10,
    hyperparams: dict[str, Any] | None = None,
    feature_kind: str = "rdkit2d",
    corr_threshold: float = 0.95,
    seed: int = 0,
) -> float | None:
    """OECD y-randomisation: shuffle labels `n_permutations` times and score each *out of sample*
    over the same ``folds``, returning mean pooled Q² (regression) or mean CV MCC (classification).
    Must use CV, not a train-fit score - a high-capacity model (RF) memorises shuffled labels
    in-sample and would always look bad. If the real model's CV score isn't clearly above this, its
    signal is chance. # ponytail: opt-in and O(n_permutations·folds·fit) — keep it small (~5-10)."""
    x_matrix = np.asarray(x_matrix, dtype=float)
    if int(n_permutations) < 1:
        return None
    rng = np.random.default_rng(int(seed))
    y_fit = y_vector.astype(float) if task == "regression" else y_vector.astype(int)
    scores: list[float] = []
    for _ in range(int(n_permutations)):
        shuffled = rng.permutation(y_fit)
        if task == "classification" and np.unique(shuffled).size < 2:
            continue
        metrics = cross_validation_metrics(
            x_matrix, shuffled, folds=folds, algorithm=algorithm, task=task,
            hyperparams=hyperparams, feature_kind=feature_kind, corr_threshold=corr_threshold,
        )
        score = metrics["q2" if task == "regression" else "cv_mcc"]
        if score is not None:
            scores.append(float(score))
    return float(np.mean(scores)) if scores else None


def _surviving_feature_names(estimator, feature_names: Sequence[str]) -> list[str]:
    """Feature names left after the pipeline's variance+correlation selectors dropped columns,
    in order. Non-pipeline estimators (ecfp4) pass names through unchanged."""
    names = [str(n) for n in feature_names]
    steps = getattr(estimator, "named_steps", {}) or {}
    for key in ("variance", "correlation"):  # applied in this order in _build_estimator
        step = steps.get(key)
        if step is not None and hasattr(step, "get_support"):
            mask = list(step.get_support())
            if len(mask) == len(names):
                names = [n for n, keep in zip(names, mask) if keep]
    return names


def _histogram_gain_importances(model) -> np.ndarray | None:
    """Normalised total split gain per feature for a HistGradientBoosting model, which exposes no
    ``feature_importances_``. Reads its fitted trees (private ``_predictors``); None for any other
    estimator or if that layout changes."""
    predictors = getattr(model, "_predictors", None)
    n_features = getattr(model, "n_features_in_", None)
    if not predictors or not n_features:
        return None
    try:
        gains = np.zeros(int(n_features), dtype=float)
        for iteration in predictors:  # one tree per class (multiclass) per iteration
            for tree in iteration:
                nodes = tree.nodes[tree.nodes["is_leaf"] == 0]  # uint8, not bool
                np.add.at(gains, nodes["feature_idx"], nodes["gain"])
    except (AttributeError, KeyError, ValueError, IndexError):
        return None
    total = gains.sum()
    return gains / total if total > 0 else gains


def feature_importance(estimator, feature_names: Sequence[str], *, top_n: int = 15) -> list[tuple[str, float]]:
    """Top-N (name, weight) by magnitude: tree importances, or the signed coefficients of a
    linear model (comparable because the pipeline scales its features); [] when the estimator
    exposes neither. Names are mapped through the selectors so they line up with the
    estimator's retained features."""
    model = estimator.named_steps["model"] if hasattr(estimator, "named_steps") else estimator
    importances = getattr(model, "feature_importances_", None)
    if importances is None:
        importances = _histogram_gain_importances(model)
    if importances is None:
        coef = getattr(model, "coef_", None)
        if coef is None:
            return []
        coef = np.atleast_2d(np.asarray(coef, dtype=float))
        # One row is a regression or a binary classifier: keep the sign. Several rows are one
        # per class, where a sign has no single meaning: report the mean magnitude.
        importances = coef[0] if coef.shape[0] == 1 else np.abs(coef).mean(axis=0)
    names = _surviving_feature_names(estimator, feature_names)
    if len(names) != len(importances):  # selection changed shape unexpectedly — fall back to indices
        names = [f"f{i}" for i in range(len(importances))]
    pairs = sorted(zip(names, (float(v) for v in importances)), key=lambda kv: abs(kv[1]), reverse=True)
    return pairs[: int(top_n)]


# A molecule is in the domain when its mean Tanimoto to the AD_K most similar training
# molecules reaches AD_THRESHOLD.
AD_K = 5
AD_THRESHOLD = 0.3


# Similarity cells per block of query rows in domain_similarity (float32: 128 MB a matrix).
_AD_BLOCK_CELLS = 32_000_000


def domain_similarity(train_bits, query_bits, k: int = AD_K, *, exclude=None) -> np.ndarray:
    """Mean Tanimoto of each query row to its ``k`` most similar training rows (0/1 matrices).

    ``exclude`` (one int per query row, -1 for none) is a training row that query row may not
    count: the query IS that training molecule, and its own similarity of 1.0 would make every
    training molecule look in-domain. Such rows average over the other training molecules.

    Query rows go in blocks so memory stays bounded (~2 block matrices): the whole query × train
    matrix at once was 4.3 GB a copy for 39k ligands × 27k training molecules, ~18 GB with its
    temporaries."""
    train = np.asarray(train_bits, dtype=np.float32)
    query = np.atleast_2d(np.asarray(query_bits, dtype=np.float32))
    skip = None if exclude is None else np.asarray(exclude, dtype=np.int64)
    if skip is not None and skip.shape != (query.shape[0],):
        raise ValueError("exclude needs one training row index (or -1) per query row.")
    if skip is not None and (skip < -1).any():
        # Only -1 means "nothing to skip". Letting any negative through would quietly read as
        # that and hand back a score measured against one molecule too many.
        raise ValueError("exclude takes a training row index, or -1 for none; not a negative index.")
    # Never more neighbours than there are training molecules, and never fewer than one. A row
    # that skips its own molecule has one candidate fewer, but only *that* row: taking the
    # reduction off everyone would make a molecule's score depend on which rows it was batched
    # with, and the same molecule would land on either side of AD_THRESHOLD run to run.
    k = max(1, min(int(k), train.shape[0]))
    train_t, train_sum = train.T.copy(), train.sum(axis=1)
    query_sum = query.sum(axis=1)
    out = np.empty(query.shape[0], dtype=np.float64)
    step = max(1, _AD_BLOCK_CELLS // max(1, train.shape[0]))
    for start in range(0, query.shape[0], step):
        rows = slice(start, start + step)
        inter = query[rows] @ train_t
        union = query_sum[rows, None] + train_sum[None, :]
        union -= inter
        np.divide(inter, union, out=inter, where=union > 0)  # union 0 -> inter is 0 already
        del union
        inter *= -1  # the k largest = the k smallest of the negation, partitioned in place
        if skip is not None:
            own = np.flatnonzero(skip[rows] >= 0)
            inter[own, skip[rows][own]] = np.inf  # sorts last: never among the k nearest
        inter.partition(k - 1, axis=1)
        nearest = -inter[:, :k]
        if skip is None:
            out[rows] = nearest.mean(axis=1)
        else:
            # Only when k left room for it does a row's own molecule reach the k nearest; drop it
            # there and average over what that row actually had.
            own = np.isneginf(nearest)
            counts = k - own.sum(axis=1)
            np.copyto(nearest, 0.0, where=own)
            # counts hits 0 only for a lone training molecule queried as itself, which has no
            # other neighbour to average: the sum is 0 too, so it scores 0.
            out[rows] = nearest.sum(axis=1) / np.maximum(counts, 1)
    return out


def save_model(path: str | Path, model: FittedModel) -> Path:
    artifact = Path(path).expanduser().resolve()
    artifact.parent.mkdir(parents=True, exist_ok=True)
    _dump_model(artifact, model)
    return artifact


def model_file(identity: str | None = None) -> str:
    """Where a model's file goes, relative to the project root (`RESOURCE_QSAR_MODELS`): named by
    its training identity, so training it again rewrites the same file."""
    from uuid import uuid4

    return f"models/{identity or uuid4().hex}.joblib"


def model_bytes(model: FittedModel) -> bytes:
    from io import BytesIO

    output = BytesIO()
    _dump_model(output, model)
    return output.getvalue()


def _dump_model(output, model: FittedModel) -> None:
    import pickle

    import joblib
    from joblib.numpy_pickle import NumpyPickler

    # joblib pickles with pure-Python pickle._Pickler. Once PyMOL is imported (the GUI process),
    # chempy.pkl has made that pickler write str as Python 2 strings, and a worker without PyMOL
    # cannot read the file back. joblib copied the dispatch table when it was imported, so it is
    # restored there; the class still has the stock savers.
    dispatch = NumpyPickler.dispatch
    patched = dispatch[str], dispatch[bytes]
    dispatch[str], dispatch[bytes] = pickle._Pickler.save_str, pickle._Pickler.save_bytes
    try:
        joblib.dump(model, output)
    finally:
        dispatch[str], dispatch[bytes] = patched


def load_model(path: str | Path) -> FittedModel:
    require_sklearn()  # the pickle holds sklearn estimators
    import joblib

    model = joblib.load(Path(path).expanduser().resolve())
    if not isinstance(model, FittedModel):
        raise ValueError(f"Artifact is not a FittedModel: {path}")
    return model


__all__ = [
    "algorithm_help",
    "FittedModel",
    "SUPPORTED_QSAR_ALGORITHMS",
    "classification_metrics",
    "cross_validation_metrics",
    "feature_importance",
    "fit_model",
    "load_model",
    "regression_metrics",
    "require_sklearn",
    "save_model",
    "supported_algorithms",
    "y_scramble_score",
]
