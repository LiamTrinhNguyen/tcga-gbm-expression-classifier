"""Leakage-free, patient-grouped, nested cross-validation for one binary task.

Design (see docs/analysis_plan.md):
- Gene filtering, variance selection and scaling are steps of the sklearn
  Pipeline, so they are fitted on training folds only.
- Outer loop: StratifiedGroupKFold by patient, repeated with new shuffles.
  Inner loop: the same, used only to choose the L2 strength C (AUROC).
- Every sample gets one out-of-fold probability per repeat. Their mean per sample
  is used for the headline metrics. 95% CIs come from a patient-level (cluster)
  bootstrap of those predictions; spread across repeats is reported too.
- Chance level is tested with a label-permutation test.
- Calibration (Brier, slope, intercept-in-the-large, reliability bins) is
  reported alongside discrimination.
"""

from __future__ import annotations

from collections import Counter

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin, clone
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import (average_precision_score, brier_score_loss, matthews_corrcoef, roc_auc_score,
                             roc_curve)
from sklearn.model_selection import GridSearchCV, StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

from .config import Config


class ExpressionFilter(BaseEstimator, TransformerMixin):
    """Keep genes expressed (>= min_log_expr) in >= min_fraction of the *training*
    samples, then the n_top most variable of those. Fitted per fold."""

    def __init__(self, min_log_expr=1.0, min_fraction=0.2, n_top=2000):
        self.min_log_expr, self.min_fraction, self.n_top = min_log_expr, min_fraction, n_top

    def fit(self, X, y=None):
        X = np.asarray(X)
        expressed = np.flatnonzero((X >= self.min_log_expr).mean(axis=0) >= self.min_fraction)
        var = X[:, expressed].var(axis=0)
        self.selected_ = np.sort(expressed[np.argsort(var)[::-1][:self.n_top]])
        return self

    def transform(self, X):
        return np.asarray(X)[:, self.selected_]


def make_pipeline(cfg: Config, C: float = 0.01) -> Pipeline:
    return Pipeline([
        ("filter", ExpressionFilter(cfg.min_log_expr, cfg.min_expr_fraction, cfg.n_top_genes)),
        ("scale", StandardScaler()),
        ("lr", LogisticRegression(C=C, class_weight="balanced", solver="liblinear", max_iter=5000)),
    ])


# --------------------------------------------------------------------------- #
# metrics
# --------------------------------------------------------------------------- #
def binary_metrics(y: np.ndarray, p: np.ndarray, threshold: float) -> dict:
    y = np.asarray(y).astype(int)
    pred = (p >= threshold).astype(int)
    tp = int(((pred == 1) & (y == 1)).sum()); fn = int(((pred == 0) & (y == 1)).sum())
    fp = int(((pred == 1) & (y == 0)).sum()); tn = int(((pred == 0) & (y == 0)).sum())
    div = lambda a, b: a / b if b else float("nan")
    sens, spec = div(tp, tp + fn), div(tn, tn + fp)
    both = len(np.unique(y)) == 2
    return {
        "auroc": float(roc_auc_score(y, p)) if both else float("nan"),
        "auprc": float(average_precision_score(y, p)) if both else float("nan"),
        "balanced_accuracy": (sens + spec) / 2,
        "sensitivity": sens, "specificity": spec,
        "ppv": div(tp, tp + fp), "npv": div(tn, tn + fn),
        "f1": div(2 * tp, 2 * tp + fp + fn),
        "mcc": float(matthews_corrcoef(y, pred)) if both else float("nan"),
        "brier": float(brier_score_loss(y, p)),
        "tp": tp, "fn": fn, "fp": fp, "tn": tn,
    }


CI_METRICS = ["auroc", "auprc", "balanced_accuracy", "sensitivity", "specificity", "ppv", "npv", "mcc", "brier"]


def cluster_bootstrap(y, p, patients, cfg: Config) -> dict:
    """95% percentile CIs, resampling patients (not samples) with replacement."""
    rng = np.random.default_rng(cfg.seed)
    uniq = np.unique(patients)
    idx_by_patient = {pt: np.flatnonzero(patients == pt) for pt in uniq}
    draws = {m: [] for m in CI_METRICS}
    for _ in range(cfg.n_bootstrap):
        pick = rng.choice(uniq, size=len(uniq), replace=True)
        idx = np.concatenate([idx_by_patient[pt] for pt in pick])
        if len(np.unique(y[idx])) < 2:
            continue
        m = binary_metrics(y[idx], p[idx], cfg.threshold)
        for k in CI_METRICS:
            draws[k].append(m[k])
    return {k: [round(float(np.nanpercentile(v, 2.5)), 4), round(float(np.nanpercentile(v, 97.5)), 4)]
            if v else [None, None] for k, v in draws.items()}


def calibration(y, p, n_bins: int = 5) -> dict:
    eps = 1e-6
    pc = np.clip(p, eps, 1 - eps)
    logit = np.log(pc / (1 - pc)).reshape(-1, 1)
    if len(np.unique(y)) == 2:
        fit = LogisticRegression(C=1e6, solver="lbfgs").fit(logit, y)
        slope = float(fit.coef_[0, 0])
    else:
        slope = float("nan")
    edges = np.linspace(0, 1, n_bins + 1)
    bins = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (p >= lo) & ((p < hi) if hi < 1 else (p <= hi))
        if m.any():
            bins.append({"lo": round(lo, 2), "hi": round(hi, 2), "n": int(m.sum()),
                         "mean_predicted": round(float(p[m].mean()), 4), "observed": round(float(y[m].mean()), 4)})
    return {"slope": round(slope, 3), "intercept_in_the_large": round(float(y.mean() - p.mean()), 4), "bins": bins}


# --------------------------------------------------------------------------- #
# nested CV
# --------------------------------------------------------------------------- #
def _n_splits(y, groups, wanted: int) -> int:
    """Folds can't exceed the number of patients in the minority class."""
    minority = min(len(np.unique(groups[y == 1])), len(np.unique(groups[y == 0])))
    return int(max(2, min(wanted, minority)))


def evaluate_task(X: np.ndarray, y: np.ndarray, patients: np.ndarray, gene_ids: np.ndarray,
                  gene_names: pd.Series, cfg: Config, emit, task_key: str) -> dict:
    n_outer = _n_splits(y, patients, cfg.outer_folds)
    oof = np.full((cfg.repeats, len(y)), np.nan)
    chosen_C, fold_rows = [], []
    gene_hits = Counter()
    gene_sign = Counter()
    total_folds = cfg.repeats * n_outer
    done = 0

    for rep in range(cfg.repeats):
        outer = StratifiedGroupKFold(n_splits=n_outer, shuffle=True, random_state=cfg.seed + rep)
        for fold, (tr, te) in enumerate(outer.split(X, y, patients), start=1):
            n_inner = _n_splits(y[tr], patients[tr], cfg.inner_folds)
            inner = StratifiedGroupKFold(n_splits=n_inner, shuffle=True, random_state=cfg.seed + 1000 + rep)
            search = GridSearchCV(make_pipeline(cfg), {"lr__C": list(cfg.C_grid)}, scoring="roc_auc",
                                  cv=inner, refit=True, error_score=np.nan)
            search.fit(X[tr], y[tr], groups=patients[tr])
            model = search.best_estimator_
            oof[rep, te] = model.predict_proba(X[te])[:, 1]
            C = float(search.best_params_["lr__C"])
            chosen_C.append(C)

            coef = model.named_steps["lr"].coef_[0]
            sel = model.named_steps["filter"].selected_
            for j in np.argsort(np.abs(coef))[::-1][:cfg.n_stable_genes]:
                gid = gene_ids[sel[j]]
                gene_hits[gid] += 1
                gene_sign[gid] += 1 if coef[j] > 0 else -1

            m = binary_metrics(y[te], oof[rep, te], cfg.threshold)
            fold_rows.append({"repeat": rep + 1, "fold": fold, "C": C, "n_test": int(len(te)),
                              "n_test_positive": int(y[te].sum()),
                              "auroc": None if np.isnan(m["auroc"]) else round(m["auroc"], 4),
                              "balanced_accuracy": round(m["balanced_accuracy"], 4)})
            done += 1
            auc_txt = "n/a" if np.isnan(m["auroc"]) else f"{m['auroc']:.3f}"
            emit("progress", stage="model", done=done, total=total_folds,
                 message=f"{task_key}: repeat {rep + 1}, fold {fold}/{n_outer}, C={C:g}, AUROC {auc_txt}")

    per_repeat = [binary_metrics(y, oof[r], cfg.threshold) for r in range(cfg.repeats)]
    p_mean = oof.mean(axis=0)
    point = binary_metrics(y, p_mean, cfg.threshold)
    ci = cluster_bootstrap(y, p_mean, patients, cfg)
    fpr, tpr, thr = roc_curve(y, p_mean)

    # permutation test with the most often chosen C (fixed), same grouped CV scheme
    C_mode = Counter(chosen_C).most_common(1)[0][0]
    perm = permutation_test(X, y, patients, cfg, C_mode, n_outer, emit, task_key)

    # final model on all analysed samples, C tuned by grouped CV
    search = GridSearchCV(make_pipeline(cfg), {"lr__C": list(cfg.C_grid)}, scoring="roc_auc",
                          cv=StratifiedGroupKFold(n_splits=_n_splits(y, patients, cfg.inner_folds), shuffle=True,
                                                  random_state=cfg.seed), error_score=np.nan)
    search.fit(X, y, groups=patients)
    final = search.best_estimator_
    coef = final.named_steps["lr"].coef_[0]
    sel = final.named_steps["filter"].selected_
    order = np.argsort(coef)
    top = lambda idx: [{"gene": str(gene_names.get(gene_ids[sel[j]], gene_ids[sel[j]])), "gene_id": str(gene_ids[sel[j]]),
                        "coef": round(float(coef[j]), 4),
                        "stability": round(gene_hits[gene_ids[sel[j]]] / total_folds, 3)} for j in idx]

    stable = [{"gene": str(gene_names.get(g, g)), "gene_id": str(g), "frequency": round(n / total_folds, 3),
               "direction": "up in positive" if gene_sign[g] > 0 else "down in positive"}
              for g, n in gene_hits.most_common(30)]

    summary = lambda k: {"mean": round(float(np.nanmean([r[k] for r in per_repeat])), 4),
                         "sd": round(float(np.nanstd([r[k] for r in per_repeat])), 4)}
    return {
        "n_samples": int(len(y)), "n_patients": int(len(np.unique(patients))),
        "n_positive": int(y.sum()), "n_negative": int((1 - y).sum()),
        "n_positive_patients": int(len(np.unique(patients[y == 1]))),
        "n_negative_patients": int(len(np.unique(patients[y == 0]))),
        "outer_folds": n_outer, "repeats": cfg.repeats,
        "threshold": cfg.threshold,
        "metrics": {k: (round(v, 4) if isinstance(v, float) and not np.isnan(v) else v) for k, v in point.items()},
        "ci95": ci,
        "across_repeats": {k: summary(k) for k in ["auroc", "balanced_accuracy", "sensitivity", "specificity"]},
        "chance": {"auroc": 0.5, "balanced_accuracy": 0.5, "prevalence": round(float(y.mean()), 4)},
        "permutation": perm,
        "calibration": calibration(y, p_mean),
        "roc": [{"fpr": round(float(a), 4), "tpr": round(float(b), 4)} for a, b in zip(fpr, tpr)],
        "chosen_C": dict(Counter(f"{c:g}" for c in chosen_C)),
        "final_C": float(search.best_params_["lr__C"]),
        "folds": fold_rows,
        "top_positive": top(order[::-1][:15]),
        "top_negative": top(order[:15]),
        "stable_genes": stable,
        "predictions": p_mean,          # replaced by a list with ids in the caller
    }


def permutation_test(X, y, patients, cfg: Config, C: float, n_splits: int, emit, task_key: str) -> dict:
    def grouped_auc(labels, seed):
        cv = StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed)
        p = np.full(len(labels), np.nan)
        for tr, te in cv.split(X, labels, patients):
            p[te] = clone(make_pipeline(cfg, C)).fit(X[tr], labels[tr]).predict_proba(X[te])[:, 1]
        return float(roc_auc_score(labels, p))

    observed = grouped_auc(y, cfg.seed)
    rng = np.random.default_rng(cfg.seed + 7)
    null = []
    for i in range(cfg.n_permutations):
        null.append(grouped_auc(rng.permutation(y), cfg.seed))
        if (i + 1) % 5 == 0 or i + 1 == cfg.n_permutations:
            emit("progress", stage="model", done=i + 1, total=cfg.n_permutations,
                 message=f"{task_key}: permutation {i + 1}/{cfg.n_permutations}")
    null = np.array(null)
    p_value = (1 + int((null >= observed).sum())) / (1 + len(null)) if len(null) else None
    return {"n": len(null), "C": C, "observed_auroc": round(observed, 4),
            "null_mean": round(float(null.mean()), 4) if len(null) else None,
            "null_95th": round(float(np.percentile(null, 95)), 4) if len(null) else None,
            "p_value": round(p_value, 4) if p_value is not None else None,
            "null": [round(float(v), 3) for v in null]}
