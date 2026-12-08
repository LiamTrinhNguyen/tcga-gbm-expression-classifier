"""Cohort assembly: sample QC, duplicates, and batch / confounding checks.

Rules are fixed in Config before any model is fitted. Every excluded sample
keeps its row in the cohort table with the reason, so the participant flow
(files → analysed samples) can be reported.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from .config import Config


MIN_GROUP_FOR_OUTLIER_TEST = 5   # a robust z needs a few samples to define "typical"


def robust_z(x: pd.Series) -> pd.Series:
    """Modified z-score (Iglewicz & Hoaglin): 0.6745 (x - median) / MAD."""
    med = x.median()
    mad = (x - med).abs().median()
    return 0.6745 * (x - med) / mad if mad > 0 else x * 0


def build_cohort(samples: pd.DataFrame, meta: pd.DataFrame | None, qc: pd.DataFrame,
                 log_expr: pd.DataFrame, cfg: Config) -> pd.DataFrame:
    c = samples.set_index("sample_id")[["group", "file_name"]].join(qc.astype(float))
    if meta is not None:
        c = c.join(meta.set_index("file_name"), on="file_name")
    else:
        for col in ["patient", "sample_barcode", "gdc_sample_type", "tss", "plate", "sex", "age_at_diagnosis_years"]:
            c[col] = np.nan
    c["has_patient_id"] = c["patient"].notna()
    c["patient"] = c["patient"].fillna(pd.Series(c.index, index=c.index))  # fall back to one "patient" per file

    reasons: dict[str, list[str]] = {sid: [] for sid in c.index}

    # 1. labels must agree with GDC
    bad_label = c["gdc_sample_type"].notna() & (c["gdc_sample_type"] != c["group"])
    for sid in c.index[bad_label]:
        reasons[sid].append("folder label disagrees with GDC sample type")

    # 2. sequencing depth / assignment
    for sid in c.index[c["assigned_reads"] < cfg.min_assigned_reads]:
        reasons[sid].append(f"assigned reads {c.at[sid, 'assigned_reads'] / 1e6:.1f}M < {cfg.min_assigned_reads / 1e6:.0f}M")
    for sid in c.index[c["assigned_fraction"] < cfg.min_assigned_fraction]:
        reasons[sid].append(f"assignment rate {c.at[sid, 'assigned_fraction']:.2f} < {cfg.min_assigned_fraction:.2f}")

    # 3. expression outliers: median Pearson correlation to the other samples *of the same
    #    sample type* (comparing across types would flag a whole biological class)
    expressed = (log_expr >= cfg.min_log_expr).mean() >= cfg.min_expr_fraction
    E = log_expr.loc[:, expressed]
    c["median_correlation"] = np.nan
    c["correlation_z"] = np.nan
    for g, ids in c.groupby("group").groups.items():
        if len(ids) < MIN_GROUP_FOR_OUTLIER_TEST:
            continue
        corr = np.corrcoef(E.loc[ids].to_numpy())
        np.fill_diagonal(corr, np.nan)
        med = pd.Series(np.nanmedian(corr, axis=1), index=ids)
        c.loc[ids, "median_correlation"] = med
        c.loc[ids, "correlation_z"] = robust_z(med)
    for sid in c.index[c["correlation_z"] < cfg.min_corr_robust_z]:
        reasons[sid].append(f"expression outlier (correlation z {c.at[sid, 'correlation_z']:.1f})")

    c["qc_flags"] = pd.Series({k: "; ".join(v) for k, v in reasons.items()})
    c["qc_pass"] = c["qc_flags"] == ""
    c["excluded"] = ~c["qc_pass"] if cfg.qc_exclude else False
    c["exclusion_reason"] = np.where(c["excluded"], c["qc_flags"], "")

    # 4. one sample per patient and sample type (keep the deepest library)
    if cfg.one_sample_per_patient_type:
        kept = c[~c["excluded"]].sort_values("assigned_reads", ascending=False)
        dup = kept.duplicated(subset=["patient", "group"], keep="first")
        for sid in dup[dup].index:
            c.at[sid, "excluded"] = True
            c.at[sid, "exclusion_reason"] = "duplicate: another sample of the same patient and type kept"
    c["included"] = ~c["excluded"]
    return c


def participant_flow(c: pd.DataFrame) -> list[dict]:
    steps = [{"step": "Files found", "n": int(len(c)), "patients": int(c["patient"].nunique())}]
    qc_fail = c["excluded"] & ~c["exclusion_reason"].str.startswith("duplicate")
    steps.append({"step": "Excluded by sequencing / expression QC", "n": int(qc_fail.sum()),
                  "patients": int(c.loc[qc_fail, "patient"].nunique())})
    dup = c["exclusion_reason"].str.startswith("duplicate")
    steps.append({"step": "Excluded as duplicate of the same patient and type", "n": int(dup.sum()),
                  "patients": int(c.loc[dup, "patient"].nunique())})
    inc = c[c["included"]]
    steps.append({"step": "Analysed", "n": int(len(inc)), "patients": int(inc["patient"].nunique()),
                  "by_group": inc["group"].value_counts().to_dict()})
    return steps


def cohort_characteristics(c: pd.DataFrame, groups: list[str]) -> list[dict]:
    inc = c[c["included"]]
    rows = []
    for g in groups + [x for x in inc["group"].unique() if x not in groups]:
        sub = inc[inc["group"] == g]
        if sub.empty:
            continue
        age = pd.to_numeric(sub["age_at_diagnosis_years"], errors="coerce").dropna()
        sex = sub["sex"].fillna("unknown").value_counts().to_dict()
        rows.append({
            "group": g, "samples": int(len(sub)), "patients": int(sub["patient"].nunique()),
            "age_median": round(float(age.median()), 1) if len(age) else None,
            "age_iqr": [round(float(age.quantile(.25)), 1), round(float(age.quantile(.75)), 1)] if len(age) else None,
            "age_missing": int(len(sub) - len(age)),
            "sex": {k: int(v) for k, v in sex.items()},
            "plates": sorted(sub["plate"].dropna().astype(str).unique().tolist()),
            "tss_count": int(sub["tss"].nunique()),
            "median_assigned_reads_M": round(float(sub["assigned_reads"].median() / 1e6), 1),
        })
    return rows


def cramers_v(a: pd.Series, b: pd.Series) -> float:
    table = pd.crosstab(a, b)
    if min(table.shape) < 2:
        return float("nan")
    chi2 = stats.chi2_contingency(table, correction=False)[0]
    n = table.to_numpy().sum()
    return float(np.sqrt(chi2 / (n * (min(table.shape) - 1))))


def batch_assessment(c: pd.DataFrame, log_expr: pd.DataFrame, tasks: dict, cfg: Config) -> dict:
    """PCA of included samples; is the main variation explained by plate / site?
    Is any task label confounded with plate / site?"""
    inc = c[c["included"]]
    X = log_expr.loc[inc.index]
    expressed = (X >= cfg.min_log_expr).mean() >= cfg.min_expr_fraction
    X = X.loc[:, expressed]
    X = X.loc[:, X.var().sort_values(ascending=False).index[:cfg.n_top_genes]]
    pca = PCA(n_components=min(10, *X.shape), random_state=cfg.seed)
    pcs = pca.fit_transform(StandardScaler().fit_transform(X))

    pc_assoc = []
    for factor in ["group", "plate", "tss"]:
        lab = inc[factor].astype(str)
        keep = lab.map(lab.value_counts()) >= 3     # levels with >= 3 samples
        for k in range(3):
            groups = [pcs[(keep & (lab == lv)).to_numpy(), k] for lv in lab[keep].unique()]
            p = float(stats.kruskal(*groups).pvalue) if len(groups) >= 2 else float("nan")
            pc_assoc.append({"factor": factor, "pc": f"PC{k + 1}", "kruskal_p": p})

    confounding = []
    for key, t in tasks.items():
        in_task = inc["group"].isin(t["positive"] + t["negative"])
        y = inc.loc[in_task, "group"].isin(t["positive"])
        for factor in ["plate", "tss"]:
            f = inc.loc[in_task, factor].astype(str)
            v = cramers_v(y, f)
            pos_levels, neg_levels = set(f[y]), set(f[~y])
            confounding.append({
                "task": key, "factor": factor, "cramers_v": round(v, 3),
                "shared_levels": sorted(pos_levels & neg_levels),
                "positive_only_levels": sorted(pos_levels - neg_levels),
                "negative_only_levels": sorted(neg_levels - pos_levels),
                "fully_separated": not (pos_levels & neg_levels),
                "counts": {lv: {"positive": int(((f == lv) & y).sum()), "negative": int(((f == lv) & ~y).sum())}
                           for lv in sorted(set(f))},
            })

    return {
        "explained_variance": [round(float(v), 4) for v in pca.explained_variance_ratio_],
        "points": [{"id": sid, "group": inc.at[sid, "group"], "plate": str(inc.at[sid, "plate"]),
                    "tss": str(inc.at[sid, "tss"]), "patient": str(inc.at[sid, "patient"]),
                    "pc1": round(float(p[0]), 3), "pc2": round(float(p[1]), 3)}
                   for sid, p in zip(inc.index, pcs)],
        "pc_association": pc_assoc,
        "confounding": confounding,
    }
