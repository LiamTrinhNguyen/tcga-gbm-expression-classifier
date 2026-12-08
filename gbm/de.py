"""Differential expression on raw counts with DESeq2 (pydeseq2).

- Input: unstranded STAR counts of protein-coding genes, analysed samples only.
- Independence: one sample per patient per comparison. A patient with both a
  primary and a recurrent sample contributes only the recurrent one to
  recurrent-vs-primary, so the unpaired model's assumption holds.
- Low-count filter (edgeR filterByExpr-style): count >= de_min_count in at least
  as many samples as the smaller group.
- Wald test, Benjamini–Hochberg FDR, apeGLM-shrunken log2 fold changes for ranking.
- If pydeseq2 is unavailable, a Welch t-test on log2-CPM is used and labelled as such.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy import stats

from .config import Config


def independent_samples(cohort: pd.DataFrame, positive: list[str], negative: list[str]) -> pd.DataFrame:
    inc = cohort[cohort["included"] & cohort["group"].isin(positive + negative)].copy()
    inc["is_case"] = inc["group"].isin(positive)
    # prefer the case sample when a patient has both
    inc = inc.sort_values(["is_case", "assigned_reads"], ascending=[False, False])
    return inc[~inc.duplicated(subset="patient", keep="first")]


def run_de(counts: pd.DataFrame, names: pd.Series, cohort: pd.DataFrame, positive: list[str],
           negative: list[str], cfg: Config) -> dict:
    s = independent_samples(cohort, positive, negative)
    n_case, n_ctrl = int(s["is_case"].sum()), int((~s["is_case"]).sum())
    dropped_pairs = int(cohort[cohort["included"] & cohort["group"].isin(positive + negative)].shape[0] - len(s))
    if n_case < 2 or n_ctrl < 2:
        return {"skipped": True, "reason": "fewer than 2 samples in a group"}

    C = counts.loc[s.index]
    keep = (C >= cfg.de_min_count).sum() >= min(n_case, n_ctrl)
    C = C.loc[:, keep]
    condition = np.where(s["is_case"], "test", "ctrl")   # 'ctrl' sorts first → reference level

    method = cfg.de_method
    if method == "deseq2":
        try:
            table = _deseq2(C, condition, cfg)
        except ImportError:
            method = "welch"
    if method == "welch":
        table = _welch_logcpm(C, condition)

    table["gene"] = names.reindex(table.index).fillna(pd.Series(table.index, index=table.index))
    sig = table[(table["padj"] < cfg.de_fdr) & (table["log2fc"].abs() >= cfg.de_min_abs_lfc)]
    return {
        "skipped": False, "method": "DESeq2 (pydeseq2), Wald test, apeGLM-shrunken LFC" if method == "deseq2"
        else "Welch t-test on log2-CPM (fallback: pydeseq2 not installed)",
        "case": positive, "control": negative, "n_case": n_case, "n_control": n_ctrl,
        "n_dropped_for_independence": dropped_pairs,
        "n_tested": int(len(table)), "n_up": int((sig["log2fc"] > 0).sum()), "n_down": int((sig["log2fc"] < 0).sum()),
        "fdr": cfg.de_fdr, "min_abs_lfc": cfg.de_min_abs_lfc,
        "genes": [{"gene": str(r.gene), "lfc": round(float(r.log2fc), 3),
                   "p": float(f"{r.pvalue:.3g}") if pd.notna(r.pvalue) else 1.0,
                   "fdr": float(f"{r.padj:.3g}") if pd.notna(r.padj) else 1.0,
                   "base_mean": round(float(r.base_mean), 1)}
                  for r in table.itertuples()],
    }


def _deseq2(C: pd.DataFrame, condition: np.ndarray, cfg: Config) -> pd.DataFrame:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    inference = DefaultInference(n_cpus=cfg.n_jobs)
    meta = pd.DataFrame({"condition": condition}, index=C.index)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dds = DeseqDataSet(counts=C.astype(int), metadata=meta, design="~condition",
                           refit_cooks=True, inference=inference, quiet=True)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=["condition", "test", "ctrl"], alpha=cfg.de_fdr,
                        inference=inference, quiet=True)
        ds.summary()
        unshrunk = ds.results_df[["pvalue", "padj"]].copy()
        ds.lfc_shrink(coeff="condition[T.test]")
    res = ds.results_df
    return pd.DataFrame({"base_mean": res["baseMean"], "log2fc": res["log2FoldChange"],
                         "pvalue": unshrunk["pvalue"], "padj": unshrunk["padj"].fillna(1.0)})


def _welch_logcpm(C: pd.DataFrame, condition: np.ndarray) -> pd.DataFrame:
    cpm = np.log2(C.div(C.sum(axis=1), axis=0) * 1e6 + 1)
    a, b = cpm[condition == "test"], cpm[condition == "ctrl"]
    _, p = stats.ttest_ind(a, b, equal_var=False, axis=0)
    p = np.nan_to_num(p, nan=1.0)
    return pd.DataFrame({"base_mean": C.mean(), "log2fc": a.mean() - b.mean(), "pvalue": p,
                         "padj": stats.false_discovery_control(p, method="bh")}, index=C.columns)
