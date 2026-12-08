"""Pre-specified analysis settings.

Everything that can change a result lives here, is written into
results.json and the report, and is hashed into every cache key. Change a value
here (or pass --quick) rather than editing numbers inside the code. See
docs/analysis_plan.md for why each value was chosen.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, replace
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "tcga_gbm"
METADATA_FILE = ROOT / "metadata" / "samples.tsv"
OUT_DIR = ROOT / "outputs"
CACHE_DIR = OUT_DIR / "cache"
RESULTS_FILE = OUT_DIR / "results.json"
REPORT_FILE = OUT_DIR / "report.md"

GROUPS = ["Primary Tumor", "Recurrent Tumor", "Solid Tissue Normal"]

# Each prediction task is one clinical question with a positive and a negative class.
TASKS = {
    "tumor_vs_normal": {
        "question": "Does this brain-tissue sample contain glioblastoma (primary or recurrent) or normal tissue?",
        "positive": ["Primary Tumor", "Recurrent Tumor"], "positive_label": "Tumor",
        "negative": ["Solid Tissue Normal"], "negative_label": "Normal",
    },
    "recurrent_vs_primary": {
        "question": "Is this glioblastoma sample from a recurrence rather than the primary tumor?",
        "positive": ["Recurrent Tumor"], "positive_label": "Recurrent",
        "negative": ["Primary Tumor"], "negative_label": "Primary",
    },
}


@dataclass(frozen=True)
class Config:
    seed: int = 42
    n_jobs: int = 2

    # --- input -------------------------------------------------------------
    value_column: str = "tpm_unstranded"       # model features: log2(TPM + 1)
    count_column: str = "unstranded"           # differential expression: raw counts

    # --- sample QC (GTEx-style thresholds, fixed before looking at outcomes) --
    min_assigned_reads: float = 10e6           # reads assigned to genes
    min_assigned_fraction: float = 0.20        # assigned / all reads
    min_corr_robust_z: float = -3.5            # median inter-sample correlation, robust z
    qc_exclude: bool = True                    # False = flag only (sensitivity analysis)
    one_sample_per_patient_type: bool = True   # drop technical/vial duplicates

    # --- features (fitted inside every training fold) ----------------------
    min_log_expr: float = 1.0                  # log2(TPM+1) >= 1 counts as "expressed"
    min_expr_fraction: float = 0.20            # ... in >= 20% of training samples
    n_top_genes: int = 2000                    # most variable of those (training fold)

    # --- model & validation -------------------------------------------------
    C_grid: tuple = (0.001, 0.01, 0.1, 1.0)    # L2 strength, tuned in the inner loop
    outer_folds: int = 5
    inner_folds: int = 3
    repeats: int = 5                           # repeated outer CV with new splits
    threshold: float = 0.5                     # pre-specified decision threshold
    n_bootstrap: int = 1000                    # patient-level bootstrap for 95% CIs
    n_permutations: int = 100                  # label-permutation test
    n_stable_genes: int = 50                   # genes counted per fold for stability
    min_minority_for_claims: int = 10          # below this: estimates flagged exploratory

    # --- differential expression -------------------------------------------
    de_method: str = "deseq2"                  # deseq2 | welch (fallback)
    de_min_count: int = 10
    de_fdr: float = 0.05
    de_min_abs_lfc: float = 1.0

    quick: bool = False                        # development mode: not for reporting

    def to_dict(self) -> dict:
        d = asdict(self)
        d["C_grid"] = list(self.C_grid)
        return d

    def de_digest(self, *parts) -> str:
        """Cache key for differential expression: only the settings DE depends on."""
        keys = ["count_column", "de_method", "de_min_count", "de_fdr", "de_min_abs_lfc"]
        payload = json.dumps([{k: getattr(self, k) for k in keys}, *parts], sort_keys=True, default=str)
        return hashlib.sha256(payload.encode()).hexdigest()[:16]

    def digest(self, *parts) -> str:
        payload = json.dumps([self.to_dict(), *parts], sort_keys=True, default=str)
        return hashlib.sha256(payload.encode()).hexdigest()[:16]


def quick_config(cfg: Config | None = None) -> Config:
    """Fast settings for development and dashboard demos. Results are marked as quick."""
    return replace(cfg or Config(), repeats=1, n_permutations=20, n_bootstrap=200, quick=True)


DEFAULT = Config()
