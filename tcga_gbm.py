"""GBM-TRACE (Transcriptomic Recurrence And Classification Evaluation): TCGA-GBM RNA-seq pipeline.

    python -m gbm.metadata        # once: patient IDs / barcodes from GDC → metadata/samples.tsv
    python tcga_gbm.py            # full analysis (~5–8 min first time, cached after)
    python tcga_gbm.py --quick    # fast development run (marked as not for reporting)

Stages: discover → metadata → load → QC & cohort → batch check → models (nested,
patient-grouped CV per task) → differential expression (DESeq2) → report.
Each stage reports through an ``emit`` callback, which the dashboard
(dashboard/server.py) streams to the browser. Outputs: outputs/results.json and
outputs/report.md. The pre-specified plan is in docs/analysis_plan.md.
"""

from __future__ import annotations

import argparse
import json
import pickle
import platform
import time
from dataclasses import replace
from datetime import datetime, timezone
from importlib import metadata as importlib_metadata

import numpy as np
import pandas as pd

from gbm import __version__
from gbm import de as de_mod
from gbm import model as model_mod
from gbm import qc as qc_mod
from gbm.config import CACHE_DIR, DATA_DIR, DEFAULT, GROUPS, OUT_DIR, REPORT_FILE, RESULTS_FILE, ROOT, TASKS, Config, quick_config
from gbm.data import FILE_SUFFIX, dataset_signature, discover_samples, load_expression
from gbm.metadata import load_metadata
from gbm.report import checklist, render_markdown

__all__ = ["run_pipeline", "discover_samples", "dataset_signature", "STAGES", "RESULTS_FILE", "REPORT_FILE",
           "GROUPS", "DATA_DIR", "FILE_SUFFIX", "Config", "quick_config", "PipelineResult"]

STAGES = [
    ("discover", "Discover files"),
    ("metadata", "Patient metadata"),
    ("load", "Load expression"),
    ("qc", "Sample QC & cohort"),
    ("batch", "PCA & batch check"),
    ("model", "Nested CV models"),
    ("de", "Differential expression"),
    ("report", "Report & save"),
]


def print_emit(event: str, **payload) -> None:
    if event == "log":
        print(f"[{payload.get('level', 'info')}] {payload['message']}")
    elif event == "stage":
        print(f"== {payload['label']} ({payload['status']})")


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if np.isnan(o) else float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, (np.bool_,)):
        return bool(o)
    raise TypeError(type(o))


def _clean(o):
    """Replace float NaN with None so results.json is strict JSON."""
    if isinstance(o, float) and o != o:
        return None
    if isinstance(o, dict):
        return {k: _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    return o


def _cached(name: str, key: str, fn, use_cache: bool):
    path = CACHE_DIR / f"{name}-{key}.pkl"
    if use_cache and path.exists():
        try:
            with open(path, "rb") as fh:
                return pickle.load(fh), True
        except Exception:
            pass
    value = fn()
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as fh:
        pickle.dump(value, fh)
    return value, False


def _environment() -> dict:
    pkgs = {}
    for p in ["numpy", "pandas", "scipy", "scikit-learn", "pydeseq2"]:
        try:
            pkgs[p] = importlib_metadata.version(p)
        except importlib_metadata.PackageNotFoundError:
            pkgs[p] = "not installed"
    return {"pipeline_version": __version__, "python": platform.python_version(),
            "platform": platform.platform(), "packages": pkgs}


class PipelineResult:
    """Kept in memory by the dashboard: results plus the matrix for gene lookups."""

    def __init__(self, results: dict, log_expr: pd.DataFrame, cohort: pd.DataFrame, names: pd.Series):
        self.results, self.log_expr, self.cohort, self.names = results, log_expr, cohort, names
        self._by_name = {str(n).upper(): gid for gid, n in names.items()}

    def gene_values(self, query: str) -> dict | None:
        q = query.strip()
        gid = self._by_name.get(q.upper()) or (q if q in self.log_expr.columns else None)
        if gid is None:
            return None
        col = self.log_expr[gid]
        return {"gene": str(self.names.get(gid, gid)), "gene_id": gid,
                "points": [{"id": sid, "group": self.cohort.at[sid, "group"],
                            "included": bool(self.cohort.at[sid, "included"]), "value": round(float(v), 3)}
                           for sid, v in col.items()]}


def run_pipeline(emit=print_emit, use_cache: bool = True, cfg: Config = DEFAULT, write: bool = True) -> PipelineResult:
    timings, t_start = {}, time.perf_counter()
    labels = dict(STAGES)

    def stage(key):
        emit("stage", key=key, label=labels[key], status="running")
        return time.perf_counter()

    def done(key, t0, **extra):
        timings[key] = round(time.perf_counter() - t0, 2)
        emit("stage", key=key, label=labels[key], status="done", seconds=timings[key], **extra)

    def log(msg, level="info"):
        emit("log", level=level, message=msg)

    if cfg.quick:
        log("QUICK MODE: fewer repeats, permutations and bootstrap draws. Do not report these numbers.", "warn")

    # 1 ---------------------------------------------------------------------
    t = stage("discover")
    samples = discover_samples()
    counts = samples["group"].value_counts().to_dict()
    log(f"Found {len(samples)} files: " + ", ".join(f"{k} {v}" for k, v in counts.items()))
    done("discover", t, counts=counts)

    # 2 ---------------------------------------------------------------------
    t = stage("metadata")
    meta = load_metadata()
    if meta is None:
        log("metadata/samples.tsv missing: patients can't be grouped, so CV falls back to one group per file. "
            "Run `python -m gbm.metadata`.", "error")
    else:
        unknown = (~samples["file_name"].isin(meta["file_name"])).sum()
        if unknown:
            log(f"{unknown} files are not in metadata/samples.tsv. Re-run `python -m gbm.metadata`.", "warn")
        log(f"Metadata: {meta['patient'].nunique()} patients, {meta['plate'].nunique()} sequencing plates, "
            f"{meta['tss'].nunique()} tissue source sites")
    done("metadata", t)

    # 3 ---------------------------------------------------------------------
    t = stage("load")
    tpm, raw_counts, names, qc_metrics, sha = load_expression(samples, cfg, emit, use_cache=use_cache)
    log_expr = np.log2(tpm.fillna(0) + 1)
    log(f"Expression matrix: {tpm.shape[0]} samples × {tpm.shape[1]} protein-coding genes")
    done("load", t)

    # 4 ---------------------------------------------------------------------
    t = stage("qc")
    cohort = qc_mod.build_cohort(samples, meta, qc_metrics, log_expr, cfg)
    flow = qc_mod.participant_flow(cohort)
    for _, row in cohort[cohort["excluded"]].iterrows():
        log(f"Excluded {row.name[:8]} ({row['group']}, {row['patient']}): {row['exclusion_reason']}", "warn")
    inc = cohort[cohort["included"]]
    log(f"Analysed: {len(inc)} samples from {inc['patient'].nunique()} patients "
        f"({', '.join(f'{k} {v}' for k, v in inc['group'].value_counts().items())})")
    done("qc", t)

    # 5 ---------------------------------------------------------------------
    t = stage("batch")
    batch = qc_mod.batch_assessment(cohort, log_expr, TASKS, cfg)
    for c in batch["confounding"]:
        if c["factor"] == "plate" and c["fully_separated"]:
            log(f"{c['task']}: classes are on different sequencing plates "
                f"({c['positive_only_levels']} vs {c['negative_only_levels']}). Batch and biology are confounded.",
                "error")
    done("batch", t)

    # 6 ---------------------------------------------------------------------
    t = stage("model")
    data_key = sha.loc[inc.index].sort_index().to_list()
    tasks_out = {}
    for key, task in TASKS.items():
        sub = inc[inc["group"].isin(task["positive"] + task["negative"])]
        y = sub["group"].isin(task["positive"]).to_numpy().astype(int)
        patients = sub["patient"].astype(str).to_numpy()
        X = log_expr.loc[sub.index].to_numpy()
        log(f"{key}: {int(y.sum())} {task['positive_label']} vs {int((1 - y).sum())} {task['negative_label']} "
            f"({len(np.unique(patients))} patients)")
        n_min = min(len(np.unique(patients[y == 1])), len(np.unique(patients[y == 0])))
        if n_min < 2:
            log(f"{key}: skipped, fewer than 2 patients in one class", "error")
            tasks_out[key] = {"skipped": True, "reason": "fewer than 2 patients in one class",
                              **{k: task[k] for k in ["question", "positive", "negative"]}}
            continue
        res, hit = _cached(f"model-{key}", cfg.digest(key, data_key, list(sub.index), list(patients)),
                           lambda: model_mod.evaluate_task(X, y, patients, log_expr.columns.to_numpy(), names,
                                                           cfg, emit, key), use_cache)
        if hit:
            log(f"{key}: reused cached model results (same data and settings)")
        res = dict(res)
        res["predictions"] = [{"id": sid, "patient": pt, "group": g, "plate": str(pl), "y": int(yy),
                               "p": round(float(p), 4)}
                              for sid, pt, g, pl, yy, p in zip(sub.index, patients, sub["group"], sub["plate"], y,
                                                               res["predictions"])]
        res.update({k: task[k] for k in ["question", "positive", "negative", "positive_label", "negative_label"]})
        m, ci = res["metrics"], res["ci95"]
        log(f"{key}: AUROC {m['auroc']:.3f} (95% CI {ci['auroc'][0]}–{ci['auroc'][1]}), balanced accuracy "
            f"{m['balanced_accuracy']:.3f}, permutation p = {res['permutation']['p_value']}")
        tasks_out[key] = res
    done("model", t)

    # 7 ---------------------------------------------------------------------
    t = stage("de")
    de_out = {}
    for key, task in TASKS.items():
        emit("progress", stage="de", done=len(de_out), total=len(TASKS), message=f"DESeq2: {key} (takes a few minutes)")
        sub_ids = sorted(inc.index[inc["group"].isin(task["positive"] + task["negative"])])
        res, hit = _cached(f"de-{key}", cfg.de_digest(key, sha.loc[sub_ids].to_list(), sub_ids),
                           lambda: de_mod.run_de(raw_counts, names, cohort, task["positive"], task["negative"], cfg),
                           use_cache)
        de_out[key] = res
        if not res.get("skipped"):
            log(f"DE {key}: {res['n_up']} up, {res['n_down']} down of {res['n_tested']} genes"
                + (" (cached)" if hit else ""))
    emit("progress", stage="de", done=len(TASKS), total=len(TASKS), message="done")
    done("de", t)

    # 8 ---------------------------------------------------------------------
    t = stage("report")
    excluded = cohort[cohort["excluded"]]
    results = {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "config": cfg.to_dict(),
        "config_digest": cfg.digest(),
        "environment": _environment(),
        "dataset": {
            "signature": dataset_signature(samples),
            "n_files": int(len(samples)),
            "groups": {g: int(counts.get(g, 0)) for g in GROUPS},
            "n_analysed": int(len(inc)),
            "analysed_groups": {k: int(v) for k, v in inc["group"].value_counts().items()},
            "n_patients": int(inc["patient"].nunique()),
            "n_without_patient_id": int((~cohort["has_patient_id"]).sum()),
            "n_excluded_qc": int((cohort["excluded"] & ~cohort["exclusion_reason"].str.startswith("duplicate")).sum()),
            "n_excluded_duplicate": int(cohort["exclusion_reason"].str.startswith("duplicate").sum()),
            "n_genes_protein_coding": int(tpm.shape[1]),
            "value": f"log2({cfg.value_column} + 1)",
            "files": {sid: {"group": cohort.at[sid, "group"], "sha256": sha[sid]} for sid in cohort.index},
        },
        "flow": flow,
        "characteristics": qc_mod.cohort_characteristics(cohort, GROUPS),
        "excluded": [{"id": sid, "group": r["group"], "patient": str(r["patient"]), "reason": r["exclusion_reason"]}
                     for sid, r in excluded.iterrows()],
        "qc": [{"id": sid, "group": r["group"], "patient": str(r["patient"]), "plate": str(r["plate"]),
                "assigned_reads_M": round(r["assigned_reads"] / 1e6, 2),
                "assigned_fraction": round(r["assigned_fraction"], 4),
                "unmapped_fraction": round(r["unmapped_fraction"], 4),
                "median_correlation": round(r["median_correlation"], 4),
                "correlation_z": round(r["correlation_z"], 2),
                "genes_detected": int(r["genes_detected"]),
                "included": bool(r["included"]), "reason": r["exclusion_reason"] or r["qc_flags"]}
               for sid, r in cohort.iterrows()],
        "qc_thresholds": {"min_assigned_reads_M": cfg.min_assigned_reads / 1e6,
                          "min_assigned_fraction": cfg.min_assigned_fraction,
                          "min_corr_robust_z": cfg.min_corr_robust_z},
        "batch": batch,
        "tasks": tasks_out,
        "de": de_out,
        "timings": timings,
    }
    results["checklist"] = checklist(results)
    results = _clean(results)
    if write:
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        RESULTS_FILE.write_text(json.dumps(results, default=_json_default))
        REPORT_FILE.write_text(render_markdown(results))
        log(f"Wrote {RESULTS_FILE.relative_to(ROOT)} and {REPORT_FILE.relative_to(ROOT)}")
    n_fail = sum(c["status"] == "fail" for c in results["checklist"])
    if n_fail:
        log(f"Standards checklist: {n_fail} item(s) failed. See the report's 'Key limitations'.", "warn")
    done("report", t)
    results["timings"]["total"] = round(time.perf_counter() - t_start, 2)
    return PipelineResult(results, log_expr, cohort, names)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--quick", action="store_true", help="fast development settings (not for reporting)")
    ap.add_argument("--no-cache", action="store_true", help="re-read files and recompute every stage")
    ap.add_argument("--no-qc-exclude", action="store_true", help="sensitivity analysis: flag QC failures but keep them")
    ap.add_argument("--repeats", type=int, help="override repeated-CV count")
    ap.add_argument("--permutations", type=int, help="override permutation count")
    args = ap.parse_args()

    cfg = quick_config() if args.quick else DEFAULT
    if args.no_qc_exclude:
        cfg = replace(cfg, qc_exclude=False)
    if args.repeats:
        cfg = replace(cfg, repeats=args.repeats)
    if args.permutations is not None:
        cfg = replace(cfg, n_permutations=args.permutations)

    def emit(event, **payload):
        if event == "progress":
            if payload["stage"] == "load":
                if payload["done"] % 50 == 0 or payload["done"] == payload["total"]:
                    print(f"   loaded {payload['done']}/{payload['total']}")
            elif "permutation" not in payload["message"] or payload["done"] % 25 == 0:
                print(f"   {payload['message']}")
        else:
            print_emit(event, **payload)

    res = run_pipeline(emit=emit, use_cache=not args.no_cache, cfg=cfg)
    print()
    for key, t in res.results["tasks"].items():
        if t.get("skipped"):
            print(f"{key:<22} skipped: {t['reason']}")
            continue
        m, ci = t["metrics"], t["ci95"]
        print(f"{key:<22} AUROC {m['auroc']:.3f} [{ci['auroc'][0]:.3f}–{ci['auroc'][1]:.3f}]  "
              f"sens {m['sensitivity']:.2f}  spec {m['specificity']:.2f}  perm p={t['permutation']['p_value']}")
    print("\nChecklist:")
    for c in res.results["checklist"]:
        print(f"  [{c['status']:>4}] {c['item']}")
    print(f"\nReport: {REPORT_FILE.relative_to(ROOT)} · done in {res.results['timings']['total']}s")


if __name__ == "__main__":
    main()
