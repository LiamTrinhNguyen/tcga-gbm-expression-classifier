"""Standards checklist and Markdown report.

Sections follow TRIPOD+AI (Collins et al., BMJ 2024) for prediction-model studies,
with REMARK-style items for tumor-marker work: source of data, participants and
flow, outcome, predictors, sample size, missing data, analysis, performance with
uncertainty, calibration, limitations and reproducibility.
"""

from __future__ import annotations

import json

from . import PROJECT_EXPANSION, PROJECT_NAME, PROJECT_TITLE


def checklist(r: dict) -> list[dict]:
    """status: ok | warn | fail. Each item names the standard it comes from."""
    cfg, ds = r["config"], r["dataset"]
    items = []

    def add(item, status, detail, ref):
        items.append({"item": item, "status": status, "detail": detail, "ref": ref})

    add("Data source and eligibility documented",
        "ok", f"TCGA-GBM, GDC STAR gene counts; {ds['n_files']} files, folder = sample type checked against GDC.",
        "TRIPOD+AI 5a, 6a")
    add("Patient identifiers available",
        "ok" if ds["n_without_patient_id"] == 0 else "fail",
        "All files mapped to a TCGA patient." if ds["n_without_patient_id"] == 0 else
        f"{ds['n_without_patient_id']} files lack a patient ID: run `python -m gbm.metadata`.",
        "TRIPOD+AI 8, 13")
    add("Pre-specified sample QC, exclusions reported",
        "ok", f"{ds['n_excluded_qc']} excluded by QC, {ds['n_excluded_duplicate']} duplicates removed (see flow).",
        "TRIPOD+AI 20a")
    add("Validation split by patient (no patient in train and test)",
        "ok" if ds["n_without_patient_id"] == 0 else "fail",
        "StratifiedGroupKFold on patient ID in outer and inner loops.", "TRIPOD+AI 12c")
    add("All preprocessing fitted inside training folds",
        "ok", "Gene filter, variance selection and scaling are Pipeline steps.", "TRIPOD+AI 12c")
    add("Hyperparameters tuned without touching test folds",
        "ok", f"Nested CV, {cfg['inner_folds']}-fold inner loop over C ∈ {cfg['C_grid']}.", "TRIPOD+AI 12e")
    add("Repeated cross-validation",
        "ok" if cfg["repeats"] >= 5 else "warn",
        f"{cfg['repeats']} repeat(s) of {cfg['outer_folds']}-fold outer CV." +
        ("" if cfg["repeats"] >= 5 else " Quick mode: not for reporting."), "TRIPOD+AI 12c")
    add("Performance with 95% confidence intervals",
        "ok" if cfg["n_bootstrap"] >= 1000 else "warn",
        f"Patient-level bootstrap, {cfg['n_bootstrap']} resamples.", "TRIPOD+AI 23a")
    add("Discrimination and calibration both reported",
        "ok", "AUROC, AUPRC, sensitivity/specificity at a pre-set threshold, Brier, calibration slope.",
        "TRIPOD+AI 12g, 23a")
    add("Compared against chance",
        "ok" if cfg["n_permutations"] >= 100 else "warn",
        f"Label-permutation test ({cfg['n_permutations']} permutations).", "Ojala & Garriga 2010")
    add("Class imbalance handled",
        "ok", "class_weight='balanced'; balanced accuracy, MCC and AUPRC reported, not only accuracy.",
        "TRIPOD+AI 12e")

    for key, t in r["tasks"].items():
        if t.get("skipped"):
            add(f"Sample size: {key}", "fail", f"Task skipped: {t['reason']}.", "TRIPOD+AI 10")
            continue
        n_min = min(t["n_positive_patients"], t["n_negative_patients"])
        add(f"Sample size: {key}",
            "ok" if n_min >= cfg["min_minority_for_claims"] else "fail",
            f"Smaller class has {n_min} patients"
            + ("." if n_min >= cfg["min_minority_for_claims"] else
               f" (< {cfg['min_minority_for_claims']}): estimates are very unstable; exploratory only."),
            "TRIPOD+AI 10; Riley et al. BMJ 2020")

    for key, t in r["tasks"].items():
        if t.get("skipped"):
            continue
        slope = t["calibration"]["slope"]
        ok = slope is not None and 0.67 <= slope <= 1.5
        add(f"Calibration: {key}", "ok" if ok else "warn",
            f"Calibration slope {slope} (ideal 1). " + ("" if ok else
            "Probabilities should not be read as risks; recalibrate on external data before use."),
            "TRIPOD+AI 12g; Van Calster et al. 2019")

    for c in r["batch"]["confounding"]:
        if c["factor"] != "plate":
            continue
        status = "fail" if c["fully_separated"] or c["cramers_v"] >= 0.8 else "warn" if c["cramers_v"] >= 0.3 else "ok"
        layout = "; ".join(f"plate {lv}: {n['positive']} pos / {n['negative']} neg" for lv, n in c["counts"].items())
        verdict = ("Classes share no plate. Biology and batch cannot be separated." if c["fully_separated"] else
                   "Classes are almost entirely on different plates. Biology and batch are nearly inseparable."
                   if c["cramers_v"] >= 0.8 else "Partial overlap; check that performance holds within plates.")
        add(f"Batch confounding: {c['task']} vs sequencing plate", status,
            f"Cramér's V {c['cramers_v']} ({layout}). {verdict}", "REMARK 6; Leek et al. 2010")

    de = r["de"]
    add("Differential expression on counts with FDR control",
        "ok" if all(d.get("method", "").startswith("DESeq2") for d in de.values() if not d.get("skipped")) else "warn",
        "; ".join(f"{k}: {d['method']}" for k, d in de.items() if not d.get("skipped")), "Love et al. 2014")
    add("External validation",
        "fail", "Not performed. Needed before any clinical claim: an independent cohort processed separately "
        "(e.g. CGGA for recurrence, GTEx/other normal brain for tumor vs normal).", "TRIPOD+AI 12a, 27")
    add("Reproducibility: seed, package versions, input checksums",
        "ok", f"Seed {cfg['seed']}; versions and per-file SHA-256 stored in results.json.", "TRIPOD+AI 18")
    return items


def _fmt_ci(t: dict, k: str, d: int = 3) -> str:
    v, ci = t["metrics"].get(k), t["ci95"].get(k)
    if v is None or ci is None or ci[0] is None:
        return "n/a"
    return f"{v:.{d}f} ({ci[0]:.{d}f}–{ci[1]:.{d}f})"


def render_markdown(r: dict) -> str:
    cfg, ds = r["config"], r["dataset"]
    L = []
    w = L.append
    w(f"# {PROJECT_NAME}: analysis report")
    w("")
    w(f"**{PROJECT_TITLE}**")
    w("")
    w(f"*{PROJECT_NAME}: {PROJECT_EXPANSION}*")
    w("")
    w(f"Pipeline v{r['environment']['pipeline_version']} · generated {r['generated_at']} · data signature `{ds['signature']}` · config `{r['config_digest']}`"
      + (" · **QUICK MODE, NOT FOR REPORTING**" if cfg["quick"] else ""))
    w("")
    w("> Research use only. These are internal cross-validation results on one public cohort, "
      "with no external validation. Not a diagnostic device.")
    w("")
    fails = [c for c in r["checklist"] if c["status"] == "fail"]
    if fails:
        w("## Key limitations")
        w("")
        for c in fails:
            w(f"- **{c['item']}**: {c['detail']}")
        w("")

    w("## 1. Data and participants")
    w("")
    w("Source: The Cancer Genome Atlas glioblastoma (TCGA-GBM), GDC harmonised RNA-seq "
      "(STAR, GENCODE v36). Unit of analysis: one sample; validation grouped by patient.")
    w("")
    w("| Flow | Samples | Patients |")
    w("|---|---:|---:|")
    for s in r["flow"]:
        w(f"| {s['step']} | {s['n']} | {s['patients']} |")
    w("")
    if r["excluded"]:
        w("Excluded samples:")
        w("")
        w("| Sample | Group | Patient | Reason |")
        w("|---|---|---|---|")
        for e in r["excluded"]:
            w(f"| {e['id'][:8]} | {e['group']} | {e['patient']} | {e['reason']} |")
        w("")
    w("| Group | Samples | Patients | Age, median [IQR] | Sex (F/M/unknown) | Plates |")
    w("|---|---:|---:|---|---|---|")
    for c in r["characteristics"]:
        age = f"{c['age_median']} [{c['age_iqr'][0]}–{c['age_iqr'][1]}]" if c["age_median"] is not None else "not recorded"
        sx = c["sex"]
        w(f"| {c['group']} | {c['samples']} | {c['patients']} | {age} | {sx.get('female', 0)}/{sx.get('male', 0)}/"
          f"{sx.get('unknown', 0)} | {', '.join(c['plates'])} |")
    w("")

    w("## 2. Outcomes and predictors")
    w("")
    for key, t in r["tasks"].items():
        w(f"- **{key}**: {t['question']} Positive = {', '.join(t['positive'])}; negative = {', '.join(t['negative'])}.")
    w(f"- Predictors: log2(TPM+1) of protein-coding genes. Inside each training fold: genes with "
      f"log2(TPM+1) ≥ {cfg['min_log_expr']} in ≥ {cfg['min_expr_fraction']:.0%} of samples, "
      f"then the {cfg['n_top_genes']} most variable, standardised.")
    w("- Missing data: none in expression; clinical variables describe the cohort only and are not predictors.")
    w("")

    w("## 3. Analysis")
    w("")
    w(f"L2-regularised logistic regression (class-balanced weights). Nested cross-validation: "
      f"outer {cfg['outer_folds']}-fold × {cfg['repeats']} repeats, inner {cfg['inner_folds']}-fold for C ∈ "
      f"{cfg['C_grid']}, both stratified and grouped by patient. Fixed threshold {cfg['threshold']}. 95% CIs from "
      f"a {cfg['n_bootstrap']}-resample patient-level bootstrap of the out-of-fold probabilities (mean over repeats). "
      f"{cfg['n_permutations']}-permutation label test against chance.")
    w("")

    w("## 4. Results")
    w("")
    w("| Task | n (pos/neg) | AUROC | AUPRC | Balanced acc. | Sensitivity | Specificity | Brier | Calib. slope | Permutation p |")
    w("|---|---|---|---|---|---|---|---|---|---|")
    for key, t in r["tasks"].items():
        if t.get("skipped"):
            w(f"| {key} | skipped: {t['reason']} | | | | | | | | |")
            continue
        w(f"| {key} | {t['n_positive']}/{t['n_negative']} | {_fmt_ci(t, 'auroc')} | {_fmt_ci(t, 'auprc')} | "
          f"{_fmt_ci(t, 'balanced_accuracy')} | {_fmt_ci(t, 'sensitivity')} | {_fmt_ci(t, 'specificity')} | "
          f"{_fmt_ci(t, 'brier')} | {t['calibration']['slope']} | {t['permutation']['p_value']} |")
    w("")
    for key, t in r["tasks"].items():
        if t.get("skipped"):
            continue
        genes = ", ".join(f"{g['gene']} ({g['frequency']:.0%})" for g in t["stable_genes"][:10])
        w(f"- {key}, genes most often among the top {cfg['n_stable_genes']} across folds: {genes}")
    w("")
    w("Differential expression:")
    w("")
    for key, d in r["de"].items():
        if d.get("skipped"):
            w(f"- {key}: skipped ({d.get('reason')})")
        else:
            w(f"- {key} ({d['method']}): {d['n_case']} vs {d['n_control']} samples, {d['n_tested']} genes tested, "
              f"{d['n_up']} up / {d['n_down']} down (FDR < {d['fdr']}, |log2FC| ≥ {d['min_abs_lfc']}).")
    w("")

    w("## 5. Batch effects and confounding")
    w("")
    w("| Task | Factor | Cramér's V | Positive-only levels | Negative-only levels | Shared |")
    w("|---|---|---|---|---|---|")
    for c in r["batch"]["confounding"]:
        w(f"| {c['task']} | {c['factor']} | {c['cramers_v']} | {', '.join(c['positive_only_levels']) or '–'} | "
          f"{', '.join(c['negative_only_levels']) or '–'} | {', '.join(c['shared_levels']) or 'none'} |")
    w("")

    w("## 6. Standards checklist")
    w("")
    icon = {"ok": "✅", "warn": "⚠️", "fail": "❌"}
    w("| | Item | Detail | Reference |")
    w("|---|---|---|---|")
    for c in r["checklist"]:
        w(f"| {icon[c['status']]} | {c['item']} | {c['detail']} | {c['ref']} |")
    w("")

    w("## 7. Reproducibility")
    w("")
    w(f"Pipeline version {r['environment']['pipeline_version']} (see CHANGELOG.md); Python {r['environment']['python']}; " + ", ".join(f"{k} {v}" for k, v in r['environment']['packages'].items()))
    w("")
    w("Per-file SHA-256 checksums are in `results.json` → `dataset.files`. Settings:")
    w("")
    w("```json")
    w(json.dumps(cfg, indent=2))
    w("```")
    return "\n".join(L) + "\n"
