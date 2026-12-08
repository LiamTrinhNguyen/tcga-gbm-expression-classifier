# GBM-TRACE analysis plan (pre-specified)

**Development and internal validation of transcriptome-based classifiers for glioblastoma recurrence and tumor-versus-normal status: a TRIPOD+AI study in TCGA-GBM with batch-confounding assessment**

*GBM-TRACE: Transcriptomic Recurrence And Classification Evaluation*

This plan fixes every analytic choice before results are looked at. The values
live in `gbm/config.py`, and each run records them in `outputs/results.json`
and `outputs/report.md`. Any change after results have been seen must be logged
under "Deviations" with the reason.

Reporting follows **TRIPOD+AI** (Collins et al., *BMJ* 2024;385:e078378) for
prediction models, with items from **REMARK** (McShane et al., 2005) for tumor
markers.

## 1. Objective and intended use

Exploratory research: can bulk tumor RNA-seq tell apart

| Task | Positive | Negative |
|---|---|---|
| `tumor_vs_normal` | Primary + Recurrent Tumor | Solid Tissue Normal |
| `recurrent_vs_primary` | Recurrent Tumor | Primary Tumor |

**Not** intended for clinical decisions. There is no external validation. The
three-class model from earlier versions was dropped: it mixed two different
questions and had a class of only 5 samples.

## 2. Data

- **Source:** TCGA-GBM, GDC harmonised RNA-seq, STAR *augmented gene counts* (GENCODE v36).
- **Unit:** one sample (one file). **Independence unit:** patient (TCGA case barcode, from the GDC API → `metadata/samples.tsv`).
- **Labels:** the folder name, which must match the GDC `sample_type`. Mismatches are excluded.
- **Predictors:** `tpm_unstranded` of the 19,962 protein-coding genes, transformed as log2(TPM + 1).
- **DE input:** `unstranded` raw counts of the same genes.

## 3. Sample quality control (applied before any modelling)

| Rule | Threshold | Rationale |
|---|---|---|
| Reads assigned to genes | ≥ 10 M | GTEx RNA-seq QC |
| Assignment rate (assigned / all reads) | ≥ 0.20 | GTEx-style, from STAR `N_*` rows |
| Expression outlier | median Pearson correlation to samples **of the same type**, robust z ≥ −3.5 | Iglewicz–Hoaglin modified z. Within type, so biology isn't flagged as an outlier. Skipped for types with < 5 samples |
| Duplicates | one sample per patient × sample type, keeping the most assigned reads | avoids counting the same patient twice |

Sensitivity analysis: `python tcga_gbm.py --no-qc-exclude` flags QC failures but keeps them.

## 4. Model

- Pipeline, fitted on training data only:
  1. Gene filter: log2(TPM+1) ≥ 1 in ≥ 20 % of training samples.
  2. The 2,000 most variable of those.
  3. Standardise.
  4. L2 logistic regression, `class_weight="balanced"`, liblinear.
- Hyperparameter: C ∈ {0.001, 0.01, 0.1, 1}, chosen by inner-loop AUROC. On ties, the smaller C (stronger regularisation) wins.
- Decision threshold: 0.5, fixed in advance and not tuned.

## 5. Validation

- **Nested CV:** outer 5-fold (fewer if the minority class has < 5 patients), repeated 5 times with new shuffles, and inner 3-fold. Both loops use `StratifiedGroupKFold` grouped by patient.
- **Headline estimate:** metrics on each sample's out-of-fold probability, averaged over repeats.
- **Uncertainty:** 95 % percentile CIs from 1,000 patient-level (cluster) bootstrap resamples. The SD across repeats is reported too.
- **Chance:** 100-permutation label test, using the same grouped CV and the most often chosen C. p = (1 + #null ≥ observed) / (1 + n).
- **Metrics:**
  - Discrimination: AUROC, AUPRC.
  - At the threshold: balanced accuracy, sensitivity, specificity, PPV, NPV, MCC.
  - Calibration: Brier score, calibration slope, calibration-in-the-large, and a reliability plot in 5 bins.
- **Stability:** for each gene, the share of outer folds in which it is among the top 50 by |coefficient|.
- **Sample-size rule:** if the minority class has fewer than 10 patients, the task is labelled *exploratory only*.

## 6. Differential expression

- Engine: DESeq2 (pydeseq2), design `~condition`, Wald test, Benjamini–Hochberg FDR, apeGLM-shrunken log2 fold changes.
- One sample per patient within each comparison. If a patient has both a primary and a recurrent sample, only the recurrent one is used.
- Low-count filter: count ≥ 10 in at least as many samples as the smaller group.
- Significance: FDR < 0.05 and |log2FC| ≥ 1.

## 7. Batch and confounding checks

- PCA (top 2,000 variable genes): Kruskal–Wallis test of PC1–PC3 against sample type, sequencing plate and tissue source site.
- For each task: Cramér's V between label and plate (and site), and whether any plate holds both classes.
- Rule: if the classes share no plate, or V ≥ 0.8, the task **fails** the confounding check. The report must then state that its performance may reflect batch rather than biology.

## 8. Known limitations of this cohort (found by the checks above)

- All 13 recurrent tumors are on plate 2005, which holds only 1 primary tumor. All normals are on plate A36H. Biology and batch are nearly or fully confounded, and **no statistical correction can separate them** inside this dataset. ComBat-style correction would remove the signal along with the batch.
- Only 5 normals (4 after QC), from autopsy or epilepsy-surgery tissue rather than matched tumor-adjacent brain.
- Recurrent tumors are post-treatment resections. Differences may reflect therapy effects and the amount of normal brain in the sample.

## 9. What would make a claim credible

1. **External validation** on cohorts processed independently:
   - CGGA, or GLASS paired primary/recurrent samples, for recurrence.
   - GTEx brain, or other non-TCGA normal brain, for tumor vs normal.
2. A design where both classes appear on the same plates.
3. Locking the model trained on TCGA and testing it unchanged on that external data.

## Deviations

| Date | Change | Reason |
|---|---|---|
| 2026-12-08 | Expression-outlier QC moved from cohort-wide to within sample type | The cohort-wide version excluded every normal sample for being biologically different. Found in the first development run, before any results were interpreted. |
