# GBM-TRACE

**Transcriptomic Recurrence And Classification Evaluation**

> *Development and internal validation of transcriptome-based classifiers for glioblastoma recurrence and tumor-versus-normal status: a TRIPOD+AI study in TCGA-GBM with batch-confounding assessment*

Repository: `tcga-gbm-expression-classifier` · current version: see [CHANGELOG.md](CHANGELOG.md)

Machine learning on glioblastoma (GBM) bulk RNA-seq from **TCGA**, set up to
follow medical-ML reporting standards:
**TRIPOD+AI** for prediction models and **REMARK** for tumor markers. The
pipeline asks two clinical questions of each sample's gene expression:

| Task | Question |
|---|---|
| `tumor_vs_normal` | Is this brain tissue glioblastoma (primary or recurrent) or normal? |
| `recurrent_vs_primary` | Is this glioblastoma a recurrence rather than the primary tumor? |

It reports discrimination **and** calibration with 95% confidence intervals, a
test against chance, gene stability, DESeq2 differential expression, and a
standards checklist that flags what this data **cannot** support. A web
dashboard runs the pipeline and shows each step live.

> **Research use only.** Internal cross-validation on one public cohort, with no
> external validation. Not a diagnostic device.

![Architecture](docs/architecture.svg)

## Headline results (176 files → 164 samples / 158 patients after QC)

| Task | n (pos/neg) | AUROC (95% CI) | Balanced acc. | Sens / Spec @0.5 | Calib. slope | Permutation p |
|---|---|---|---|---|---|---|
| Tumor vs normal | 160 / 4 | 1.000 (1.000–1.000) | 0.85 (0.82–0.88) | 0.70 / 1.00 | 6.24 | 0.0099 |
| Recurrent vs primary | 13 / 147 | 0.887 (0.78–0.96) | 0.80 (0.66–0.91) | 0.77 / 0.82 | 1.34 | 0.0099 |

The settings are 5 × 5-fold nested CV grouped by patient, a 1,000-draw
patient-level bootstrap and 100 permutations. p = 0.0099 is the smallest
possible value with 100 permutations.

**Read these numbers with the limitations below.** The standards checklist fails four items (two batch-confounding checks, sample size and external validation) and warns on calibration:

1. **Batch confounding (both tasks).** Sequencing plate almost perfectly matches the label:
   - All 13 recurrent tumors are on plate 2005, which holds only 1 primary tumor.
   - All normals are on plate A36H, which holds no tumors.

   A model can score well by recognising the *plate* rather than the biology. No
   statistical correction can separate the two inside this dataset.
2. **Sample size (tumor vs normal).** Only 4 normal patients remain after QC
   (5 before), well under the 10-per-class minimum. The perfect AUROC is not a
   reliable estimate.
3. **No external validation.** That needs an independently processed cohort:
   CGGA or GLASS for recurrence, GTEx brain for normal tissue.
4. **Calibration (tumor vs normal), a checklist warning.** Predicted probabilities are badly
   miscalibrated (slope 6.2). AUROC is perfect, yet only 70% of tumors are called
   tumor at the 0.5 threshold.

What does hold up:
- The predictive genes make biological sense.
  - **Tumor vs normal:** proliferation genes (TOP2A, BIRC5, UBE2C) against neuronal NEUROD6.
  - **Recurrent vs primary:** neuronal genes (PVALB, SLITRK3) plus HMOX1, a stress and inflammation gene. This fits recurrences being post-treatment resections mixed with surrounding brain.
- Both tasks beat chance in a patient-grouped permutation test.

## What changed from the first version, and why

| Step | Before | Now | Standard / reason |
|---|---|---|---|
| Unit of independence | sample | **patient** (TCGA barcode via GDC API) | 7 patients had >1 sample, including 6 primary–recurrent pairs. Sample-level splits leaked patients between train and test |
| Sample QC | none | assigned reads ≥ 10 M, assignment rate ≥ 0.20, expression outliers **within sample type** (robust z < −3.5), one sample per patient × type | GTEx QC. 12 samples excluded, each with a logged reason |
| Feature selection | on the full dataset | inside each training fold (sklearn `Pipeline`) | no information from test folds |
| Hyperparameters | fixed C = 0.05 | nested CV (inner 3-fold, C ∈ {0.001 … 1}) | TRIPOD+AI 12e |
| Validation | single 5-fold CV | 5 repeats × 5-fold, `StratifiedGroupKFold` | lower variance, grouped by patient |
| Task design | one 3-class model | two binary clinical questions | clear outcome definitions; AUROC and calibration per question |
| Metrics | accuracy, per-class P/R | AUROC, AUPRC, balanced acc., sens/spec, PPV/NPV, MCC, Brier, calibration slope, all with **95% patient-bootstrap CIs** | TRIPOD+AI 23a; plain accuracy was inflated by imbalance |
| Chance check | none | 100-permutation test | evidence of real signal |
| Interpretability | coefficients of one fit | gene **selection frequency** across 25 outer folds | biomarker stability |
| Differential expression | Welch t-test on log-TPM | **DESeq2** on raw counts, one sample per patient, apeGLM-shrunken LFC, BH FDR | Love et al. 2014 |
| Batch effects | not checked | PCA association with plate and site; Cramér's V of label × plate; auto-fail when confounded | REMARK; Leek et al. 2010 |
| Reporting | console print | `outputs/report.md` (TRIPOD+AI sections) + checklist in the dashboard | TRIPOD+AI |
| Reproducibility | none | fixed seed, package versions, per-file SHA-256, settings hash, analysis plan | TRIPOD+AI 18 |

Every choice is written down in **[docs/analysis_plan.md](docs/analysis_plan.md)**,
including a log of deviations from the plan.

## Repository layout

| Path | What it is |
|---|---|
| `tcga_gbm.py` | Entry point and orchestrator (`run_pipeline`) plus the CLI |
| `gbm/config.py` | **All** pre-specified settings (`Config`) and task definitions |
| `gbm/data.py` | Find, parse and cache the STAR files: TPM, counts, read QC, SHA-256 |
| `gbm/metadata.py` | Fetch patient, plate, site, age and sex from the public GDC API → `metadata/samples.tsv` |
| `gbm/qc.py` | Sample QC, de-duplication, participant flow, cohort table, batch and confounding checks |
| `gbm/model.py` | Leakage-free pipeline, nested grouped CV, bootstrap CIs, calibration, permutation test |
| `gbm/de.py` | DESeq2 differential expression (Welch fallback if pydeseq2 is missing) |
| `gbm/report.py` | Standards checklist and Markdown report |
| `dashboard/server.py` | Real-time dashboard server (standard library only) |
| `dashboard/index.html` | Dashboard page: plain HTML/JS/SVG, no build step |
| `docs/architecture.svg` | Diagram of the parts and how they connect |
| `docs/analysis_plan.md` | Pre-specified analysis plan |
| `CHANGELOG.md` | Version history: what changed and whether reported numbers changed |
| `metadata/samples.tsv` | Sample → patient / barcode / plate / site / age / sex (small; committed) |
| `tcga_gbm/` | Raw data, one folder per sample type (176 files, ≈700 MB; committed) |
| `outputs/` | `results.json`, `report.md`, `cache/` (generated; not committed) |

## Quick start

```bash
pip install -r requirements.txt

python -m gbm.metadata          # once, or after adding files: patient IDs from GDC
python tcga_gbm.py              # full analysis: ~5–6 min the first time, ~2 s cached
python tcga_gbm.py --quick      # fast development run, marked "not for reporting"
python tcga_gbm.py --no-qc-exclude   # sensitivity analysis: keep QC failures

python dashboard/server.py      # live dashboard at http://localhost:8050
python dashboard/server.py --quick
```

In GitHub Codespaces, forward port 8050 from the **Ports** tab.

Caching: parsed files, model results and DESeq2 results are cached under
`outputs/cache/`. The cache key is the input files' SHA-256 plus the settings
that affect each stage, so changing data or settings recomputes exactly what is
affected. `--no-cache` forces a full recompute.

## The data

| Folder (= label) | Files | Analysed after QC |
|---|---:|---:|
| `Primary Tumor/` | 158 | 147 |
| `Recurrent Tumor/` | 13 | 13 |
| `Solid Tissue Normal/` | 5 | 4 |

The files are GDC *STAR – Counts* (GENCODE v36). Each has 60,660 genes, the
STAR summary rows `N_unmapped`, `N_multimapping`, `N_noFeature` and
`N_ambiguous`, and the columns `unstranded`, `stranded_first`,
`stranded_second`, `tpm_unstranded`, `fpkm_unstranded` and `fpkm_uq_unstranded`.

The data is included in the repository, so a fresh clone can run the pipeline straight away.
It is open-access data from the NCI Genomic Data Commons (TCGA-GBM project); please cite TCGA
and the GDC when you use it. Because of its size, cloning takes longer than usual.

To add more data, download *Gene Expression Quantification / STAR - Counts* files
for TCGA-GBM from the [GDC portal](https://portal.gdc.cancer.gov/). Put each
file in the folder named after its sample type, then re-run
`python -m gbm.metadata`.

## The live dashboard

`python dashboard/server.py [--port 8050] [--host 127.0.0.1] [--watch-interval 3] [--no-autorun] [--quick]`

- **Live:** stages, progress (per file, per CV fold, per permutation) and the log
  stream over Server-Sent Events. QC exclusions and confounding alerts appear as
  they happen.
- **Data watcher:** add, remove or replace a TSV in `tcga_gbm/` and the server
  notices within 3 s. With *Auto-run* on, it re-runs, and cached stages make that fast.
- **Panels:**
  - Key-limitations banner
  - Task switch
  - KPI tiles with 95% CIs
  - Pipeline stages and live log
  - ROC curve
  - Confusion matrix at the pre-set threshold, with a metrics table
  - Calibration plot
  - Permutation null distribution
  - Out-of-fold probability per sample (hover shows patient and plate)
  - Stable-gene chart
  - DESeq2 volcano plot
  - Gene explorer
  - Participant flow and cohort table
  - Sequencing-QC scatter with thresholds
  - PCA
  - Plate × class confounding tables
  - Standards checklist
  - Architecture diagram

| Method | Path | Returns |
|---|---|---|
| GET | `/api/events` | SSE: `snapshot`, `status`, `stage`, `progress`, `log`, `dataset`, `results`, `autorun` |
| GET | `/api/state` | Current status, stages, recent log |
| GET | `/api/results` | Latest `results.json` |
| GET | `/api/report` | Latest `report.md` |
| GET | `/api/gene?q=EGFR` | log2(TPM+1) of one gene for every sample (with QC inclusion flag) |
| POST | `/api/run` | Start a run (`409` if one is running) |
| POST | `/api/autorun` | `{"enabled": true\|false}` |

## Using it from Python

```python
import tcga_gbm
from gbm.config import quick_config

res = tcga_gbm.run_pipeline(cfg=quick_config())   # prints progress by default
t = res.results["tasks"]["recurrent_vs_primary"]
t["metrics"]["auroc"], t["ci95"]["auroc"]
res.results["checklist"]                          # list of {item, status, detail, ref}
res.cohort                                         # per-sample QC table with exclusion reasons
res.gene_values("PVALB")
```

## Next steps toward a credible biomarker

1. **External validation:** freeze the TCGA-trained model and test it unchanged on
   CGGA or GLASS (recurrence) and on GTEx brain or another non-TCGA normal brain (tumor vs normal).
2. **Break the batch confound:** use cohorts where both classes were sequenced on the
   same plates, or paired primary/recurrent samples from one patient processed together.
3. **Tumor purity and cell-type deconvolution** (e.g. ESTIMATE, CIBERSORTx) as covariates. Recurrent
   samples appear to carry more normal brain.
4. **Clinically richer outcomes:** survival, IDH and MGMT status, Verhaak subtypes.
