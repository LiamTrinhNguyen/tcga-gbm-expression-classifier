# Changelog: GBM-TRACE

All notable changes to this project are recorded here.

- Format: [Keep a Changelog](https://keepachangelog.com/en/1.1.0/)
- Versioning: [Semantic Versioning](https://semver.org/)
  - **MAJOR**: results are no longer comparable (new tasks, outcome definitions or cohort rules)
  - **MINOR**: new analysis, output or dashboard feature
  - **PATCH**: fixes that don't change reported numbers

The version is in `gbm/__init__.py`. Every run writes it to `results.json` and
`report.md`, so any result can be traced back to the code that produced it.
Each entry also says whether **reported numbers changed**, because research
results must be traceable to a code version.

## [Unreleased]

### Changed
- Raw data in `tcga_gbm/` (176 open-access TCGA-GBM STAR count files, ≈700 MB) is now committed, so the repository runs without a separate download. Previously excluded by `.gitignore`.
- Project named **GBM-TRACE** (Transcriptomic Recurrence And Classification Evaluation), with a TRIPOD+AI-style formal title. Applied to the README, analysis plan, report header, dashboard, server and architecture diagram. The repository (`MLProject`) and Python package (`gbm`) keep their names, so links and imports still work.

### Results impact
- None. Naming and repository contents only.

## [0.2.0] - 2026-12-08

Rebuilt the pipeline to follow medical-ML reporting standards (TRIPOD+AI, REMARK).
**Reported numbers changed and are not comparable with 0.1.0.**

### Added
- `gbm/` package:
  - `config.py`: pre-specified settings
  - `data.py`: loading, read QC and SHA-256 checksums
  - `metadata.py`: GDC patient metadata
  - `qc.py`: cohort, QC and batch checks
  - `model.py`: nested CV
  - `de.py`: DESeq2
  - `report.py`: checklist and report
- `metadata/samples.tsv`: patient, barcode, plate, tissue site, age and sex for each file, from the public GDC API (`python -m gbm.metadata`).
- Pre-specified sample QC, with every exclusion logged and its reason:
  - at least 10 M reads assigned to genes
  - assignment rate of at least 0.20
  - expression outliers detected within each sample type
  - one sample per patient × sample type
- Two binary tasks, `tumor_vs_normal` and `recurrent_vs_primary`, each with nested cross-validation grouped by patient (5 × 5-fold outer, 3-fold inner).
- Performance reporting:
  - 95% confidence intervals from a patient-level bootstrap
  - calibration: Brier score, slope, calibration-in-the-large, reliability bins
  - permutation test against chance
  - gene selection-frequency (stability) across folds
- Batch and confounding check: PCA association with plate and tissue site, and Cramér's V between each label and plate.
- DESeq2 differential expression on raw counts, one sample per patient, with apeGLM-shrunken fold changes.
- `outputs/report.md`, structured by TRIPOD+AI with key limitations first, plus a pass/caution/fail standards checklist.
- `docs/analysis_plan.md`: pre-specified analysis plan with a deviations log.
- Stage caching keyed on input checksums plus the settings each stage depends on.
- CLI flags `--quick`, `--no-qc-exclude`, `--repeats` and `--permutations`.
- Dashboard: task switch, KPIs with CIs, ROC, calibration, permutation null distribution, out-of-fold probabilities, stable genes, QC scatter, participant flow, plate × class tables, checklist, and the `GET /api/report` endpoint.
- Server `--quick` flag; `pydeseq2` added to `requirements.txt`.

### Changed
- Unit of independence changed from sample to **patient**.
- Gene filtering, variance selection and scaling now happen inside each training fold, not on the full data.
- The regularisation setting C is now tuned by nested CV; it was fixed at 0.05.
- The headline metric is now AUROC with a 95% CI, not plain accuracy.
- The 3-class model is replaced by two binary clinical questions.
- `docs/architecture.svg` redrawn for the 8-stage pipeline; README rewritten.

### Removed
- The single-fit coefficient ranking, replaced by cross-fold gene stability.
- The Welch t-test on log-TPM as the main DE method. It is kept only as a fallback when pydeseq2 is missing.

### Fixed
- **Patient leakage.** 7 patients have more than one sample, including 6 primary/recurrent pairs, and they could land in both training and test folds.
- **Feature-selection leakage.** Genes were chosen using the test samples.

### Results impact
| Metric | 0.1.0 | 0.2.0 |
|---|---|---|
| Samples analysed | 176 | 164 (158 patients) |
| Recurrent vs primary | recall 0.23 (3-class model) | AUROC 0.887 (0.78–0.96), sens 0.77 / spec 0.82 |
| Tumor vs normal | recall 1.00 for normal (3-class model) | AUROC 1.000, sens 0.70 / spec 1.00, calibration slope 6.2 |
| Standards checklist | – | 4 fail (plate confounding ×2, normal sample size, no external validation), 1 caution (calibration) |

### Development deviations
- Expression-outlier QC was first applied across the whole cohort, which excluded every normal sample. It was moved to within sample type before any results were interpreted (logged in `docs/analysis_plan.md`).

## [0.1.0] - 2026-12-08

First working version.

### Added
- `tcga_gbm.py`: loads all GDC STAR files, builds a log2(TPM+1) matrix of protein-coding genes, and runs PCA, a 3-class logistic-regression classifier (5-fold CV) and a Welch t-test DE. Writes `outputs/results.json`.
- `dashboard/`: real-time dashboard. Standard-library HTTP server with Server-Sent Events, a data-folder watcher with auto-run, and an HTML/SVG page.
- `docs/architecture.svg`, `README.md`, `requirements.txt` and `.gitignore` (raw data and outputs not committed).

### Fixed
- The original `tcga_gbm.py` stub: incomplete `for` loop, non-existent `pd.read_tsv`, and a path to a file that doesn't exist.

### Known issues (fixed in 0.2.0)
- Cross-validation split by sample, not patient.
- Gene selection used the full dataset.
- No QC, confidence intervals, calibration or batch check.

[Unreleased]: https://github.com/LiamTrinhNguyen/MLProject/compare/v0.2.0...HEAD
[0.2.0]: https://github.com/LiamTrinhNguyen/MLProject/compare/v0.1.0...v0.2.0
[0.1.0]: https://github.com/LiamTrinhNguyen/MLProject/releases/tag/v0.1.0
