# NBPEACS R Package

Core statistical modeling, nested cross-validation, performance evaluation, and fixed model scoring functions for:

> **Transcriptomic and methylation profiling to distinguish plaque erosion from rupture and an externally validated qPCR–clinical score: the NBPE-ACS study**  
> ClinicalTrials.gov Identifier: `NCT06763835`

---

## Package Structure

| Path | Description |
| :--- | :--- |
| `DESCRIPTION` | R package metadata and dependencies (`data.table`, `glmnet`, `logistf`, `pROC`) |
| `NAMESPACE` | Exported R functions for nested CV, evaluation metrics, and fixed scoring |
| `LICENSE` | MIT open-source software license |
| `renv.lock` | Frozen R package environment snapshot for exact computational reproducibility |
| `inst/sessionInfo.txt` | Recorded R (`4.6.1`) session environment details |
| `R/nbpe_acs_pipeline.R` | Core functions for repeated stratified nested CV (`seeds = 42, 123, 999, 2024, 31415`), correlation pruning, LASSO–Firth tuning, evaluation metrics, 2,000-bootstrap CIs, and `score_locked_nbpe_acs()` (`MMP8 + NEBL + eGFR`, cutoffs `0.184` and `0.50`, Table S3) |
| `inst/scripts/` | End-to-end analysis workflow scripts (`01_single_omic_rna_nested_cv.R` through `04_qpcr_locking_external_validation_and_stats.R`, orchestrated by `run_all_analyses.R`) covering in-fold `edgeR`/`limma` screening, 200-permutation testing, DeLong/LRT/NRI/IDI, DCA, and external validation |

---

## Fixed qPCR–Clinical Diagnostic Equation (Table S3)

Fitted on the Shanghai discovery cohort (`n = 77`; 26 PE, 51 PR) before external validation qPCR values were read, using pre-angiography 2021 CKD-EPI `eGFR` (`mL/min/1.73 m²`) and SYBR Green qRT-PCR (`-ΔCt = mean ACTB Ct - mean target Ct`):

```text
lp = 5.992297 + 0.073026 * eGFR + 0.832055 * MMP8_q + 1.203341 * NEBL_q
P(Plaque Erosion) = 1 / (1 + exp(-lp))
```

| Term | Input Scale | Training Mean (SD) | Standardized Coef | Raw-Scale Coef | Fallback Median |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `(Intercept)` | Constant | — | `-1.078544` | `5.992297` | — |
| `MMP8_q` | `mean ACTB Ct - mean MMP8 Ct` | `-5.6448 (1.0523)` | `0.875559` | `0.832055` | `-5.7088` |
| `NEBL_q` | `mean ACTB Ct - mean NEBL Ct` | `-6.8460 (0.9114)` | `1.096676` | `1.203341` | `-6.9920` |
| `eGFR` | `mL/min/1.73 m²` (2021 CKD-EPI) | `80.30 (20.23)` | `1.477075` | `0.073026` | `82.58` |

- **Fixed decision cutoffs**:
  - `0.184`: Discovery-derived 90%-sensitivity threshold for prioritizing adjunctive intravascular OCT.
  - `0.500`: Conventional probability threshold.
- **Fallback medians**: Provided strictly for future robustness if external inputs contain non-finite predictor entries; 0/77 discovery and 0/224 external study patients had missing predictor values.

---

## Installation & Quick Example

```r
# Restore the frozen package environment (optional)
renv::restore()

# Load the package locally (from the NBPEACS directory)
devtools::load_all(".")
# Or install from GitHub once public:
# remotes::install_github("colinjava1995/NBPE-ACS-diagnostic-model")

# Compute predicted PE probability for an example patient
score_locked_nbpe_acs(data.frame(
  eGFR = 95,
  MMP8_q = -5.2,
  NEBL_q = -6.4
))
```

---

## Reproducibility & Data Access

- **Random seeds**: Outer CV repeats use `42, 123, 999, 2024, 31415`; label permutations (`B = 200`) and stratified bootstrap resamples (`B = 2000`) are documented in the analysis pipeline.
- **Public sequencing & array deposits**: Discovery RNA-seq and Illumina EPIC (850K) DNA methylation datasets are deposited in NCBI GEO under accessions `GSE286509` and `GSE286016`.
- **De-identified clinical/qPCR data & institution-specific wrappers**: Available from the corresponding authors upon reasonable institutional request (Tongji Hospital & Second Affiliated Hospital of Guangxi Medical University).
