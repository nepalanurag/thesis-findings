# Thesis findings: permutation-assisted group lasso, validated on TCGA-BRCA

[![R CMD check](https://github.com/nepalanurag/thesis-findings/actions/workflows/r-cmd-check.yml/badge.svg)](https://github.com/nepalanurag/thesis-findings/actions/workflows/r-cmd-check.yml)

This repo presents my M.S. thesis, "Integrative Feature Selection for Multi-Modal Data via Permutation-Assisted Group Lasso" (Anurag Nepal, San Francisco State University, May 2026), plus the real-data validation and stability studies I ran after defending. The paper is "Stable Multi-Omic Feature Selection via Permutation-Assisted Group Lasso" (Nepal and He).

## Live demo

The site is live: https://anurag-thesis.vercel.app/

## What the thesis is about

When each patient is measured on thousands of gene expression and methylation features, which small set of features actually matters? The thesis proposes a group lasso with a decoy mechanism: for every feature, add a row-permuted copy of it as a "control." A feature has to beat its own permuted decoys, repeatedly across permutations, to get selected. Early fusion stacks modalities into one joint model; late fusion selects within each modality. Adaptive penalty weights shrink for groups with strong univariate signal.

## Key results (paper v8 numbers)

- **Simulation (18 scenarios, 50 runs each):** late fusion leads on average F1 (LF-Adap 0.71, EF-Adap 0.65) and sensitivity (LF-Adap 0.67); early fusion leads on measured false discovery (EF-Adap 0.06, LF-Adap 0.18). LASSO trails at F1 0.20. The false discovery figures are measured simulation metrics, not a claimed rate: the decoy rule is a heuristic for choosing lambda, and no false discovery rate is claimed.
- **TCGA-BRCA, ER status by IHC (RNA-seq + methylation, n=737, 5 fresh splits per arm):** the stabilized early-fusion adaptive model (EF-Adap S3) selects 120.8 features on average with held-out AUC 0.948 (SD 0.008), selection stability Jaccard 0.707 (up from 0.229), recovers ESR1/PGR/FOXA1/GATA3 in all 5 splits, and is enriched for the PAM50 and Oncotype DX signatures in all 5 splits.
- **Head-to-head vs baselines:** adaptive arms beat plain LASSO (AUC 0.931, Jaccard 0.201, misses most controls) and standard non-adaptive group lasso (EF-Std: AUC 0.899 from its single non-empty split, Jaccard 0.600 inflated by empty-set agreement, selects nothing biologically meaningful, all controls missed).
- **Honest failure reported:** late-fusion adaptive S3 gained stability (Jaccard 0.629) but recovers none of the four positive controls in any split. Stability alone must not pick the winner.
- **A real bug found and fixed:** the thesis's SKAT-based adaptive weights were invalid for continuous expression data (SKAT is a rare-variant test for genotype counts; it silently returned p=1). Replaced with univariate Wald-z weights plus a decoy-rate heuristic for choosing lambda (cut where the empirical decoy rate crosses 0.10). The decoy rule is a heuristic, not a guarantee, and no false discovery rate is claimed. See REPORT.md.

## The R package: permgrouplasso

The method ships as an R package in `permgrouplasso/`, companion software for the paper. It implements correlation-based grouping, Wald-z adaptive weights, permutation-decoy selection, and the three-stage stabilization (consensus groups, shrunk weights, stability selection), plus signature enrichment and Jaccard stability metrics.

Install from GitHub:

```r
# install.packages("remotes")
remotes::install_github("nepalanurag/thesis-findings", subdir = "permgrouplasso")
```

- **Tests:** 33 `testthat` tests in `permgrouplasso/tests/testthat/`, run by `R CMD check`.
- **Vignette:** `vignette("introduction", package = "permgrouplasso")` — a worked synthetic example.
- **CI:** R CMD check runs on every push and pull request (badge above); see `.github/workflows/r-cmd-check.yml`. Full details in `permgrouplasso/README.md`.

## Reproduce

**Simulation.** `code/main.r` is the self-contained simulation engine behind
the simulation numbers above. It builds multi-group feature sets with causal
features, correlated decoys, and noise, draws a binary outcome from a logistic
model, and runs the permutation-assisted group lasso against the row-permuted
decoys. Needs R (>= 4.3) with tidyverse, glmnet, grpreg, pROC, SKAT, Matrix,
doParallel, and foreach. The main loop is the slow part and uses all but one
CPU core:

```bash
Rscript code/main.r
```

**TCGA-BRCA validation.** The exact scripts behind every table in REPORT.md
are frozen in `code/frozen_tcga/`, with a table-by-table manifest in
`code/frozen_tcga/MANIFEST.md`. `REPRODUCE.md` at the repo root documents the
environment (R >= 4.3, CRAN + Bioconductor packages), how to download the raw
TCGA files from cBioPortal (~410 MB, not committed), and the expected
directory layout. `code/README.md` explains what each analysis script and
notebook does; the thesis-era scripts are marked archival and kept for
provenance, not for new work.

## The site

`site/` is a hand-built static website (plain HTML/CSS, Plotly from CDN, no build step): key findings, background, methods, and an interactive TCGA-BRCA results page with the prediction-vs-reproducibility bubble plot and the 5-arm benchmark charts. Open `site/index.html` in a browser, or deploy `site/` to any static host (it is deployed on Vercel as anurag-thesis).

## What is where

- `permgrouplasso/` - the R package: the method, with `testthat` tests and a vignette
- `site/` - the static website source
- `REPORT.md` - the longer methods note: design, pipeline, the SKAT correction, full result tables, references
- `code/` - the simulation engine (`main.r`) that produced the simulation results, with its own readme
