# Reproducibility guide

## Available legacy application

The original script fits Poisson, NB1, NB2 and generalized Poisson regressions and computes Pearson, randomized quantile, double probability integral transform, adjusted quantile, leverage-adjusted Pearson and Anscombe-type residuals.

Required R packages for this script are `glmmTMB`, `dplyr`, `tidyr`, `ggplot2` and `readr`.

From the repository root, run:

```sh
Rscript legacy/auva.R
```

The script uses seed 2026, expects the local input at `data/JD_AUieS_EW_Besch_v1.csv` if provided, and otherwise uses the original online source. It writes tables, figures, fitted objects and session information to `outputs/application_auva/`.

The live data source can change over time. Running the legacy script is not guaranteed to recreate the original data snapshot, and it does not implement the final R2 workflow.

## R2 import checklist

The following items are required before the branch is treated as a complete reproduction archive:

- Exact simulation and sensitivity-analysis scripts, including the shared residual functions.
- Original equidispersion-test workflow and archived results, with Monte Carlo standard errors.
- Revised application scripts, fixed 2024 data snapshot with source attribution and applicable data license, and the parametric bootstrap workflow.
- Numerical summaries and corresponding publication tables and figures.
- Recorded R session information for each actual analysis, including package-version differences.
- A file-by-file output index and integrity checks.

Verify input paths, code identity and result provenance before merging into the default branch. Do not silently substitute older algorithms or label unexecuted reconstructions as the code used for the reported analyses.

Code licensing is not assigned by this guide; existing rights remain unchanged.
