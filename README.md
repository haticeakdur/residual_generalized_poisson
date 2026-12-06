# A Residual Diagnostic Framework for Generalized Poisson Regression Models with an Application to Occupational Accident Counts

R code accompanying the manuscript by Hatice Tül Kübra Akdur. The code implements six GP residual diagnostics (Pearson, RQR, AQR, LAP, Anscombe-type and DPIT), equidispersion tests, simulation studies and an occupational accident application.

## Requirements

R 4.5.1; packages: `glmmTMB`, `TMB`, `Matrix`, `dplyr`, `tidyr`, `purrr`, `readr`, `ggplot2`.

The residual simulations used glmmTMB 1.1.15.2, TMB 1.9.25 and dplyr 1.2.1. The original test simulations and application used glmmTMB 1.1.15, TMB 1.9.23 and dplyr 1.1.4. Use matching package versions when reproducing numerical results.

## Application

Download or clone the repository. From its root, run:

```r
setwd("app")
source("run_app.R")
```

The script reads the included 2024 AUVA data and fits Poisson, NB1, NB2 and GP models. It computes the six residual diagnostics and conducts two fixed-design parametric bootstraps (2,000 attempts each). Outputs are written to `app/outputs/`. Set `MODE <- 'PILOT'` in the script for a small trial run (separate outputs).

Data source and licence: [app/data/README.md](app/data/README.md).

## Simulation

Open a fresh R session with the working directory set to `simulation/`.

```r
source("R2_00_verify_patch.R")
source("R2_01_simulation.R")
source("R2_04_matched_sensitivity.R")
source("R2_05_DPIT_endpoint_sensitivity.R")
source("R2_03_MCSE.R")
```

The first script checks the supplied diagnostic test case. In the simulation script, use `MODE <- 'PILOT'` for a trial or `MODE <- 'FULL'` for all 84 settings with 5,000 replications each. Run both sensitivity scripts only after FULL finishes, using the same software environment. The endpoint analysis checks the original exclusion count and should not be forced to pass if a different environment produces different results. The MCSE script uses the two supplied test/fit summary inputs and requires no refitting.

Results are saved in the respective output folders under `simulation/`. Interrupted runs can resume from their checkpoints if code and settings remain unchanged.

To rerun the equidispersion-test simulations, use the original simulation script in [simulation/legacy/](simulation/legacy/), in a separate session with the corresponding software versions. Its residual results are not the main residual study.

## Tables and figures

After completing the simulations, run the presentation script in `simulation/presentation/`. First, from `simulation/`, run:

```r
source("prepare_presentation.R")
setwd("presentation")
source("R2_06_generate_tables_figures.R")
```

This prepares the required CSV inputs from the completed analyses and generates LaTeX tables and PDF figures in `presentation/R2_tables_figures_R/`. The generator does not refit models. It checks the reported full-run counts; layout may differ from the manuscript.

Please cite the associated manuscript when using the code. The AUVA data licence does not apply to the R code.
