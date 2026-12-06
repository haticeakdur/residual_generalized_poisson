# Run from simulation/ after FULL, matched and endpoint analyses and the original test run.
# Only copies generated summaries, without changing any results.
stopifnot(file.exists("R2_01_simulation.R"))
dest <- file.path("presentation", "data")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
groups <- list(
  R2_simulation_outputs_v2 = c("resid_summary_R2.csv", "Table_S3_corrected.csv",
    "Table_S4_corrected.csv", "high_leverage_RQR_AQR.csv", "outlier_detection_R2.csv",
    "fit_summary_R2.csv"),
  R2_matched_sensitivity_outputs = c("matched_comparison_global.csv", "matched_comparison_all_groups.csv"),
  R2_endpoint_sensitivity_outputs = c("endpoint_counts.csv", "DPIT_endpoint_sensitivity_global.csv",
    "DPIT_endpoint_sensitivity_pooled.csv"),
  ASMBI_revision_glmmTMB_outputs = "leverage_summary.csv"
)
files <- c("test_summary.csv", "fit_summary.csv", unlist(lapply(names(groups), function(d)
  file.path(d, groups[[d]])), use.names = FALSE))
missing <- files[!file.exists(files)]
if(length(missing)) stop("Missing generated inputs: ", paste(missing, collapse = ", "),
  ". Run the corresponding simulation scripts from simulation/ first.")
stopifnot(all(file.copy(files, dest, overwrite = TRUE)))
cat("Presentation inputs prepared in ", dest, "\n", sep = "")
