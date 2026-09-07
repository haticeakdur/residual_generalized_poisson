#!/usr/bin/env Rscript

# ==============================================================================
# ASMBI Application: Austrian Occupational Accident Data
# ------------------------------------------------------------------------------
# This script reproduces the application analysis for the manuscript:
# "A Residual Diagnostic Framework for Generalized Poisson Regression Models
# with an Application to Occupational Accident Counts".
#
# Main tasks
#   1. Download/read the Austrian occupational accident data.
#   2. Prepare OENACE sector groups and an exposure offset.
#   3. Fit Poisson, NB1, NB2, and generalized Poisson regression models.
#   4. Compare model fit using AIC, BIC, log-likelihood, and likelihood-ratio
#      comparisons with appropriate boundary adjustment for NB models.
#   5. Compute residual diagnostics for the generalized Poisson model:
#        - Pearson residuals
#        - Dunn--Smyth randomized quantile residuals (RQR)
#        - Double probability integral transform residuals (DPIT; Yang, 2024)
#        - Adjusted quantile residuals (AQR)
#        - Leverage-adjusted Pearson residuals (LAP)
#        - Anscombe-type residuals without a continuity correction
#   6. Export CSV tables, LaTeX tables, PDF figures, and an RDS object.
#
# Reproducibility notes
#   - The generalized Poisson model is fitted with glmmTMB::genpois().
#   - In glmmTMB, sigma(fit) is the dispersion multiplier phi^2.
#   - The Joe--Zhu / Consul--Famoye parameters used for probability evaluation
#     are obtained by alpha = 1 - 1 / phi, lambda1_i = mu_i(1 - alpha),
#     and lambda2 = alpha.
#   - The DPIT residual calculation is implemented here for this fitted
#     generalized Poisson model; it is intended as an external diagnostic
#     benchmark and is not part of glmmTMB.
# ============================================================================== 

# ------------------------------------------------------------------------------
# 0. User settings
# ------------------------------------------------------------------------------

SEED <- 2026

DATA_URL <- "https://opendata-files.sozialversicherung.at/arbeitsunfaelle/JD_AUieS_EW_Besch_v1.csv?q=now"
LOCAL_DATA_FILE <- file.path("data", "JD_AUieS_EW_Besch_v1.csv")

OUTPUT_DIR <- file.path("outputs", "application_auva")
FIGURE_DIR <- file.path(OUTPUT_DIR, "figures")
TABLE_DIR  <- file.path(OUTPUT_DIR, "tables")
LATEX_DIR  <- file.path(OUTPUT_DIR, "latex")

COMPUTE_DPIT <- TRUE
TOP_N <- 15
RARE_GROUP_MIN_N <- 3

options(scipen = 10, digits = 5)
set.seed(SEED)

# ------------------------------------------------------------------------------
# 1. Packages
# ------------------------------------------------------------------------------

required_packages <- c("glmmTMB", "dplyr", "tidyr", "ggplot2", "readr")
missing_packages <- required_packages[!vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)]

if (length(missing_packages) > 0) {
  stop(
    "Please install the following required packages before running this script: ",
    paste(missing_packages, collapse = ", "),
    call. = FALSE
  )
}

suppressPackageStartupMessages({
  library(glmmTMB)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

for (dir_path in c(FIGURE_DIR, TABLE_DIR, LATEX_DIR)) {
  dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

message("R version: ", R.version.string)
message("glmmTMB version: ", as.character(packageVersion("glmmTMB")))

# ------------------------------------------------------------------------------
# 2. General helper functions
# ------------------------------------------------------------------------------

clip_probability <- function(p, eps = 1e-10) {
  pmin(pmax(p, eps), 1 - eps)
}

format_number <- function(x, digits = 3) {
  ifelse(is.na(x), "", formatC(as.numeric(x), digits = digits, format = "f"))
}

format_p_value <- function(p, digits = 3) {
  ifelse(
    is.na(p),
    "",
    ifelse(p < 0.001, "<0.001", formatC(p, digits = digits, format = "f"))
  )
}

escape_latex_text <- function(x) {
  x <- as.character(x)
  x <- gsub("\\\\", "\\\\textbackslash{}", x)
  x <- gsub("_", "\\\\_", x, fixed = TRUE)
  x <- gsub("&", "\\\\&", x, fixed = TRUE)
  x <- gsub("%", "\\\\%", x, fixed = TRUE)
  x <- gsub("#", "\\\\#", x, fixed = TRUE)
  x
}

write_latex_table <- function(df, file, caption, label, align = NULL, longtable = FALSE) {
  if (is.null(align)) {
    align <- paste(rep("l", ncol(df)), collapse = "")
  }

  header <- paste(escape_latex_text(names(df)), collapse = " & ")
  rows <- apply(df, 1, function(z) paste(escape_latex_text(z), collapse = " & "))

  if (longtable) {
    table_lines <- c(
      "\\begingroup",
      "\\small",
      paste0("\\begin{longtable}{", align, "}"),
      paste0("\\caption{", caption, "}\\label{", label, "}\\\\"),
      "\\toprule",
      paste0(header, " \\\\"),
      "\\midrule",
      "\\endfirsthead",
      "\\toprule",
      paste0(header, " \\\\"),
      "\\midrule",
      "\\endhead",
      paste0(rows, " \\\\"),
      "\\bottomrule",
      "\\end{longtable}",
      "\\endgroup"
    )
  } else {
    table_lines <- c(
      "\\begin{table}[ht]",
      "\\centering",
      "\\small",
      paste0("\\caption{", caption, "}"),
      paste0("\\label{", label, "}"),
      paste0("\\begin{tabular}{", align, "}"),
      "\\toprule",
      paste0(header, " \\\\"),
      "\\midrule",
      paste0(rows, " \\\\"),
      "\\bottomrule",
      "\\end{tabular}",
      "\\end{table}"
    )
  }

  writeLines(table_lines, file)
}

is_successful_fit <- function(fit) {
  if (is.null(fit)) return(FALSE)

  converged <- tryCatch(isTRUE(fit$fit$convergence == 0), error = function(e) FALSE)
  positive_definite_hessian <- tryCatch(isTRUE(fit$sdr$pdHess), error = function(e) TRUE)

  converged && positive_definite_hessian
}

pearson_dispersion <- function(model) {
  pearson_residuals <- residuals(model, type = "pearson")
  sum(pearson_residuals^2, na.rm = TRUE) / df.residual(model)
}

# Boundary-adjusted likelihood-ratio p-value for Poisson versus NB models.
# Under the Poisson null, the NB dispersion parameter is on the boundary.
boundary_lrt_p_value <- function(lr_statistic) {
  ifelse(
    is.finite(lr_statistic) & lr_statistic > 0,
    0.5 * pchisq(lr_statistic, df = 1, lower.tail = FALSE),
    1
  )
}

compare_with_poisson <- function(poisson_fit, alternative_fit, alternative_name,
                                 reference = c("chisq", "boundary_mixture")) {
  reference <- match.arg(reference)

  lr_statistic <- 2 * (as.numeric(logLik(alternative_fit)) - as.numeric(logLik(poisson_fit)))
  lr_statistic <- max(lr_statistic, 0)
  df_difference <- attr(logLik(alternative_fit), "df") - attr(logLik(poisson_fit), "df")

  p_value <- if (reference == "boundary_mixture") {
    boundary_lrt_p_value(lr_statistic)
  } else {
    pchisq(lr_statistic, df = df_difference, lower.tail = FALSE)
  }

  data.frame(
    Alternative = alternative_name,
    LR = lr_statistic,
    df = df_difference,
    Reference = ifelse(reference == "boundary_mixture", "0.5 chi0^2 + 0.5 chi1^2", "chi-square"),
    p_value = p_value
  )
}

# ------------------------------------------------------------------------------
# 3. Read and prepare the application data
# ------------------------------------------------------------------------------

read_auva_data <- function(local_file = LOCAL_DATA_FILE, data_url = DATA_URL) {
  if (file.exists(local_file)) {
    message("Reading data from local file: ", local_file)
    data_file <- local_file
  } else {
    message("Local data file not found. Reading data from URL.")
    data_file <- data_url
  }

  read_delim(
    file = data_file,
    delim = ";",
    locale = locale(encoding = "UTF-8"),
    show_col_types = FALSE
  )
}

auva_raw <- read_auva_data()

required_variables <- c("Jahr", "OENACE", "AnzahlArbeitsunfaelle", "AnzahlBeschaeftigte")
missing_variables <- setdiff(required_variables, names(auva_raw))

if (length(missing_variables) > 0) {
  stop("Missing required variables: ", paste(missing_variables, collapse = ", "), call. = FALSE)
}

auva_clean <- auva_raw %>%
  filter(AnzahlBeschaeftigte > 0) %>%
  mutate(
    OENACE = as.character(OENACE),
    OENACE_section = factor(substr(OENACE, 1, 1)),
    log_emp = log(AnzahlBeschaeftigte),
    accident_rate_1000 = 1000 * AnzahlArbeitsunfaelle / AnzahlBeschaeftigte
  )

section_counts <- table(auva_clean$OENACE_section)
rare_sections <- names(section_counts[section_counts < RARE_GROUP_MIN_N])

auva_app <- auva_clean %>%
  mutate(
    OENACE_group = ifelse(OENACE_section %in% rare_sections, "Other", as.character(OENACE_section)),
    OENACE_group = factor(OENACE_group)
  ) %>%
  droplevels()

n_original <- nrow(auva_raw)
n_after_exposure_filter <- nrow(auva_clean)
n_application <- nrow(auva_app)
n_oenace_groups <- nlevels(auva_app$OENACE_group)
n_dummy_variables <- n_oenace_groups - 1L

message("Original rows: ", n_original)
message("Rows after excluding zero exposure: ", n_after_exposure_filter)
message("Rows used in application: ", n_application)
message("OENACE groups in fitted model: ", n_oenace_groups)
message("Dummy variables for OENACE_group: ", n_dummy_variables)
message("Rare sections combined into Other: ", paste(rare_sections, collapse = ", "))

application_data_summary <- data.frame(
  Quantity = c(
    "Original rows",
    "Rows after excluding zero exposure",
    "Rows used in application",
    "OENACE groups in fitted model",
    "Dummy variables for OENACE_group"
  ),
  Value = c(
    n_original,
    n_after_exposure_filter,
    n_application,
    n_oenace_groups,
    n_dummy_variables
  )
)

oenace_group_counts <- auva_app %>%
  count(OENACE_group, name = "n_observations") %>%
  arrange(OENACE_group)

high_rate_observations <- auva_app %>%
  arrange(desc(accident_rate_1000)) %>%
  select(
    Jahr,
    OENACE,
    OENACE_section,
    OENACE_group,
    AnzahlArbeitsunfaelle,
    AnzahlBeschaeftigte,
    accident_rate_1000
  ) %>%
  head(20)

write_csv(application_data_summary, file.path(TABLE_DIR, "application_data_summary.csv"))
write_csv(oenace_group_counts, file.path(TABLE_DIR, "application_oenace_group_counts.csv"))
write_csv(high_rate_observations, file.path(TABLE_DIR, "application_high_rate_observations.csv"))

write_latex_table(
  application_data_summary,
  file = file.path(LATEX_DIR, "application_data_summary.tex"),
  caption = "Descriptive information for the Austrian occupational accident data used in the application.",
  label = "tab:application_data_summary",
  align = "lr"
)

write_latex_table(
  oenace_group_counts %>% rename(`OENACE group` = OENACE_group, `Observations` = n_observations),
  file = file.path(LATEX_DIR, "application_oenace_group_counts.tex"),
  caption = "Number of observations by OENACE group used in the fitted application model.",
  label = "tab:application_oenace_groups",
  align = "lr"
)

# ------------------------------------------------------------------------------
# 4. Fit the count regression models
# ------------------------------------------------------------------------------

application_formula <- AnzahlArbeitsunfaelle ~ OENACE_group + offset(log_emp)
leverage_formula <- ~ OENACE_group

fit_poisson <- glmmTMB(application_formula, family = poisson(), data = auva_app)
fit_nb1     <- glmmTMB(application_formula, family = nbinom1(), data = auva_app)
fit_nb2     <- glmmTMB(application_formula, family = nbinom2(), data = auva_app)
fit_genpois <- glmmTMB(application_formula, family = genpois(), data = auva_app)

fit_status <- data.frame(
  Model = c("Poisson", "NB1", "NB2", "Generalized Poisson"),
  converged = c(
    is_successful_fit(fit_poisson),
    is_successful_fit(fit_nb1),
    is_successful_fit(fit_nb2),
    is_successful_fit(fit_genpois)
  )
)

write_csv(fit_status, file.path(TABLE_DIR, "application_fit_status.csv"))

# ------------------------------------------------------------------------------
# 5. Model comparison and dispersion summaries
# ------------------------------------------------------------------------------

model_comparison <- data.frame(
  Model = c("Poisson", "NB1", "NB2", "Generalized Poisson"),
  df = c(
    attr(logLik(fit_poisson), "df"),
    attr(logLik(fit_nb1), "df"),
    attr(logLik(fit_nb2), "df"),
    attr(logLik(fit_genpois), "df")
  ),
  AIC = c(AIC(fit_poisson), AIC(fit_nb1), AIC(fit_nb2), AIC(fit_genpois)),
  BIC = c(BIC(fit_poisson), BIC(fit_nb1), BIC(fit_nb2), BIC(fit_genpois)),
  LogLik = c(
    as.numeric(logLik(fit_poisson)),
    as.numeric(logLik(fit_nb1)),
    as.numeric(logLik(fit_nb2)),
    as.numeric(logLik(fit_genpois))
  )
) %>%
  mutate(Delta_AIC = AIC - min(AIC)) %>%
  arrange(AIC)

# glmmTMB uses sigma(fit) as phi^2 for the generalized Poisson family.
gp_phi_sq <- as.numeric(sigma(fit_genpois))
gp_phi <- sqrt(gp_phi_sq)
gp_alpha <- 1 - 1 / gp_phi

gp_dispersion <- data.frame(
  phi_sq = gp_phi_sq,
  phi = gp_phi,
  alpha = gp_alpha
)

sigma_table <- data.frame(
  Model = c("NB1", "NB2", "Generalized Poisson"),
  Sigma = c(sigma(fit_nb1), sigma(fit_nb2), sigma(fit_genpois))
)

poisson_pearson_dispersion <- pearson_dispersion(fit_poisson)

lrt_against_poisson <- bind_rows(
  compare_with_poisson(fit_poisson, fit_nb1, "NB1", reference = "boundary_mixture"),
  compare_with_poisson(fit_poisson, fit_nb2, "NB2", reference = "boundary_mixture"),
  compare_with_poisson(fit_poisson, fit_genpois, "Generalized Poisson", reference = "chisq")
)

write_csv(model_comparison, file.path(TABLE_DIR, "application_model_comparison.csv"))
write_csv(sigma_table, file.path(TABLE_DIR, "application_sigma_table.csv"))
write_csv(gp_dispersion, file.path(TABLE_DIR, "application_gp_dispersion.csv"))
write_csv(lrt_against_poisson, file.path(TABLE_DIR, "application_lrt_against_poisson.csv"))

model_comparison_tex <- model_comparison %>%
  mutate(
    AIC = format_number(AIC, 2),
    BIC = format_number(BIC, 2),
    `Log-likelihood` = format_number(LogLik, 2),
    `Delta AIC` = format_number(Delta_AIC, 2)
  ) %>%
  select(Model, df, AIC, BIC, `Log-likelihood`, `Delta AIC`)

write_latex_table(
  model_comparison_tex,
  file = file.path(LATEX_DIR, "application_model_comparison.tex"),
  caption = "Model comparison for the Austrian occupational accident data.",
  label = "tab:application_model_comparison",
  align = "lrrrrr"
)

lrt_tex <- lrt_against_poisson %>%
  mutate(
    LR = format_number(LR, 2),
    `p-value` = format_p_value(p_value, 3)
  ) %>%
  select(Alternative, LR, df, Reference, `p-value`)

write_latex_table(
  lrt_tex,
  file = file.path(LATEX_DIR, "application_lrt_against_poisson.tex"),
  caption = paste(
    "Likelihood-ratio comparisons with the Poisson model. Boundary-adjusted",
    "mixture reference distributions are used for NB1 and NB2 comparisons."
  ),
  label = "tab:application_lrt_against_poisson",
  align = "lrrlr"
)

# ------------------------------------------------------------------------------
# 6. Generalized Poisson PMF and CDF helpers for DPIT residuals
# ------------------------------------------------------------------------------

# Joe--Zhu / Consul--Famoye probability mass function.
dgenpois_jz <- function(x, lambda1, lambda2, log = FALSE) {
  n <- max(length(x), length(lambda1), length(lambda2))
  x <- rep_len(x, n)
  lambda1 <- rep_len(lambda1, n)
  lambda2 <- rep_len(lambda2, n)
  out <- rep(NA_real_, n)

  for (j in seq_len(n)) {
    xx <- x[j]
    l1 <- lambda1[j]
    l2 <- lambda2[j]

    if (!is.finite(xx) || xx < 0 || xx != floor(xx)) {
      out[j] <- if (log) -Inf else 0
      next
    }

    if (!is.finite(l1) || l1 <= 0 || !is.finite(l2)) {
      out[j] <- NA_real_
      next
    }

    term <- l1 + l2 * xx
    if (!is.finite(term) || term <= 0) {
      out[j] <- if (log) -Inf else 0
      next
    }

    log_pmf <- log(l1) + (xx - 1) * log(term) - term - lgamma(xx + 1)
    out[j] <- if (log) log_pmf else exp(log_pmf)
  }

  out
}

# Largest integer y satisfying lambda1 + lambda2*y > 0 when lambda2 < 0.
genpois_support_upper <- function(lambda1, lambda2) {
  if (lambda2 >= 0) return(Inf)
  upper <- ceiling(-lambda1 / lambda2) - 1L
  max(0L, as.integer(upper))
}

convert_genpois_parameters <- function(mu, phi_sq) {
  phi <- sqrt(phi_sq)
  alpha <- 1 - 1 / phi

  list(
    phi = phi,
    alpha = alpha,
    lambda1 = mu * (1 - alpha),
    lambda2 = alpha
  )
}

build_genpois_cdf_grid <- function(mu, phi_sq, y_observed = NULL,
                                   tail_tol = 1e-10,
                                   max_upper = 500000L) {
  pars <- convert_genpois_parameters(mu, phi_sq)
  lambda1 <- pars$lambda1
  lambda2 <- pars$lambda2

  if (lambda2 < 0) {
    upper <- genpois_support_upper(lambda1, lambda2)
  } else {
    upper <- max(50L, ceiling(mu + 25 * sqrt(mu * phi_sq) + 50))
    if (!is.null(y_observed)) {
      upper <- max(upper, as.integer(y_observed))
    }
    upper <- min(upper, max_upper)
  }

  repeat {
    support <- 0:upper
    probabilities <- dgenpois_jz(support, lambda1, lambda2, log = FALSE)

    if (anyNA(probabilities) || sum(probabilities, na.rm = TRUE) <= 0) {
      stop("Invalid generalized Poisson probabilities while constructing the CDF grid.", call. = FALSE)
    }

    cdf <- cumsum(probabilities)
    cdf_end <- max(cdf, na.rm = TRUE)

    if (lambda2 < 0 || cdf_end >= 1 - tail_tol || upper >= max_upper) {
      break
    }

    upper <- min(max_upper, upper * 2L)
  }

  list(
    support = support,
    cdf = pmin(pmax(cdf, 0), 1)
  )
}

cdf_at_y <- function(grid, y) {
  if (!is.finite(y) || y < 0) return(0)

  y <- floor(y)
  max_support <- max(grid$support)

  if (y >= max_support) return(tail(grid$cdf, 1))
  grid$cdf[y + 1L]
}

quantile_assessor_style <- function(grid, p) {
  p <- clip_probability(p)
  idx <- which(grid$cdf >= p)[1]

  if (is.na(idx)) return(max(grid$support))
  grid$support[idx]
}

compute_dpit_genpois <- function(fit, data, response_variable,
                                 scale = c("normal", "uniform"),
                                 tail_tol = 1e-10) {
  scale <- match.arg(scale)

  y <- data[[response_variable]]
  n <- length(y)
  mu_hat <- as.numeric(fitted(fit))
  phi_sq_hat <- as.numeric(sigma(fit))

  if (length(phi_sq_hat) == 1) {
    phi_sq_hat <- rep(phi_sq_hat, n)
  }

  grids <- vector("list", n)
  for (j in seq_len(n)) {
    grids[[j]] <- build_genpois_cdf_grid(
      mu = mu_hat[j],
      phi_sq = phi_sq_hat[j],
      y_observed = y[j],
      tail_tol = tail_tol
    )
  }

  observed_cdf_values <- numeric(n)
  for (i in seq_len(n)) {
    observed_cdf_values[i] <- cdf_at_y(grids[[i]], y[i])
  }
  observed_cdf_values <- clip_probability(observed_cdf_values)

  dpit_uniform <- numeric(n)
  for (i in seq_len(n)) {
    comparison_values <- numeric(n)

    for (j in seq_len(n)) {
      q_j <- quantile_assessor_style(grids[[j]], observed_cdf_values[i]) - 1L
      comparison_values[j] <- cdf_at_y(grids[[j]], q_j)
    }

    comparison_values[i] <- 0
    dpit_uniform[i] <- sum(comparison_values, na.rm = TRUE) / (n - 1)
  }

  dpit_uniform <- clip_probability(dpit_uniform)

  if (scale == "normal") {
    qnorm(dpit_uniform)
  } else {
    dpit_uniform
  }
}

# ------------------------------------------------------------------------------
# 7. Working leverage and residual diagnostics
# ------------------------------------------------------------------------------

compute_working_leverage <- function(fit, data, formula_x) {
  mu_hat <- as.numeric(fitted(fit))
  X <- model.matrix(formula_x, data = data)

  # For a constant-dispersion generalized Poisson model with a log link,
  # the common phi^2 factor cancels in the working hat matrix. Therefore,
  # weights proportional to mu_i are sufficient for the working leverage.
  weights <- pmax(mu_hat, .Machine$double.eps)
  XtWX <- crossprod(X, weights * X)

  XtWX_inv <- tryCatch(
    solve(XtWX),
    error = function(e) qr.solve(XtWX)
  )

  X_weighted <- sqrt(weights) * X
  H <- X_weighted %*% XtWX_inv %*% t(X_weighted)

  pmin(pmax(as.numeric(diag(H)), 0), 1)
}

compute_dunn_smyth_residuals <- function(fit, seed = SEED) {
  set.seed(seed)
  as.numeric(residuals(fit, type = "dunn-smyth"))
}

compute_genpois_residuals <- function(fit, data, response_variable, formula_x,
                                      compute_dpit = TRUE,
                                      seed = SEED,
                                      leverage_tol = 1e-8) {
  y <- data[[response_variable]]
  mu_hat <- as.numeric(fitted(fit))
  phi_sq_hat <- as.numeric(sigma(fit))
  phi_hat <- sqrt(phi_sq_hat)

  leverage <- compute_working_leverage(fit = fit, data = data, formula_x = formula_x)

  pearson <- (y - mu_hat) / (phi_hat * sqrt(mu_hat))
  rqr <- compute_dunn_smyth_residuals(fit, seed = seed)

  dpit <- if (compute_dpit) {
    tryCatch(
      compute_dpit_genpois(
        fit = fit,
        data = data,
        response_variable = response_variable,
        scale = "normal"
      ),
      error = function(e) {
        warning("DPIT computation failed: ", conditionMessage(e), call. = FALSE)
        rep(NA_real_, length(y))
      }
    )
  } else {
    rep(NA_real_, length(y))
  }

  leverage_denominator <- sqrt(pmax(1 - leverage, 0))
  leverage_adjustment_defined <- is.finite(leverage_denominator) & leverage_denominator > leverage_tol

  aqr <- rep(NA_real_, length(y))
  lap <- rep(NA_real_, length(y))

  aqr[leverage_adjustment_defined] <- rqr[leverage_adjustment_defined] / leverage_denominator[leverage_adjustment_defined]
  lap[leverage_adjustment_defined] <- pearson[leverage_adjustment_defined] / leverage_denominator[leverage_adjustment_defined]

  # Anscombe-type residual derived from V(mu) = mu * phi^2.
  # No c = 3/8 continuity correction is used in the revised manuscript.
  anscombe <- (3 / 2) *
    (y^(2 / 3) - mu_hat^(2 / 3)) /
    (phi_hat * mu_hat^(1 / 6))

  data.frame(
    Pearson = pearson,
    RQR = rqr,
    DPIT = dpit,
    AQR = aqr,
    LAP = lap,
    Anscombe = anscombe,
    leverage = leverage,
    mu_hat = mu_hat,
    leverage_adjustment_defined = leverage_adjustment_defined
  )
}

residual_labels <- c(
  Pearson = "Pearson",
  RQR = "RQR",
  DPIT = "DPIT (Yang)",
  AQR = "AQR",
  LAP = "Leverage-adjusted Pearson",
  Anscombe = "Anscombe-type"
)

residual_order <- names(residual_labels)

gp_residuals <- compute_genpois_residuals(
  fit = fit_genpois,
  data = auva_app,
  response_variable = "AnzahlArbeitsunfaelle",
  formula_x = leverage_formula,
  compute_dpit = COMPUTE_DPIT,
  seed = SEED
)

application_residual_data <- bind_cols(auva_app, gp_residuals)

message("Leverage summary:")
print(summary(application_residual_data$leverage))
message("Undefined leverage-adjusted residuals: ", sum(!application_residual_data$leverage_adjustment_defined))

# ------------------------------------------------------------------------------
# 8. Residual summary tables and largest residuals
# ------------------------------------------------------------------------------

residual_summary <- application_residual_data %>%
  select(all_of(residual_order)) %>%
  pivot_longer(cols = everything(), names_to = "Residual", values_to = "Value") %>%
  mutate(Residual = factor(Residual, levels = residual_order)) %>%
  group_by(Residual) %>%
  summarise(
    N_total = n(),
    N_used = sum(is.finite(Value)),
    N_missing = sum(!is.finite(Value)),
    Mean = mean(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Min = suppressWarnings(min(Value, na.rm = TRUE)),
    Q1 = suppressWarnings(as.numeric(quantile(Value, 0.25, na.rm = TRUE))),
    Median = median(Value, na.rm = TRUE),
    Q3 = suppressWarnings(as.numeric(quantile(Value, 0.75, na.rm = TRUE))),
    Max = suppressWarnings(max(Value, na.rm = TRUE)),
    Prop_abs_gt2 = mean(abs(Value) > 2, na.rm = TRUE),
    Prop_abs_gt3 = mean(abs(Value) > 3, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(Residual = as.character(Residual))

write_csv(residual_summary, file.path(TABLE_DIR, "application_residual_summary.csv"))

residual_summary_tex <- residual_summary %>%
  mutate(
    Residual = residual_labels[Residual],
    Mean = format_number(Mean, 3),
    SD = format_number(SD, 3),
    Min = format_number(Min, 3),
    Max = format_number(Max, 3),
    `P(|r| > 2)` = format_number(Prop_abs_gt2, 3),
    `P(|r| > 3)` = format_number(Prop_abs_gt3, 3)
  ) %>%
  select(Residual, Mean, SD, Min, Max, `P(|r| > 2)`, `P(|r| > 3)`)

write_latex_table(
  residual_summary_tex,
  file = file.path(LATEX_DIR, "application_residual_summary.tex"),
  caption = "Summary of residual diagnostics for the generalized Poisson model fitted to the Austrian occupational accident data.",
  label = "tab:application_residual_summary",
  align = "lrrrrrr"
)

get_largest_residuals <- function(data, residual_name, n_top = TOP_N) {
  data %>%
    filter(is.finite(.data[[residual_name]])) %>%
    arrange(desc(abs(.data[[residual_name]]))) %>%
    select(
      Jahr,
      OENACE,
      OENACE_section,
      OENACE_group,
      AnzahlArbeitsunfaelle,
      AnzahlBeschaeftigte,
      accident_rate_1000,
      mu_hat,
      leverage,
      Pearson,
      RQR,
      DPIT,
      AQR,
      LAP,
      Anscombe
    ) %>%
    head(n_top)
}

largest_residual_tables <- list(
  AQR = get_largest_residuals(application_residual_data, "AQR"),
  RQR = get_largest_residuals(application_residual_data, "RQR"),
  DPIT = get_largest_residuals(application_residual_data, "DPIT"),
  LAP = get_largest_residuals(application_residual_data, "LAP"),
  Pearson = get_largest_residuals(application_residual_data, "Pearson"),
  Anscombe = get_largest_residuals(application_residual_data, "Anscombe")
)

for (residual_name in names(largest_residual_tables)) {
  write_csv(
    largest_residual_tables[[residual_name]],
    file.path(TABLE_DIR, paste0("application_top_by_", residual_name, ".csv"))
  )
}

top_aqr_tex <- largest_residual_tables$AQR %>%
  head(8) %>%
  transmute(
    Year = Jahr,
    OENACE = OENACE,
    Group = OENACE_group,
    Accidents = AnzahlArbeitsunfaelle,
    Employees = AnzahlBeschaeftigte,
    `Rate per 1000` = format_number(accident_rate_1000, 2),
    `Fitted mean` = format_number(mu_hat, 2),
    Leverage = format_number(leverage, 3),
    AQR = format_number(AQR, 3),
    RQR = format_number(RQR, 3),
    DPIT = format_number(DPIT, 3)
  )

write_latex_table(
  top_aqr_tex,
  file = file.path(LATEX_DIR, "application_top_by_AQR.tex"),
  caption = "Largest observations according to the adjusted quantile residual in the generalized Poisson application model.",
  label = "tab:application_top_by_AQR",
  align = "rllrrrrrrrr"
)

# ------------------------------------------------------------------------------
# 9. Residual diagnostic figures
# ------------------------------------------------------------------------------

residual_long <- application_residual_data %>%
  select(OENACE, all_of(residual_order)) %>%
  pivot_longer(cols = all_of(residual_order), names_to = "Residual", values_to = "Value") %>%
  mutate(Residual = factor(Residual, levels = residual_order, labels = residual_labels[residual_order])) %>%
  filter(is.finite(Value))

qq_plot <- ggplot(residual_long, aes(sample = Value)) +
  stat_qq(alpha = 0.7, size = 1.2) +
  stat_qq_line(linetype = "dashed") +
  facet_wrap(~ Residual, scales = "free") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Q-Q plots of residuals for the generalized Poisson model",
    x = "Theoretical normal quantiles",
    y = "Sample quantiles"
  )

residual_index_long <- application_residual_data %>%
  mutate(index = row_number()) %>%
  select(index, OENACE, all_of(residual_order)) %>%
  pivot_longer(cols = all_of(residual_order), names_to = "Residual", values_to = "Value") %>%
  mutate(Residual = factor(Residual, levels = residual_order, labels = residual_labels[residual_order])) %>%
  filter(is.finite(Value))

index_labels <- residual_index_long %>%
  group_by(Residual) %>%
  slice_max(order_by = abs(Value), n = 3, with_ties = FALSE) %>%
  ungroup()

index_plot <- ggplot(residual_index_long, aes(x = index, y = Value)) +
  geom_point(alpha = 0.8, size = 1.5) +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed") +
  geom_hline(yintercept = c(-3, 3), linetype = "dotted") +
  geom_text(
    data = index_labels,
    aes(label = OENACE),
    size = 2.7,
    vjust = -0.5,
    check_overlap = TRUE
  ) +
  facet_wrap(~ Residual, scales = "free_y") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Index plots of residuals",
    subtitle = "Horizontal lines at +/-2 and +/-3 are reference levels",
    x = "Observation index",
    y = "Residual"
  )

residual_fitted_long <- application_residual_data %>%
  select(mu_hat, all_of(residual_order)) %>%
  pivot_longer(cols = all_of(residual_order), names_to = "Residual", values_to = "Value") %>%
  mutate(Residual = factor(Residual, levels = residual_order, labels = residual_labels[residual_order])) %>%
  filter(is.finite(Value))

fitted_plot <- ggplot(residual_fitted_long, aes(x = mu_hat, y = Value)) +
  geom_point(alpha = 0.75, size = 1.5) +
  geom_hline(yintercept = 0, linetype = "solid") +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed") +
  facet_wrap(~ Residual, scales = "free_y") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Residuals versus fitted values",
    subtitle = "Horizontal lines at +/-2 are reference levels",
    x = "Fitted mean",
    y = "Residual"
  )

residual_leverage_long <- application_residual_data %>%
  select(leverage, all_of(residual_order)) %>%
  pivot_longer(cols = all_of(residual_order), names_to = "Residual", values_to = "Value") %>%
  mutate(Residual = factor(Residual, levels = residual_order, labels = residual_labels[residual_order])) %>%
  filter(is.finite(Value))

leverage_plot <- ggplot(residual_leverage_long, aes(x = leverage, y = Value)) +
  geom_point(alpha = 0.75, size = 1.5) +
  geom_hline(yintercept = 0, linetype = "solid") +
  geom_hline(yintercept = c(-2, 2), linetype = "dashed") +
  facet_wrap(~ Residual, scales = "free_y") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Residuals versus working leverage",
    subtitle = "Horizontal lines at +/-2 are reference levels",
    x = "Working leverage",
    y = "Residual"
  )

histogram_plot <- ggplot(residual_long, aes(x = Value)) +
  geom_histogram(aes(y = after_stat(density)), bins = 25, color = "black", alpha = 0.6) +
  geom_density(linewidth = 0.8) +
  facet_wrap(~ Residual, scales = "free") +
  theme_minimal(base_size = 12) +
  labs(
    title = "Residual distributions for the generalized Poisson model",
    x = "Residual",
    y = "Density"
  )

ggsave(file.path(FIGURE_DIR, "auva_residual_qq.pdf"), qq_plot, width = 9, height = 6)
ggsave(file.path(FIGURE_DIR, "auva_residual_index.pdf"), index_plot, width = 9, height = 6)
ggsave(file.path(FIGURE_DIR, "auva_residual_fitted.pdf"), fitted_plot, width = 9, height = 6)
ggsave(file.path(FIGURE_DIR, "auva_residual_leverage.pdf"), leverage_plot, width = 9, height = 6)
ggsave(file.path(FIGURE_DIR, "auva_residual_hist.pdf"), histogram_plot, width = 9, height = 6)

# ------------------------------------------------------------------------------
# 10. Sensitivity analysis excluding OENACE code Z00
# ------------------------------------------------------------------------------

auva_no_z00 <- auva_app %>%
  filter(OENACE != "Z00") %>%
  droplevels()

fit_poisson_no_z00 <- glmmTMB(application_formula, family = poisson(), data = auva_no_z00)
fit_nb1_no_z00     <- glmmTMB(application_formula, family = nbinom1(), data = auva_no_z00)
fit_nb2_no_z00     <- glmmTMB(application_formula, family = nbinom2(), data = auva_no_z00)
fit_genpois_no_z00 <- glmmTMB(application_formula, family = genpois(), data = auva_no_z00)

model_comparison_no_z00 <- data.frame(
  Model = c("Poisson", "NB1", "NB2", "Generalized Poisson"),
  df = c(
    attr(logLik(fit_poisson_no_z00), "df"),
    attr(logLik(fit_nb1_no_z00), "df"),
    attr(logLik(fit_nb2_no_z00), "df"),
    attr(logLik(fit_genpois_no_z00), "df")
  ),
  AIC = c(AIC(fit_poisson_no_z00), AIC(fit_nb1_no_z00), AIC(fit_nb2_no_z00), AIC(fit_genpois_no_z00)),
  BIC = c(BIC(fit_poisson_no_z00), BIC(fit_nb1_no_z00), BIC(fit_nb2_no_z00), BIC(fit_genpois_no_z00)),
  LogLik = c(
    as.numeric(logLik(fit_poisson_no_z00)),
    as.numeric(logLik(fit_nb1_no_z00)),
    as.numeric(logLik(fit_nb2_no_z00)),
    as.numeric(logLik(fit_genpois_no_z00))
  )
) %>%
  mutate(Delta_AIC = AIC - min(AIC)) %>%
  arrange(AIC)

gp_phi_sq_no_z00 <- as.numeric(sigma(fit_genpois_no_z00))
gp_phi_no_z00 <- sqrt(gp_phi_sq_no_z00)
gp_alpha_no_z00 <- 1 - 1 / gp_phi_no_z00

gp_dispersion_no_z00 <- data.frame(
  phi_sq = gp_phi_sq_no_z00,
  phi = gp_phi_no_z00,
  alpha = gp_alpha_no_z00
)

poisson_pearson_dispersion_no_z00 <- pearson_dispersion(fit_poisson_no_z00)

lrt_against_poisson_no_z00 <- bind_rows(
  compare_with_poisson(fit_poisson_no_z00, fit_nb1_no_z00, "NB1", reference = "boundary_mixture"),
  compare_with_poisson(fit_poisson_no_z00, fit_nb2_no_z00, "NB2", reference = "boundary_mixture"),
  compare_with_poisson(fit_poisson_no_z00, fit_genpois_no_z00, "Generalized Poisson", reference = "chisq")
)

write_csv(model_comparison_no_z00, file.path(TABLE_DIR, "application_model_comparison_noZ.csv"))
write_csv(gp_dispersion_no_z00, file.path(TABLE_DIR, "application_gp_dispersion_noZ.csv"))
write_csv(lrt_against_poisson_no_z00, file.path(TABLE_DIR, "application_lrt_against_poisson_noZ.csv"))

model_comparison_no_z00_tex <- model_comparison_no_z00 %>%
  mutate(
    AIC = format_number(AIC, 2),
    BIC = format_number(BIC, 2),
    `Log-likelihood` = format_number(LogLik, 2),
    `Delta AIC` = format_number(Delta_AIC, 2)
  ) %>%
  select(Model, df, AIC, BIC, `Log-likelihood`, `Delta AIC`)

write_latex_table(
  model_comparison_no_z00_tex,
  file = file.path(LATEX_DIR, "application_model_comparison_noZ.tex"),
  caption = "Sensitivity analysis excluding sector code Z00.",
  label = "tab:application_model_comparison_noZ",
  align = "lrrrrr"
)

lrt_no_z00_tex <- lrt_against_poisson_no_z00 %>%
  mutate(
    LR = format_number(LR, 2),
    `p-value` = format_p_value(p_value, 3)
  ) %>%
  select(Alternative, LR, df, Reference, `p-value`)

write_latex_table(
  lrt_no_z00_tex,
  file = file.path(LATEX_DIR, "application_lrt_against_poisson_noZ.tex"),
  caption = paste(
    "Sensitivity-analysis likelihood-ratio comparisons with the Poisson model",
    "after excluding Z00. Boundary-adjusted mixture reference distributions",
    "are used for NB1 and NB2 comparisons."
  ),
  label = "tab:application_lrt_against_poisson_noZ",
  align = "lrrlr"
)

# ------------------------------------------------------------------------------
# 11. Save analysis objects and session information
# ------------------------------------------------------------------------------

results <- list(
  data = list(
    raw = auva_raw,
    application = auva_app,
    no_z00 = auva_no_z00
  ),
  summaries = list(
    application_data_summary = application_data_summary,
    oenace_group_counts = oenace_group_counts,
    high_rate_observations = high_rate_observations,
    fit_status = fit_status,
    model_comparison = model_comparison,
    sigma_table = sigma_table,
    gp_dispersion = gp_dispersion,
    poisson_pearson_dispersion = poisson_pearson_dispersion,
    lrt_against_poisson = lrt_against_poisson,
    residual_summary = residual_summary,
    largest_residual_tables = largest_residual_tables,
    model_comparison_no_z00 = model_comparison_no_z00,
    gp_dispersion_no_z00 = gp_dispersion_no_z00,
    poisson_pearson_dispersion_no_z00 = poisson_pearson_dispersion_no_z00,
    lrt_against_poisson_no_z00 = lrt_against_poisson_no_z00
  ),
  fitted_models = list(
    poisson = fit_poisson,
    nb1 = fit_nb1,
    nb2 = fit_nb2,
    genpois = fit_genpois,
    poisson_no_z00 = fit_poisson_no_z00,
    nb1_no_z00 = fit_nb1_no_z00,
    nb2_no_z00 = fit_nb2_no_z00,
    genpois_no_z00 = fit_genpois_no_z00
  ),
  residual_data = application_residual_data
)

saveRDS(results, file = file.path(OUTPUT_DIR, "ASMBI_application_results.rds"))
capture.output(sessionInfo(), file = file.path(OUTPUT_DIR, "sessionInfo.txt"))

# ------------------------------------------------------------------------------
# 12. Console summary
# ------------------------------------------------------------------------------

message("\n================ MODEL COMPARISON ================")
print(model_comparison)

message("\n================ GENERALIZED POISSON DISPERSION ================")
print(gp_dispersion)
message("Poisson Pearson dispersion: ", poisson_pearson_dispersion)

message("\n================ LRT AGAINST POISSON ================")
print(lrt_against_poisson)

message("\n================ RESIDUAL SUMMARY ================")
print(residual_summary)

message("\n================ LARGEST OBSERVATIONS BY AQR ================")
print(largest_residual_tables$AQR)

message("\n================ SENSITIVITY ANALYSIS EXCLUDING Z00 ================")
print(model_comparison_no_z00)
print(gp_dispersion_no_z00)
message("Poisson Pearson dispersion without Z00: ", poisson_pearson_dispersion_no_z00)

message("\nDone. Outputs saved in: ", normalizePath(OUTPUT_DIR))
