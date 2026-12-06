############################################################
## ASMBI revision simulation code
## Clean version using glmmTMB built-in genpois simulation
## and Dunn--Smyth residuals
############################################################

suppressPackageStartupMessages({
  library(glmmTMB)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(readr)
})

options(scipen = 10, digits = 4)

cat("glmmTMB version:", as.character(packageVersion("glmmTMB")), "\n")

############################################################
## 0. Settings
############################################################

B_MAIN <- 5000

## Yang (2024) DPIT residuals are computationally heavier (O(n^2)).
## Keep TRUE to include them in all summaries and figures.
COMPUTE_DPIT <- TRUE

OUT_DIR <- "ASMBI_revision_glmmTMB_outputs"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

set.seed(2026)

############################################################
## 1. Small helper functions
############################################################

safe_skewness <- function(x) {
  x <- x[is.finite(x)]
  s <- sd(x)
  if (length(x) < 3 || !is.finite(s) || s <= 0) return(NA_real_)
  mean((x - mean(x))^3) / s^3
}

safe_kurtosis <- function(x) {
  x <- x[is.finite(x)]
  s <- sd(x)
  if (length(x) < 4 || !is.finite(s) || s <= 0) return(NA_real_)
  mean((x - mean(x))^4) / s^4
}

safe_shapiro_p <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3) return(NA_real_)
  if (length(x) > 5000) x <- sample(x, 5000)
  tryCatch(shapiro.test(x)$p.value, error = function(e) NA_real_)
}

mcse_prop <- function(p, n) {
  sqrt(p * (1 - p) / n)
}

clip_prob <- function(p, eps = 1e-10) {
  pmin(pmax(p, eps), 1 - eps)
}

fit_is_ok <- function(fit) {
  if (is.null(fit)) return(FALSE)
  
  conv_ok <- tryCatch(
    isTRUE(fit$fit$convergence == 0),
    error = function(e) FALSE
  )
  
  hess_ok <- tryCatch(
    isTRUE(fit$sdr$pdHess),
    error = function(e) TRUE
  )
  
  conv_ok && hess_ok
}

get_phi_sq_hat <- function(fit) {
  as.numeric(sigma(fit))
}

get_alpha_hat <- function(fit) {
  phi_sq_hat <- get_phi_sq_hat(fit)
  phi_hat <- sqrt(phi_sq_hat)
  1 - 1 / phi_hat
}

############################################################
## 2. Generate generalized Poisson data using glmmTMB
############################################################
## glmmTMB genpois uses a log dispersion model.
## For target phi_sq, use betadisp = log(phi_sq).
############################################################

simulate_genpois_glmmTMB <- function(n, x, beta0, beta1, phi_sq) {
  dat_sim <- data.frame(x = x)
  
  y <- simulate_new(
    object = ~ x,
    newdata = dat_sim,
    family = genpois(),
    newparams = list(
      beta = c(beta0, beta1),
      betadisp = log(phi_sq)
    ),
    nsim = 1
  )[[1]]
  
  as.integer(y)
}

############################################################
## 3. Leverage and residual functions
############################################################

gp_leverage <- function(fit, data, formula_x = ~ x) {
  mu_hat <- as.numeric(fitted(fit))
  X <- model.matrix(formula_x, data = data)
  
  ## For constant-dispersion GP regression with log link:
  ## w_i = mu_i / phi_sq.
  ## Since phi_sq is common to all observations, the common factor cancels
  ## in the hat matrix. Thus using w_i = mu_i is equivalent.
  w <- as.numeric(mu_hat)
  
  XtWX <- crossprod(X, w * X)
  
  XtWX_inv <- tryCatch(
    solve(XtWX),
    error = function(e) MASS::ginv(XtWX)
  )
  
  H <- (sqrt(w) * X) %*% XtWX_inv %*% t(sqrt(w) * X)
  as.numeric(diag(H))
}

get_dunn_smyth_residuals <- function(fit) {
  as.numeric(residuals(fit, type = "dunn-smyth"))
}

gp_residuals_all <- function(fit, data, yvar = "y",
                             formula_x = ~ x,
                             compute_dpit = COMPUTE_DPIT) {
  y <- data[[yvar]]
  mu_hat <- as.numeric(fitted(fit))
  phi_sq_hat <- get_phi_sq_hat(fit)
  phi_hat <- sqrt(phi_sq_hat)

  h <- gp_leverage(fit, data, formula_x)

  ## Pearson residual
  r_pearson <- (y - mu_hat) / (phi_hat * sqrt(mu_hat))

  ## RQR / Dunn--Smyth residual from glmmTMB
  r_rqr <- get_dunn_smyth_residuals(fit)

  ## Yang (2024) DPIT residual, normal scale.
  ## Included as an external benchmark for discrete-response diagnostics.
  if (isTRUE(compute_dpit)) {
    r_dpit <- tryCatch(
      dpit_genpois_glmmTMB(
        fit = fit,
        data = data,
        yvar = yvar,
        scale = "normal"
      ),
      error = function(e) {
        warning("DPIT computation failed: ", conditionMessage(e))
        rep(NA_real_, length(y))
      }
    )
  } else {
    r_dpit <- rep(NA_real_, length(y))
  }

  ## Leverage correction
  denom <- sqrt(pmax(1 - h, 0))
  ok_lev <- is.finite(denom) & denom > 1e-8

  r_aqr <- rep(NA_real_, length(h))
  r_lap <- rep(NA_real_, length(h))

  r_aqr[ok_lev] <- r_rqr[ok_lev] / denom[ok_lev]
  r_lap[ok_lev] <- r_pearson[ok_lev] / denom[ok_lev]

  ## Anscombe-type residual.
  ## The 3/8 continuity correction was removed in the revised version.
  r_anscombe <- (3 / 2) *
    (y^(2 / 3) - mu_hat^(2 / 3)) /
    (phi_hat * mu_hat^(1 / 6))

  data.frame(
    obs_id = seq_along(y),
    Pearson = r_pearson,
    RQR = r_rqr,
    DPIT = r_dpit,
    AQR = r_aqr,
    LAP = r_lap,
    Anscombe = r_anscombe,
    leverage = h,
    mu_hat = mu_hat,
    leverage_adjusted_defined = ok_lev
  )
}

summarise_residuals_by_rep <- function(resids) {
  resids %>%
    select(Pearson, RQR, DPIT, AQR, LAP, Anscombe) %>%
    pivot_longer(
      cols = everything(),
      names_to = "Residual",
      values_to = "value"
    ) %>%
    group_by(Residual) %>%
    summarise(
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      skew = safe_skewness(value),
      kurt = safe_kurtosis(value),
      prop_abs_gt2 = mean(abs(value) > 2, na.rm = TRUE),
      prop_abs_gt3 = mean(abs(value) > 3, na.rm = TRUE),
      shapiro_p = safe_shapiro_p(value),
      .groups = "drop"
    )
}

summarise_leverage_by_rep <- function(resids) {
  h <- resids$leverage
  
  data.frame(
    leverage_min = min(h, na.rm = TRUE),
    leverage_q25 = as.numeric(quantile(h, 0.25, na.rm = TRUE)),
    leverage_median = median(h, na.rm = TRUE),
    leverage_mean = mean(h, na.rm = TRUE),
    leverage_q75 = as.numeric(quantile(h, 0.75, na.rm = TRUE)),
    leverage_max = max(h, na.rm = TRUE),
    prop_h_gt_2p_over_n = mean(h > 2 * mean(h, na.rm = TRUE), na.rm = TRUE),
    prop_h_gt_3p_over_n = mean(h > 3 * mean(h, na.rm = TRUE), na.rm = TRUE)
  )
}

############################################################
## 4. Equidispersion tests
############################################################

gp_equidisp_tests <- function(fit_pois, fit_gp, y, mu0) {
  n <- length(y)
  
  phi_sq_hat <- get_phi_sq_hat(fit_gp)
  alpha_hat <- get_alpha_hat(fit_gp)
  
  u_alpha_i <- ((y - mu0)^2 - y) / mu0
  U_alpha <- sum(u_alpha_i)
  
  score_z <- U_alpha / sqrt(2 * n)
  
  score_p_over <- 1 - pnorm(score_z)
  score_p_under <- pnorm(score_z)
  score_p_two <- 2 * (1 - pnorm(abs(score_z)))
  
  LR_raw <- 2 * (as.numeric(logLik(fit_gp)) - as.numeric(logLik(fit_pois)))
  LR <- max(LR_raw, 0)
  LR_signed <- sign(alpha_hat) * sqrt(LR)
  
  LR_p_over <- 1 - pnorm(LR_signed)
  LR_p_under <- pnorm(LR_signed)
  LR_p_two <- 2 * (1 - pnorm(abs(LR_signed)))
  
  G <- U_alpha * alpha_hat
  G_negative <- is.finite(G) && G < 0
  G_signed <- sign(alpha_hat) * sqrt(abs(G))
  
  G_p_over <- 1 - pnorm(G_signed)
  G_p_under <- pnorm(G_signed)
  G_p_two <- 2 * (1 - pnorm(abs(G_signed)))
  
  data.frame(
    phi_sq_hat = phi_sq_hat,
    alpha_hat = alpha_hat,
    U_alpha = U_alpha,
    
    score_z = score_z,
    score_p_over = score_p_over,
    score_p_under = score_p_under,
    score_p_two = score_p_two,
    
    LR_raw = LR_raw,
    LR = LR,
    LR_signed = LR_signed,
    LR_p_over = LR_p_over,
    LR_p_under = LR_p_under,
    LR_p_two = LR_p_two,
    
    G = G,
    G_negative = G_negative,
    G_signed = G_signed,
    G_p_over = G_p_over,
    G_p_under = G_p_under,
    G_p_two = G_p_two
  )
}

############################################################
## 5. Moment-sum helper for pooled tables
############################################################

moment_sums <- function(dat, group_vars) {
  dat %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      N = sum(is.finite(value)),
      sum1 = sum(value, na.rm = TRUE),
      sum2 = sum(value^2, na.rm = TRUE),
      sum3 = sum(value^3, na.rm = TRUE),
      sum4 = sum(value^4, na.rm = TRUE),
      count_abs_gt2 = sum(abs(value) > 2, na.rm = TRUE),
      count_abs_gt3 = sum(abs(value) > 3, na.rm = TRUE),
      .groups = "drop"
    )
}

combine_moment_sums <- function(dat, group_vars) {
  dat %>%
    group_by(across(all_of(group_vars))) %>%
    summarise(
      N = sum(N),
      sum1 = sum(sum1),
      sum2 = sum(sum2),
      sum3 = sum(sum3),
      sum4 = sum(sum4),
      count_abs_gt2 = sum(count_abs_gt2),
      count_abs_gt3 = sum(count_abs_gt3),
      .groups = "drop"
    ) %>%
    mutate(
      mean = sum1 / N,
      var = pmax((sum2 - N * mean^2) / pmax(N - 1, 1), 0),
      sd = sqrt(var),
      mu3 = sum3 / N - 3 * mean * (sum2 / N) + 2 * mean^3,
      mu4 = sum4 / N - 4 * mean * (sum3 / N) +
        6 * mean^2 * (sum2 / N) - 3 * mean^4,
      skew = ifelse(sd > 0, mu3 / sd^3, NA_real_),
      kurt = ifelse(sd > 0, mu4 / sd^4, NA_real_),
      prop_abs_gt2 = count_abs_gt2 / N,
      prop_abs_gt3 = count_abs_gt3 / N
    ) %>%
    select(
      all_of(group_vars),
      N, mean, sd, skew, kurt,
      prop_abs_gt2, prop_abs_gt3
    )
}

############################################################
## 6. One simulation replication
############################################################

one_simulation <- function(
    n = 100,
    beta0 = 1,
    beta1 = 0.5,
    phi_sq = 1.5,
    scenario = c(
      "correct",
      "high_leverage_extrapolation",
      "outlier",
      "leverage_comparable_mean"
    ),
    seed = NULL,
    pooled_summary = FALSE
) {
  scenario <- match.arg(scenario)
  
  if (!is.null(seed)) set.seed(seed)
  
  x <- runif(n, 0, 1)
  is_design_high <- rep(FALSE, n)
  is_response_outlier <- rep(FALSE, n)
  
  if (scenario %in% c("high_leverage_extrapolation", "leverage_comparable_mean")) {
    n_h <- max(1, round(0.05 * n))
    idx_h <- sample(seq_len(n), n_h)
    x[idx_h] <- runif(n_h, 3, 5)
    is_design_high[idx_h] <- TRUE
  }
  
  ## For the comparable-mean leverage scenario, x is extrapolated,
  ## but the true mean does not change with x.
  beta1_true <- ifelse(scenario == "leverage_comparable_mean", 0, beta1)
  mu_true <- exp(beta0 + beta1_true * x)
  
  y <- tryCatch(
    simulate_genpois_glmmTMB(
      n = n,
      x = x,
      beta0 = beta0,
      beta1 = beta1_true,
      phi_sq = phi_sq
    ),
    error = function(e) rep(NA_integer_, n)
  )
  
  if (anyNA(y)) {
    return(list(
      status = data.frame(
        poisson_fit = FALSE,
        gp_fit = FALSE,
        poisson_converged = FALSE,
        gp_converged = FALSE,
        used_for_analysis = FALSE,
        reason = "data_generation_failed"
      ),
      tests = NULL,
      residual_summary = NULL,
      leverage_summary = NULL,
      pooled_sums = NULL,
      aqr_leverage_sums = NULL,
      detection_counts = NULL
    ))
  }
  
  if (scenario == "outlier") {
    n_o <- max(1, round(0.05 * n))
    idx_o <- sample(seq_len(n), n_o)
    y[idx_o] <- y[idx_o] + ceiling(4 * sqrt(mu_true[idx_o] * phi_sq))
    is_response_outlier[idx_o] <- TRUE
  }
  
  dat <- data.frame(
    y = y,
    x = x,
    mu_true = mu_true,
    is_design_high = is_design_high,
    is_response_outlier = is_response_outlier
  )
  
  fit_pois <- tryCatch(
    glmmTMB(y ~ x, family = poisson(), data = dat),
    error = function(e) NULL
  )
  
  fit_gp <- tryCatch(
    glmmTMB(y ~ x, family = genpois(), data = dat),
    error = function(e) NULL
  )
  
  poisson_ok <- fit_is_ok(fit_pois)
  gp_ok <- fit_is_ok(fit_gp)
  
  status <- data.frame(
    poisson_fit = !is.null(fit_pois),
    gp_fit = !is.null(fit_gp),
    poisson_converged = poisson_ok,
    gp_converged = gp_ok,
    used_for_analysis = poisson_ok && gp_ok,
    reason = ifelse(poisson_ok && gp_ok, "ok", "fit_or_convergence_failed")
  )
  
  if (!poisson_ok || !gp_ok) {
    return(list(
      status = status,
      tests = NULL,
      residual_summary = NULL,
      leverage_summary = NULL,
      pooled_sums = NULL,
      aqr_leverage_sums = NULL,
      detection_counts = NULL
    ))
  }
  
  tests <- tryCatch(
    gp_equidisp_tests(
      fit_pois = fit_pois,
      fit_gp = fit_gp,
      y = dat$y,
      mu0 = as.numeric(fitted(fit_pois))
    ),
    error = function(e) NULL
  )
  
  resids <- tryCatch(
    gp_residuals_all(
      fit = fit_gp,
      data = dat,
      yvar = "y",
      formula_x = ~ x
    ),
    error = function(e) NULL
  )
  
  if (is.null(tests) || is.null(resids)) {
    status$used_for_analysis <- FALSE
    status$reason <- "diagnostic_computation_failed"
    
    return(list(
      status = status,
      tests = NULL,
      residual_summary = NULL,
      leverage_summary = NULL,
      pooled_sums = NULL,
      aqr_leverage_sums = NULL,
      detection_counts = NULL
    ))
  }
  
  resids <- bind_cols(
    dat %>% select(y, x, mu_true, is_design_high, is_response_outlier),
    resids
  )
  
  residual_summary <- summarise_residuals_by_rep(resids)
  leverage_summary <- summarise_leverage_by_rep(resids)
  
  residual_long <- resids %>%
    select(
      obs_id,
      x,
      leverage,
      is_response_outlier,
      Pearson,
      RQR,
      DPIT,
      AQR,
      LAP,
      Anscombe
    ) %>%
    pivot_longer(
      cols = c(Pearson, RQR, DPIT, AQR, LAP, Anscombe),
      names_to = "Residual",
      values_to = "value"
    )
  
  pooled_sums <- NULL
  aqr_leverage_sums <- NULL
  
  if (pooled_summary) {
    residual_long <- residual_long %>%
      mutate(
        x_group = ntile(x, 3),
        x_group = factor(
          x_group,
          levels = 1:3,
          labels = c("low x", "middle x", "high x")
        ),
        leverage_group = ntile(leverage, 3),
        leverage_group = factor(
          leverage_group,
          levels = 1:3,
          labels = c("low leverage", "middle leverage", "high leverage")
        )
      )
    
    pooled_sums <- moment_sums(
      residual_long,
      group_vars = c("Residual", "x_group")
    )
    
    aqr_leverage_sums <- residual_long %>%
      filter(Residual == "AQR") %>%
      moment_sums(group_vars = c("Residual", "leverage_group"))
  }
  
  detection_counts <- NULL
  
  if (scenario == "outlier") {
    detection_counts <- residual_long %>%
      group_by(Residual) %>%
      summarise(
        n_outlier = sum(is_response_outlier, na.rm = TRUE),
        n_nonoutlier = sum(!is_response_outlier, na.rm = TRUE),
        detected_outlier_gt2 = sum(abs(value) > 2 & is_response_outlier, na.rm = TRUE),
        detected_outlier_gt3 = sum(abs(value) > 3 & is_response_outlier, na.rm = TRUE),
        false_positive_gt2 = sum(abs(value) > 2 & !is_response_outlier, na.rm = TRUE),
        false_positive_gt3 = sum(abs(value) > 3 & !is_response_outlier, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  list(
    status = status,
    tests = tests,
    residual_summary = residual_summary,
    leverage_summary = leverage_summary,
    pooled_sums = pooled_sums,
    aqr_leverage_sums = aqr_leverage_sums,
    detection_counts = detection_counts
  )
}

############################################################
## 7. Simulation grid
############################################################

sim_grid <- expand.grid(
  n = c(50, 100, 200),
  phi_sq = c(0.70, 0.85, 1.00, 1.25, 1.50, 2.00, 3.00),
  scenario = c(
    "correct",
    "high_leverage_extrapolation",
    "outlier",
    "leverage_comparable_mean"
  ),
  rep = seq_len(B_MAIN),
  KEEP.OUT.ATTRS = FALSE
)

## Reviewer requested a pooled descriptive table based on all n observations.
## We compute exact pooled moments for one scenario and one sample size.
POOLED_SCENARIO <- "correct"
POOLED_N <- 200

sim_results <- vector("list", nrow(sim_grid))

for (i in seq_len(nrow(sim_grid))) {
  if (i %% 100 == 0) {
    cat("Running simulation", i, "of", nrow(sim_grid), "\n")
  }
  
  pars <- sim_grid[i, ]
  
  keep_pooled <- pars$scenario == POOLED_SCENARIO &&
    pars$n == POOLED_N
  
  sim_results[[i]] <- one_simulation(
    n = pars$n,
    phi_sq = pars$phi_sq,
    scenario = as.character(pars$scenario),
    seed = 100000 + i,
    pooled_summary = keep_pooled
  )
}

############################################################
## 8. Extract results
############################################################

status_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  bind_cols(
    sim_grid[i, ],
    res$status
  )
})

test_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  if (is.null(res$tests)) return(NULL)
  bind_cols(sim_grid[i, ], res$tests)
})

resid_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  if (is.null(res$residual_summary)) return(NULL)
  bind_cols(sim_grid[i, ], res$residual_summary)
})

leverage_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  if (is.null(res$leverage_summary)) return(NULL)
  bind_cols(sim_grid[i, ], res$leverage_summary)
})

pooled_sums_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  if (is.null(res$pooled_sums)) return(NULL)
  bind_cols(
    sim_grid[i, ] %>% select(n, phi_sq, scenario, rep),
    res$pooled_sums
  )
})

aqr_leverage_sums_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  if (is.null(res$aqr_leverage_sums)) return(NULL)
  bind_cols(
    sim_grid[i, ] %>% select(n, phi_sq, scenario, rep),
    res$aqr_leverage_sums
  )
})

detection_results <- map2_dfr(sim_results, seq_along(sim_results), function(res, i) {
  if (is.null(res$detection_counts)) return(NULL)
  bind_cols(
    sim_grid[i, ] %>% select(n, phi_sq, scenario, rep),
    res$detection_counts
  )
})

############################################################
## 9. Fitting and convergence summaries
############################################################

fit_summary <- status_results %>%
  group_by(n, phi_sq, scenario) %>%
  summarise(
    B_total = n(),
    poisson_fit_rate = mean(poisson_fit, na.rm = TRUE),
    gp_fit_rate = mean(gp_fit, na.rm = TRUE),
    poisson_convergence_rate = mean(poisson_converged, na.rm = TRUE),
    gp_convergence_rate = mean(gp_converged, na.rm = TRUE),
    analysis_success_rate = mean(used_for_analysis, na.rm = TRUE),
    n_success = sum(used_for_analysis, na.rm = TRUE),
    n_fail = B_total - n_success,
    .groups = "drop"
  )

write_csv(fit_summary, file.path(OUT_DIR, "fit_summary.csv"))

############################################################
## 10. Test summaries with Monte Carlo SE
############################################################

test_summary <- test_results %>%
  mutate(
    reject_score_under = score_p_under < 0.05,
    reject_score_over = score_p_over < 0.05,
    reject_score_two = score_p_two < 0.05,
    
    reject_LR_under = LR_p_under < 0.05,
    reject_LR_over = LR_p_over < 0.05,
    reject_LR_two = LR_p_two < 0.05,
    
    reject_G_under = G_p_under < 0.05,
    reject_G_over = G_p_over < 0.05,
    reject_G_two = G_p_two < 0.05
  ) %>%
  group_by(n, phi_sq, scenario) %>%
  summarise(
    n_success = n(),
    
    score_under = mean(reject_score_under, na.rm = TRUE),
    score_under_mcse = mcse_prop(score_under, n_success),
    LR_under = mean(reject_LR_under, na.rm = TRUE),
    LR_under_mcse = mcse_prop(LR_under, n_success),
    gradient_under = mean(reject_G_under, na.rm = TRUE),
    gradient_under_mcse = mcse_prop(gradient_under, n_success),
    
    score_over = mean(reject_score_over, na.rm = TRUE),
    score_over_mcse = mcse_prop(score_over, n_success),
    LR_over = mean(reject_LR_over, na.rm = TRUE),
    LR_over_mcse = mcse_prop(LR_over, n_success),
    gradient_over = mean(reject_G_over, na.rm = TRUE),
    gradient_over_mcse = mcse_prop(gradient_over, n_success),
    
    score_two = mean(reject_score_two, na.rm = TRUE),
    score_two_mcse = mcse_prop(score_two, n_success),
    LR_two = mean(reject_LR_two, na.rm = TRUE),
    LR_two_mcse = mcse_prop(LR_two, n_success),
    gradient_two = mean(reject_G_two, na.rm = TRUE),
    gradient_two_mcse = mcse_prop(gradient_two, n_success),
    
    mean_phi_sq_hat = mean(phi_sq_hat, na.rm = TRUE),
    mean_alpha_hat = mean(alpha_hat, na.rm = TRUE),
    prop_G_negative = mean(G_negative, na.rm = TRUE),
    
    .groups = "drop"
  )

write_csv(test_summary, file.path(OUT_DIR, "test_summary.csv"))

############################################################
## 11. Residual summaries
############################################################

resid_summary <- resid_results %>%
  group_by(n, phi_sq, scenario, Residual) %>%
  summarise(
    n_success = n(),
    
    mean_mean = mean(mean, na.rm = TRUE),
    se_mean_mean = sd(mean, na.rm = TRUE) / sqrt(n_success),
    
    mean_sd = mean(sd, na.rm = TRUE),
    se_mean_sd = sd(sd, na.rm = TRUE) / sqrt(n_success),
    
    mean_skew = mean(skew, na.rm = TRUE),
    se_mean_skew = sd(skew, na.rm = TRUE) / sqrt(n_success),
    
    mean_kurt = mean(kurt, na.rm = TRUE),
    se_mean_kurt = sd(kurt, na.rm = TRUE) / sqrt(n_success),
    
    mean_prop_abs_gt2 = mean(prop_abs_gt2, na.rm = TRUE),
    se_prop_abs_gt2 = sd(prop_abs_gt2, na.rm = TRUE) / sqrt(n_success),
    
    mean_prop_abs_gt3 = mean(prop_abs_gt3, na.rm = TRUE),
    se_prop_abs_gt3 = sd(prop_abs_gt3, na.rm = TRUE) / sqrt(n_success),
    
    median_shapiro_p = median(shapiro_p, na.rm = TRUE),
    
    .groups = "drop"
  )

write_csv(resid_summary, file.path(OUT_DIR, "resid_summary.csv"))

############################################################
## 12. Realized leverage summaries
############################################################

leverage_summary <- leverage_results %>%
  group_by(n, phi_sq, scenario) %>%
  summarise(
    n_success = n(),
    mean_leverage_min = mean(leverage_min, na.rm = TRUE),
    mean_leverage_q25 = mean(leverage_q25, na.rm = TRUE),
    mean_leverage_median = mean(leverage_median, na.rm = TRUE),
    mean_leverage_mean = mean(leverage_mean, na.rm = TRUE),
    mean_leverage_q75 = mean(leverage_q75, na.rm = TRUE),
    mean_leverage_max = mean(leverage_max, na.rm = TRUE),
    mean_prop_h_gt_2p_over_n = mean(prop_h_gt_2p_over_n, na.rm = TRUE),
    mean_prop_h_gt_3p_over_n = mean(prop_h_gt_3p_over_n, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(leverage_summary, file.path(OUT_DIR, "leverage_summary.csv"))

############################################################
## 13. Pooled residual table based on all observations
############################################################

pooled_residual_table <- combine_moment_sums(
  pooled_sums_results,
  group_vars = c("n", "phi_sq", "scenario", "Residual", "x_group")
)

write_csv(
  pooled_residual_table,
  file.path(OUT_DIR, "pooled_residual_table_correct_n200_by_x_group.csv")
)

aqr_leverage_group_table <- combine_moment_sums(
  aqr_leverage_sums_results,
  group_vars = c("n", "phi_sq", "scenario", "Residual", "leverage_group")
)

write_csv(
  aqr_leverage_group_table,
  file.path(OUT_DIR, "aqr_leverage_group_calibration_correct_n200.csv")
)

############################################################
## 14. Outlier detection and false-positive rates
############################################################

outlier_detection_summary <- detection_results %>%
  group_by(n, phi_sq, scenario, Residual) %>%
  summarise(
    n_outlier = sum(n_outlier, na.rm = TRUE),
    n_nonoutlier = sum(n_nonoutlier, na.rm = TRUE),
    
    detected_outlier_gt2 = sum(detected_outlier_gt2, na.rm = TRUE),
    detected_outlier_gt3 = sum(detected_outlier_gt3, na.rm = TRUE),
    false_positive_gt2 = sum(false_positive_gt2, na.rm = TRUE),
    false_positive_gt3 = sum(false_positive_gt3, na.rm = TRUE),
    
    detection_rate_gt2 = detected_outlier_gt2 / n_outlier,
    detection_rate_gt3 = detected_outlier_gt3 / n_outlier,
    false_positive_rate_gt2 = false_positive_gt2 / n_nonoutlier,
    false_positive_rate_gt3 = false_positive_gt3 / n_nonoutlier,
    
    detection_rate_gt2_mcse = mcse_prop(detection_rate_gt2, n_outlier),
    detection_rate_gt3_mcse = mcse_prop(detection_rate_gt3, n_outlier),
    false_positive_rate_gt2_mcse = mcse_prop(false_positive_rate_gt2, n_nonoutlier),
    false_positive_rate_gt3_mcse = mcse_prop(false_positive_rate_gt3, n_nonoutlier),
    
    .groups = "drop"
  )

write_csv(
  outlier_detection_summary,
  file.path(OUT_DIR, "outlier_detection_false_positive_summary.csv")
)

############################################################
## 15. Figures
############################################################

scenario_labels <- c(
  correct = "Correct specification",
  high_leverage_extrapolation = "High-leverage / extrapolation",
  outlier = "Localized response contamination",
  leverage_comparable_mean = "High leverage with comparable means"
)

residual_labels <- c(
  Pearson = "Pearson",
  RQR = "RQR",
  DPIT = "DPIT (Yang)",
  AQR = "AQR",
  LAP = "Leverage-adjusted Pearson",
  Anscombe = "Anscombe-type"
)

test_labels <- c(
  score_under = "Score",
  LR_under = "Signed LR",
  gradient_under = "Gradient",
  score_over = "Score",
  LR_over = "Signed LR",
  gradient_over = "Gradient",
  score_two = "Score",
  LR_two = "Signed LR",
  gradient_two = "Gradient"
)

## Underdispersion tests
test_under_long <- test_summary %>%
  select(n, phi_sq, scenario, score_under, LR_under, gradient_under) %>%
  pivot_longer(
    cols = c(score_under, LR_under, gradient_under),
    names_to = "Test",
    values_to = "RejectionRate"
  ) %>%
  mutate(Test = recode(Test, !!!test_labels))

p_under <- ggplot(
  test_under_long,
  aes(x = phi_sq, y = RejectionRate, color = Test, group = Test)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  theme_minimal() +
  labs(
    title = "Empirical rejection rates for underdispersion tests",
    x = expression(phi^2),
    y = "Rejection rate"
  )

ggsave(
  file.path(OUT_DIR, "figure_underdispersion_tests.pdf"),
  p_under,
  width = 9,
  height = 7
)

## Overdispersion tests
test_over_long <- test_summary %>%
  select(n, phi_sq, scenario, score_over, LR_over, gradient_over) %>%
  pivot_longer(
    cols = c(score_over, LR_over, gradient_over),
    names_to = "Test",
    values_to = "RejectionRate"
  ) %>%
  mutate(Test = recode(Test, !!!test_labels))

p_over <- ggplot(
  test_over_long,
  aes(x = phi_sq, y = RejectionRate, color = Test, group = Test)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  theme_minimal() +
  labs(
    title = "Empirical rejection rates for overdispersion tests",
    x = expression(phi^2),
    y = "Rejection rate"
  )

ggsave(
  file.path(OUT_DIR, "figure_overdispersion_tests.pdf"),
  p_over,
  width = 9,
  height = 7
)

## Two-sided tests
test_two_long <- test_summary %>%
  select(n, phi_sq, scenario, score_two, LR_two, gradient_two) %>%
  pivot_longer(
    cols = c(score_two, LR_two, gradient_two),
    names_to = "Test",
    values_to = "RejectionRate"
  ) %>%
  mutate(Test = recode(Test, !!!test_labels))

p_two <- ggplot(
  test_two_long,
  aes(x = phi_sq, y = RejectionRate, color = Test, group = Test)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0.05, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  theme_minimal() +
  labs(
    title = "Empirical rejection rates for two-sided equidispersion tests",
    x = expression(phi^2),
    y = "Rejection rate"
  )

ggsave(
  file.path(OUT_DIR, "figure_two_sided_tests.pdf"),
  p_two,
  width = 9,
  height = 7
)

## Residual SD
p_sd <- ggplot(
  resid_summary,
  aes(x = phi_sq, y = mean_sd, color = Residual, group = Residual)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_color_discrete(labels = residual_labels) +
  theme_minimal() +
  labs(
    title = "Average residual standard deviations",
    x = expression(phi^2),
    y = "Average SD",
    color = "Residual"
  )

ggsave(
  file.path(OUT_DIR, "figure_residual_sd.pdf"),
  p_sd,
  width = 9,
  height = 7
)

## Tail probability > 2
p_tail2 <- ggplot(
  resid_summary,
  aes(x = phi_sq, y = mean_prop_abs_gt2, color = Residual, group = Residual)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0.0455, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_color_discrete(labels = residual_labels) +
  theme_minimal() +
  labs(
    title = "Proportion of residuals with absolute value greater than 2",
    x = expression(phi^2),
    y = expression(P(abs(hat(r)) > 2)),
    color = "Residual"
  )

ggsave(
  file.path(OUT_DIR, "figure_residual_tail_gt2.pdf"),
  p_tail2,
  width = 9,
  height = 7
)

############################################################
## 16. Supplementary residual figures requested by reviewer
############################################################

p_mean <- ggplot(
  resid_summary,
  aes(x = phi_sq, y = mean_mean, color = Residual, group = Residual)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_color_discrete(labels = residual_labels) +
  theme_minimal() +
  labs(
    title = "Average residual means",
    x = expression(phi^2),
    y = "Average mean",
    color = "Residual"
  )

ggsave(
  file.path(OUT_DIR, "supp_figure_residual_mean.pdf"),
  p_mean,
  width = 9,
  height = 7
)

p_skew <- ggplot(
  resid_summary,
  aes(x = phi_sq, y = mean_skew, color = Residual, group = Residual)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_color_discrete(labels = residual_labels) +
  theme_minimal() +
  labs(
    title = "Average residual skewness",
    x = expression(phi^2),
    y = "Average skewness",
    color = "Residual"
  )

ggsave(
  file.path(OUT_DIR, "supp_figure_residual_skewness.pdf"),
  p_skew,
  width = 9,
  height = 7
)

p_kurt <- ggplot(
  resid_summary,
  aes(x = phi_sq, y = mean_kurt, color = Residual, group = Residual)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 3, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_color_discrete(labels = residual_labels) +
  theme_minimal() +
  labs(
    title = "Average residual kurtosis",
    x = expression(phi^2),
    y = "Average kurtosis",
    color = "Residual"
  )

ggsave(
  file.path(OUT_DIR, "supp_figure_residual_kurtosis.pdf"),
  p_kurt,
  width = 9,
  height = 7
)

p_tail3 <- ggplot(
  resid_summary,
  aes(x = phi_sq, y = mean_prop_abs_gt3, color = Residual, group = Residual)
) +
  geom_line() +
  geom_point() +
  facet_grid(
    scenario ~ n,
    labeller = labeller(scenario = scenario_labels)
  ) +
  geom_hline(yintercept = 0.0027, linetype = "dashed") +
  geom_vline(xintercept = 1, linetype = "dotted") +
  scale_color_discrete(labels = residual_labels) +
  theme_minimal() +
  labs(
    title = "Proportion of residuals with absolute value greater than 3",
    x = expression(phi^2),
    y = expression(P(abs(hat(r)) > 3)),
    color = "Residual"
  )

ggsave(
  file.path(OUT_DIR, "supp_figure_residual_tail_gt3.pdf"),
  p_tail3,
  width = 9,
  height = 7
)

############################################################
## 17. Save R objects and session info
############################################################

saveRDS(
  list(
    sim_grid = sim_grid,
    compute_dpit = COMPUTE_DPIT,
    status_results = status_results,
    fit_summary = fit_summary,
    test_results = test_results,
    test_summary = test_summary,
    resid_results = resid_results,
    resid_summary = resid_summary,
    leverage_results = leverage_results,
    leverage_summary = leverage_summary,
    pooled_residual_table = pooled_residual_table,
    aqr_leverage_group_table = aqr_leverage_group_table,
    outlier_detection_summary = outlier_detection_summary
  ),
  file = file.path(OUT_DIR, "ASMBI_revision_glmmTMB_simulation_results.rds")
)

capture.output(
  sessionInfo(),
  file = file.path(OUT_DIR, "sessionInfo.txt")
)

cat("\nDone. Outputs saved in:", normalizePath(OUT_DIR), "\n")