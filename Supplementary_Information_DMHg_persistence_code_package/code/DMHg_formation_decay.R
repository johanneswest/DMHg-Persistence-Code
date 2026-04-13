# ==========================================================
# DMHg_Formation_Decay_Model.R
#
# PURPOSE
#   (1) Apply a single, pre-specified global data filter.
#   (2) Estimate P:Hg ratio from depth-integrated inventories (P and THg).
#   (3) Fit remineralized P as P = b0 + b1 * ln(age) using ONLY global filters.
#   (4) Fit a mechanistic DMHg formation–decay model (M0 = 0) driven by dP/da.
#
# INPUT
#   - DMHg_Formation_Decay_Input.csv  (in working directory)
#
# OUTPUTS (written to working directory by default)
#   - PHg_ratio_lowerbound_diagnostics.csv
#
# NOTES
#   - No "rows used" CSVs are produced.
#   - No objects are assigned into .GlobalEnv.
#   - All key fitted parameters are printed together at the end in a single summary block.
#
# RETURN VALUE (invisible)
#   A named list with fitted parameters, diagnostics, and key intermediate objects.
# ==========================================================

# ----------------------------
# 0) Housekeeping
# ----------------------------
try(graphics.off(), silent = TRUE)
try({ while (grDevices::dev.cur() > 1) grDevices::dev.off() }, silent = TRUE)

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(purrr)
  library(glue)
  library(digest)
})

# ----------------------------
# 1) User parameters (single source of truth)
# ----------------------------
PARAM <- list(
  input_csv = "DMHg_Formation_Decay_Input.csv",
  
  # Global filters (applied everywhere)
  depth_min_m = 60,
  deep_cut_m  = 1200,
  drop_stns   = c(4, 5, 6),
  
  # P:Hg inventory integration settings
  phg = list(
    lower_bounds_m = seq(300, 800, by = 50),
    main_lower_bound_m = 500,
    loess_span = 0.75,
    zgrid_n = 600,
    diag_csv = "PHg_ratio_lowerbound_diagnostics.csv"
  ),
  
  # Mechanistic fit settings (log-parameterized + multi-start)
  mech = list(
    use_huber = TRUE,
    huber_delta = 0.5,
    ridge_wt = 1e-10,
    n_starts = 12,
    seed = 42,
    optim_maxit = 4000,
    optim_reltol = 1e-10,
    # starting center (in linear units, will be log-transformed)
    start_center = list(km_day = 0.003, kd_day = 1e-5, tau_yr = 0.5, alpha = 1.0),
    # sd of random perturbations in log-space
    start_sd = c(log_km = 0.8, log_kd = 1.2, log_tau = 0.8, log_alpha = 0.5)
  ),
  
  # Messaging (keep quiet; final summary is always printed)
  verbose = FALSE
)

# ----------------------------
# 2) Helpers
# ----------------------------
fmt <- function(x, d = 6) formatC(x, format = "fg", digits = d, flag = "#")

msg <- function(...) {
  if (isTRUE(PARAM$verbose)) message(...)
}

stop_if_missing <- function(cols, df_names) {
  miss <- setdiff(cols, df_names)
  if (length(miss) > 0) {
    stop(
      "Missing required columns:\n  ", paste(miss, collapse = ", "),
      "\nColumns present:\n  ", paste(df_names, collapse = ", ")
    )
  }
}

std_names <- function(x) {
  x |>
    str_replace_all("\\s+", "_") |>
    str_replace_all("µ", "u") |>
    str_replace_all("\\(|\\)", "") |>
    str_replace_all("[/-]", "_")
}

parse_station_num <- function(x) {
  out  <- suppressWarnings(as.numeric(str_extract(as.character(x), "\\d+")))
  out2 <- suppressWarnings(as.numeric(as.character(x)))
  ifelse(is.na(out), out2, out)
}

trapz <- function(x, y) {
  if (length(x) < 2) return(NA_real_)
  o <- order(x)
  x <- x[o]; y <- y[o]
  sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2, na.rm = TRUE)
}

loess_predict_safe <- function(x, y, xout, span = 0.75) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  if (length(unique(x)) < 5) return(rep(NA_real_, length(xout)))
  fit <- try(stats::loess(y ~ x, span = span, degree = 2, family = "gaussian"), silent = TRUE)
  if (inherits(fit, "try-error")) return(rep(NA_real_, length(xout)))
  as.numeric(stats::predict(fit, newdata = xout))
}

# Unit conversion: 1 pM = 1e-6 µM
PM_TO_UM <- 1e-6

# NOTE: No "rows used" CSVs are exported.
compute_PHg_ratio_from_lower_bound <- function(df_in, lower_bound_m, span_val, zgrid_n) {
  dat <- df_in %>%
    filter(is.finite(Depth_m), is.finite(P_uM), is.finite(THg_pM)) %>%
    filter(Depth_m >= lower_bound_m) %>%
    arrange(Depth_m)
  
  if (nrow(dat) < 6) stop("Not enough rows for P:Hg integration after lower bound (need >= 6).")
  
  zgrid <- seq(min(dat$Depth_m), max(dat$Depth_m), length.out = zgrid_n)
  
  P_smooth_uM   <- loess_predict_safe(dat$Depth_m, dat$P_uM, zgrid, span = span_val)
  THg_smooth_uM <- loess_predict_safe(dat$Depth_m, dat$THg_pM * PM_TO_UM, zgrid, span = span_val)
  
  invP_uM_m  <- trapz(zgrid, P_smooth_uM)
  invHg_uM_m <- trapz(zgrid, THg_smooth_uM)
  
  PHG_RATIO <- invP_uM_m / invHg_uM_m
  
  list(
    PHG_RATIO  = PHG_RATIO,
    invP_uM_m  = invP_uM_m,
    invHg_uM_m = invHg_uM_m,
    n          = nrow(dat),
    lb         = lower_bound_m
  )
}

huber_loss <- function(res, delta) {
  a <- abs(res)
  mean(ifelse(a <= delta, 0.5 * res^2, delta * (a - 0.5 * delta)), na.rm = TRUE)
}

# ----------------------------
# 3) Read input + normalize columns
# ----------------------------
if (!file.exists(PARAM$input_csv)) {
  stop("Input file not found in working directory:\n  ", getwd(), "\nExpected:\n  ", PARAM$input_csv)
}

raw <- readr::read_csv(PARAM$input_csv, show_col_types = FALSE)
names(raw) <- std_names(names(raw))

required <- c("Station", "DMHg_pM", "Remineralized_P_uM", "Modeled_age_years", "Depth_m", "THg_pM")
stop_if_missing(required, names(raw))

df <- raw %>%
  transmute(
    Station_raw = .data[["Station"]],
    Station_num = parse_station_num(.data[["Station"]]),
    Depth_m     = suppressWarnings(as.numeric(.data[["Depth_m"]])),
    age_years   = suppressWarnings(as.numeric(.data[["Modeled_age_years"]])),
    P_uM        = suppressWarnings(as.numeric(.data[["Remineralized_P_uM"]])),
    THg_pM      = suppressWarnings(as.numeric(.data[["THg_pM"]])),
    DMHg_pM     = suppressWarnings(as.numeric(.data[["DMHg_pM"]]))
  )

# ----------------------------
# 4) Global filter (single source of truth)
# ----------------------------
df_all <- df %>%
  filter(is.finite(Depth_m), Depth_m > PARAM$depth_min_m) %>%
  filter(!(Depth_m > PARAM$deep_cut_m & Station_num %in% PARAM$drop_stns)) %>%
  filter(is.finite(age_years))

if (nrow(df_all) < 10) stop("Too few rows after global filters.")

# ----------------------------
# 5) P:Hg ratio from depth-integrated inventories
# ----------------------------
PHG_diag <- map_dfr(PARAM$phg$lower_bounds_m, function(lb) {
  out <- try(
    compute_PHg_ratio_from_lower_bound(
      df_in         = df_all,
      lower_bound_m = lb,
      span_val      = PARAM$phg$loess_span,
      zgrid_n       = PARAM$phg$zgrid_n
    ),
    silent = TRUE
  )
  
  if (inherits(out, "try-error")) {
    tibble(lower_bound_m = lb,
           PHG_RATIO = NA_real_,
           invP_uM_m = NA_real_,
           invHg_uM_m = NA_real_,
           n = NA_integer_)
  } else {
    tibble(lower_bound_m = out$lb,
           PHG_RATIO = out$PHG_RATIO,
           invP_uM_m = out$invP_uM_m,
           invHg_uM_m = out$invHg_uM_m,
           n = out$n)
  }
})

readr::write_csv(PHG_diag, PARAM$phg$diag_csv)

PHG_mod <- compute_PHg_ratio_from_lower_bound(
  df_in         = df_all,
  lower_bound_m = PARAM$phg$main_lower_bound_m,
  span_val      = PARAM$phg$loess_span,
  zgrid_n       = PARAM$phg$zgrid_n
)

PHG_RATIO <- PHG_mod$PHG_RATIO
if (!is.finite(PHG_RATIO) || PHG_RATIO <= 0) stop("Computed PHG_RATIO is not finite/positive.")

# Convert P-derivative to Hg production scaling:
#  P_to_Hg (pmol Hg per µmol P) = 1e6 / (molar P/Hg)
P_to_Hg_pmol_per_umol <- 1e6 / PHG_RATIO

# ----------------------------
# 6) P_remin ~ ln(age) using ONLY global filters
# ----------------------------
df_P <- df_all %>%
  filter(is.finite(age_years), age_years > 0, is.finite(P_uM)) %>%
  transmute(
    Station  = Station_num,
    Depth_m  = Depth_m,
    age_years = age_years,
    P_remin  = P_uM
  ) %>%
  arrange(age_years)

if (nrow(df_P) < 3) stop("Too few rows for P–age fit after global filters.")

P_fit_sub <- df_P
fitP <- stats::lm(P_remin ~ log(age_years), data = P_fit_sub)

b0    <- unname(stats::coef(fitP)[1])
b1    <- unname(stats::coef(fitP)[2])
R2P   <- summary(fitP)$r.squared
rmseP <- sqrt(mean(stats::residuals(fitP)^2, na.rm = TRUE))

checksumP <- digest(P_fit_sub %>% select(age_years, P_remin) %>% arrange(age_years))

# ----------------------------
# 7) Mechanistic DMHg model fit (M0 = 0)
# ----------------------------
df_mech <- df_all %>%
  filter(is.finite(age_years), age_years > 0,
         is.finite(P_uM),
         is.finite(DMHg_pM), DMHg_pM > 0) %>%
  transmute(
    age_years = age_years,
    P_remin   = P_uM,
    DMHg      = DMHg_pM
  ) %>%
  arrange(age_years)

if (nrow(df_mech) < 10) stop("Too few rows for mechanistic DMHg fit (need >= 10).")

age_all <- df_mech$age_years
obs_all <- df_mech$DMHg

# P(age) = b0 + b1 ln(age)  => dP/da = b1/age
# Regularized driver used here: dP/da = b1/(age + tau)
dP_da <- function(age, tau_yr) b1 / (age + tau_yr)  # µM / yr

hg_rate_year <- function(age, tau_yr, alpha) {
  # pmol Hg / L / yr
  alpha * P_to_Hg_pmol_per_umol * dP_da(age, tau_yr)
}

simulate_DMHg <- function(age, km_day, kd_day, tau_yr, alpha) {
  km_yr <- km_day * 365.25
  kd_yr <- kd_day * 365.25
  rate  <- hg_rate_year(age, tau_yr, alpha)
  
  n <- length(age)
  M <- numeric(n); M[1] <- 0
  
  for (i in 2:n) {
    dt <- age[i] - age[i - 1]
    if (!is.finite(dt) || dt < 0) return(rep(NA_real_, n))
    
    s_avg <- 0.5 * (rate[i - 1] + rate[i]) * km_yr
    
    if (kd_yr != 0) {
      decay <- exp(-kd_yr * dt)
      M[i]  <- M[i - 1] * decay + s_avg * (1 - decay) / kd_yr
    } else {
      M[i]  <- M[i - 1] + s_avg * dt
    }
    
    if (!is.finite(M[i])) return(rep(NA_real_, n))
  }
  
  M
}

use_huber   <- isTRUE(PARAM$mech$use_huber)
huber_delta <- PARAM$mech$huber_delta
ridge_wt    <- PARAM$mech$ridge_wt

obj_theta <- function(theta) {
  km_day <- exp(theta[1])
  kd_day <- exp(theta[2])
  tau_yr <- exp(theta[3])
  alpha  <- exp(theta[4])
  
  pred <- simulate_DMHg(age_all, km_day, kd_day, tau_yr, alpha)
  if (any(!is.finite(pred))) return(1e12)
  
  res <- obs_all - pred
  data_term <- if (use_huber) huber_loss(res, huber_delta) else sqrt(mean(res^2, na.rm = TRUE))
  data_term + ridge_wt * sum(theta^2)
}

# Multi-start optimization
set.seed(PARAM$mech$seed)

center_lin <- PARAM$mech$start_center
center <- c(
  log_km    = log(center_lin$km_day),
  log_kd    = log(center_lin$kd_day),
  log_tau   = log(center_lin$tau_yr),
  log_alpha = log(center_lin$alpha)
)

starts <- replicate(
  PARAM$mech$n_starts,
  center + rnorm(4, sd = PARAM$mech$start_sd)
)

run_one <- function(th0) {
  stats::optim(
    par = th0,
    fn  = obj_theta,
    method = "BFGS",
    control = list(maxit = PARAM$mech$optim_maxit, reltol = PARAM$mech$optim_reltol)
  )
}

fits <- apply(starts, 2, run_one)
vals <- sapply(fits, `[[`, "value")
best <- fits[[which.min(vals)]]

theta_hat <- best$par

km_day <- exp(theta_hat[1])
kd_day <- exp(theta_hat[2])
tau    <- exp(theta_hat[3])
alpha  <- exp(theta_hat[4])

pred_all <- simulate_DMHg(age_all, km_day, kd_day, tau, alpha)
rmse <- sqrt(mean((obs_all - pred_all)^2, na.rm = TRUE))
r2   <- 1 - sum((obs_all - pred_all)^2, na.rm = TRUE) / sum((obs_all - mean(obs_all))^2, na.rm = TRUE)

t_half_label <- if (is.finite(kd_day) && kd_day > 0) {
  t_days  <- log(2) / kd_day
  t_years <- t_days / 365.25
  glue("{signif(t_days,4)} d (~{signif(t_years,4)} yr)")
} else if (is.finite(kd_day) && kd_day == 0) {
  "infinite (kd = 0)"
} else {
  "NA"
}

# ----------------------------
# 8) Return all parameters/objects as a single list
# ----------------------------
out <- list(
  PARAM = PARAM,
  
  # filtered datasets
  df_all  = df_all,
  df_P    = df_P,
  df_mech = df_mech,
  
  # P:Hg inventory outputs
  PHG_diag = PHG_diag,
  PHG_mod  = PHG_mod,
  PHG_RATIO = PHG_RATIO,
  P_to_Hg_pmol_per_umol = P_to_Hg_pmol_per_umol,
  
  # P-fit outputs
  fitP = fitP,
  b0 = b0,
  b1 = b1,
  R2P = R2P,
  rmseP = rmseP,
  checksumP = checksumP,
  P_fit_sub = P_fit_sub,
  
  # Mechanistic fit outputs
  km_day = km_day,
  kd_day = kd_day,
  tau = tau,
  alpha = alpha,
  r2 = r2,
  rmse = rmse,
  t_half_label = t_half_label,
  
  # Predictions on training ages
  age_all = age_all,
  obs_all = obs_all,
  pred_all = pred_all,
  
  # Optimization diagnostics
  optim_best = best,
  optim_values = vals
)

# ==========================================================
# FINAL MODEL SUMMARY (single consolidated block)
# ==========================================================
cat("\n============================================================\n")
cat("DMHg FORMATION–DECAY MODEL SUMMARY\n")
cat("============================================================\n\n")

# (1) Global data selection
cat("GLOBAL DATA FILTERS\n")
cat(glue("  Depth > {PARAM$depth_min_m} m\n"))
cat(glue("  Exclude stations {paste(PARAM$drop_stns, collapse = ', ')} when Depth > {PARAM$deep_cut_m} m\n"))
cat(glue("  Rows retained: {nrow(df_all)}\n"))
cat(glue("  Depth range (m): {fmt(min(df_all$Depth_m, na.rm=TRUE),4)} – {fmt(max(df_all$Depth_m, na.rm=TRUE),4)}\n"))
cat(glue("  Age range (yr):  {fmt(min(df_all$age_years, na.rm=TRUE),6)} – {fmt(max(df_all$age_years, na.rm=TRUE),6)}\n\n"))

# (2) P:Hg inventory-derived ratio
cat("P:Hg INVENTORY INTEGRATION\n")
cat(glue("  Lower integration bound: {PARAM$phg$main_lower_bound_m} m\n"))
cat(glue("  Rows used: {PHG_mod$n}\n"))
cat(glue("  Integrated P inventory (µM·m):  {fmt(PHG_mod$invP_uM_m, 6)}\n"))
cat(glue("  Integrated Hg inventory (µM·m): {fmt(PHG_mod$invHg_uM_m, 6)}\n"))
cat(glue("  PHG_RATIO (molar P/Hg):         {fmt(PHG_RATIO, 8)}\n"))
cat(glue("  P→Hg scaling (pmol Hg per µmol P): {fmt(P_to_Hg_pmol_per_umol, 6)}\n\n"))

# (3) Remineralized P vs age regression
cat("REMINERALIZED P–AGE REGRESSION\n")
cat("  Model:  P_remin = b0 + b1 · ln(age)\n")
cat(glue("  Rows used: {nrow(P_fit_sub)}\n"))
cat(glue("  Age range (yr): {fmt(min(P_fit_sub$age_years),6)} – {fmt(max(P_fit_sub$age_years),6)}\n"))
cat(glue("  b0 (intercept): {format(b0, digits = 12)}\n"))
cat(glue("  b1 (slope):     {format(b1, digits = 12)}\n"))
cat(glue("  R²:             {sprintf('%.6f', R2P)}\n"))
cat(glue("  RMSE (µM):      {fmt(rmseP, 6)}\n"))
cat(glue("  Checksum(age,P): {checksumP}\n\n"))

# (4) Mechanistic DMHg formation–decay model
cat("MECHANISTIC DMHg FORMATION–DECAY MODEL (M0 = 0)\n")
cat("  Driver:  dP/da = b1 / (age + τ)\n")
cat("  Source:  α · (P→Hg) · dP/da\n")
cat("  Loss:    first-order decay kd\n")
cat(glue("  Rows used: {nrow(df_mech)}\n"))
cat(glue("  km (d⁻¹):  {fmt(km_day, 6)}\n"))
cat(glue("  kd (d⁻¹):  {fmt(kd_day, 8)}\n"))
cat(glue("  τ  (yr):   {fmt(tau, 6)}\n"))
cat(glue("  α  (–):    {fmt(alpha, 6)}\n"))
cat(glue("  R²:        {sprintf('%.6f', r2)}\n"))
cat(glue("  RMSE (pM): {fmt(rmse, 6)}\n"))
cat(glue("  DMHg half-life: {t_half_label}\n\n"))

cat("============================================================\n")
cat("END OF MODEL SUMMARY\n")
cat("============================================================\n\n")

invisible(out)

# Example usage:
# params <- source("DMHg_Formation_Decay_Model.R")$value
# str(params)
