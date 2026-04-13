# ==========================================================
# CCE_fit_sigma_age_logistic.R
#
# Purpose:
#   Reproduce the σθ–age logistic model from public GLODAPv2
#   starting from:
#     - data/Gv2_PAC_age.csv
#     - data/GLODAPv2_stations.csv
#
# Steps:
#   1) Filter GLODAP data:
#        - Year > 2000
#        - Only stations whose exact (cruise, year, Month, Day,
#          latitude, longitude) pairs appear in GLODAPv2_stations.csv
#   2) Compute σθ (sigma0) via TEOS-10 (gsw)
#   3) Build mage_mean from mageF11 and mageF12
#   4) Bin σθ
#   5) Fit logistic model: age = L / (1 + exp(-k * (σθ - x0)))
#
# Outputs:
#   1) output/GLODAPv2_station_check_from_public_data.csv
#   2) output/CCE_sigma_age_binned.csv
#   3) output/CCE_sigma_age_logistic_coefs.rds
#   4) output/CCE_sigma_age_logistic.png
#   5) output/CCE_sigma_age_logistic_residuals.png
#
# Note:
#   - Uses minpack.lm::nlsLM (robust) and gsw (TEOS-10).
#   - Always re-fits the logistic model from the data.
# ==========================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(gridExtra)
})

# ---------- 0. Locate package folders relative to this script ----------

args <- commandArgs(trailingOnly = FALSE)
file_arg <- "--file="
script_path <- NULL

match_idx <- grep(file_arg, args)
if (length(match_idx) > 0) {
  script_path <- sub(file_arg, "", args[match_idx[1]])
} else if (!is.null(sys.frames()[[1]]$ofile)) {
  script_path <- sys.frames()[[1]]$ofile
} else {
  script_path <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
}

script_path <- normalizePath(script_path, winslash = "/", mustWork = FALSE)

if (file.exists(script_path) && !dir.exists(script_path)) {
  scriptDir <- dirname(script_path)
} else {
  scriptDir <- script_path
}

packageDir <- normalizePath(file.path(scriptDir, ".."), winslash = "/", mustWork = FALSE)
dataDir    <- file.path(packageDir, "data")
outputDir  <- file.path(packageDir, "output")

if (!dir.exists(outputDir)) {
  dir.create(outputDir, recursive = TRUE, showWarnings = FALSE)
}

message("Using data directory:   ", normalizePath(dataDir, winslash = "/", mustWork = FALSE))
message("Using output directory: ", normalizePath(outputDir, winslash = "/", mustWork = FALSE))

# ---------- 1. Require additional packages ----------

if (!requireNamespace("minpack.lm", quietly = TRUE)) {
  stop("The package 'minpack.lm' is required. Install with:\n",
       "  install.packages('minpack.lm')\n",
       "and then re-run this script.")
}
if (!requireNamespace("gsw", quietly = TRUE)) {
  stop("The package 'gsw' (TEOS-10) is required. Install with:\n",
       "  install.packages('gsw')\n",
       "and then re-run this script.")
}

# ---------- 2. File names (relative to package folders) ----------

pac_file      <- file.path(dataDir, "Gv2_PAC_age.csv")
stations_file <- file.path(dataDir, "GLODAPv2_stations.csv")

station_check_file <- file.path(outputDir, "GLODAPv2_station_check_from_public_data.csv")
bins_file          <- file.path(outputDir, "CCE_sigma_age_binned.csv")
coef_file          <- file.path(outputDir, "CCE_sigma_age_logistic_coefs.rds")
png_fit            <- file.path(outputDir, "CCE_sigma_age_logistic.png")
png_resid          <- file.path(outputDir, "CCE_sigma_age_logistic_residuals.png")

# ---------- 3. Read input files ----------

if (!file.exists(pac_file)) {
  stop("Could not find input file:\n  ", pac_file)
}
if (!file.exists(stations_file)) {
  stop("Could not find input file:\n  ", stations_file)
}

glo_raw <- read_csv(pac_file, show_col_types = FALSE)
st_raw  <- read_csv(stations_file, show_col_types = FALSE)

message("GLODAP rows in Pacific file: ", nrow(glo_raw))
message("Rows in station mask file:   ", nrow(st_raw))

# ---------- 4. Check required columns ----------

required_glo <- c("cruise", "Year", "Month", "Day",
                  "salinity", "temperature", "pressure",
                  "latitude", "longitude",
                  "mageF11", "mageF12")
missing_glo  <- setdiff(required_glo, names(glo_raw))
if (length(missing_glo) > 0) {
  stop("Missing required columns in Gv2_PAC_age.csv: ",
       paste(missing_glo, collapse = ", "))
}

required_st <- c("cruise", "year", "Month", "Day", "latitude", "longitude")
missing_st  <- setdiff(required_st, names(st_raw))
if (length(missing_st) > 0) {
  stop("GLODAPv2_stations.csv must contain at least columns: ",
       paste(required_st, collapse = ", "),
       "\nCurrently has: ", paste(names(st_raw), collapse = ", "))
}

# ---------- 5. Standardise key fields and coerce numerics ----------

glo <- glo_raw %>%
  mutate(
    cruise      = as.integer(cruise),
    year        = as.integer(Year),
    Month       = as.integer(Month),
    Day         = as.integer(Day),
    salinity    = suppressWarnings(as.numeric(salinity)),
    temperature = suppressWarnings(as.numeric(temperature)),
    pressure    = suppressWarnings(as.numeric(pressure)),
    latitude    = suppressWarnings(as.numeric(latitude)),
    longitude   = suppressWarnings(as.numeric(longitude)),
    mageF11     = suppressWarnings(as.numeric(mageF11)),
    mageF12     = suppressWarnings(as.numeric(mageF12))
  ) %>%
  filter(!is.na(year))

stations <- st_raw %>%
  mutate(
    cruise    = as.integer(cruise),
    year      = as.integer(year),
    Month     = as.integer(Month),
    Day       = as.integer(Day),
    latitude  = suppressWarnings(as.numeric(latitude)),
    longitude = suppressWarnings(as.numeric(longitude))
  ) %>%
  select(cruise, year, Month, Day, latitude, longitude) %>%
  distinct()

# ---------- 6. Apply Year filter and exact station mask ----------

glo_cce_raw <- glo %>%
  filter(year > 2000) %>%
  inner_join(
    stations,
    by = c("cruise", "year", "Month", "Day", "latitude", "longitude")
  )

message("Rows after Year > 2000 + exact station mask: ", nrow(glo_cce_raw))

if (nrow(glo_cce_raw) == 0) {
  stop("No rows remain after applying Year > 2000 and exact station mask.\n",
       "Check that GLODAPv2_stations.csv has matching cruise/year/Month/Day/lat/lon\n",
       "with Gv2_PAC_age.csv.")
}

# ---------- 7. Export diagnostic station summary ----------

station_check <- glo_cce_raw %>%
  group_by(cruise, year, Month, Day, latitude, longitude) %>%
  summarise(
    n_points = n(),
    depth_min = min(pressure, na.rm = TRUE),
    depth_max = max(pressure, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(year, Month, Day, cruise, latitude, longitude)

write_csv(station_check, station_check_file)
message("Exported station summary to: ", normalizePath(station_check_file, winslash = "/", mustWork = FALSE))

# ---------- 8. Compute sigma0 (σθ) using TEOS-10 ----------

SP  <- glo_cce_raw$salinity
t   <- glo_cce_raw$temperature
p   <- glo_cce_raw$pressure
lon <- glo_cce_raw$longitude
lat <- glo_cce_raw$latitude

SA <- gsw::gsw_SA_from_SP(SP, p, lon, lat)
CT <- gsw::gsw_CT_from_t(SA, t, p)
sigma0 <- gsw::gsw_sigma0(SA, CT)

glo_cce_raw$sigma0 <- sigma0

# ---------- 9. Construct mage_mean and QC for age model ----------

glo_cce <- glo_cce_raw %>%
  mutate(
    mageF11 = ifelse(is.infinite(mageF11), NA_real_, mageF11),
    mageF12 = ifelse(is.infinite(mageF12), NA_real_, mageF12),
    mage_mean = ifelse(
      is.finite(mageF11) & is.finite(mageF12),
      (mageF11 + mageF12) / 2,
      NA_real_
    )
  ) %>%
  filter(
    is.finite(mage_mean),
    mage_mean > 0,
    is.finite(sigma0)
  )

message("Rows with valid mage_mean & sigma0 after QC: ", nrow(glo_cce))

if (nrow(glo_cce) == 0) {
  stop("All rows were removed by mage_mean/sigma0 QC.\n",
       "Check mageF11/mageF12 and salinity/temperature/pressure content\n",
       "in Gv2_PAC_age.csv.")
}

# ---------- 10. Bin σθ (sigma0) and compute medians + IQR ----------

bin_w <- 0.05
rng   <- range(glo_cce$sigma0, na.rm = TRUE)
edges <- seq(floor(rng[1]), ceiling(rng[2]), by = bin_w)

binned <- glo_cce %>%
  mutate(bin = cut(sigma0, breaks = edges, include.lowest = TRUE)) %>%
  group_by(bin) %>%
  summarise(
    sigma_mid  = median(sigma0, na.rm = TRUE),
    n          = sum(is.finite(mage_mean)),
    median_age = median(mage_mean, na.rm = TRUE),
    q25        = quantile(mage_mean, 0.25, na.rm = TRUE),
    q75        = quantile(mage_mean, 0.75, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(n > 0)

write_csv(binned, bins_file)
message("Wrote binned σθ–age table to: ", normalizePath(bins_file, winslash = "/", mustWork = FALSE))

# ---------- 11. Helper: estimate starting values for logistic ----------

guess_logistic_start <- function(df) {
  L0 <- max(df$median_age, na.rm = TRUE) * 1.05
  
  qs <- quantile(df$median_age, probs = c(0.2, 0.8), na.rm = TRUE)
  a1 <- as.numeric(qs[1])
  a2 <- as.numeric(qs[2])
  
  i1 <- which.min(abs(df$median_age - a1))
  i2 <- which.min(abs(df$median_age - a2))
  x1 <- df$sigma_mid[i1]
  x2 <- df$sigma_mid[i2]
  y1 <- df$median_age[i1]
  y2 <- df$median_age[i2]
  
  epsL <- 1e-6
  y1 <- min(max(y1, epsL), L0 - epsL)
  y2 <- min(max(y2, epsL), L0 - epsL)
  
  z1 <- log(L0 / y1 - 1)
  z2 <- log(L0 / y2 - 1)
  
  k0  <- (z2 - z1) / (x1 - x2)
  x00 <- -(x1 * z2 - x2 * z1) / (z1 - z2)
  
  list(L = L0, k = k0, x0 = x00)
}

start_vals <- guess_logistic_start(binned)

message(sprintf(
  "Initial guesses for logistic fit: L=%.1f, k=%.3f, x0=%.3f",
  start_vals$L, start_vals$k, start_vals$x0
))

# ---------- 12. Fit logistic model robustly ----------

fit_log <- tryCatch(
  minpack.lm::nlsLM(
    median_age ~ L / (1 + exp(-k * (sigma_mid - x0))),
    data = binned,
    start = start_vals,
    control = minpack.lm::nls.lm.control(maxiter = 500)
  ),
  error = function(e) {
    stop("Logistic fit failed to converge even with robust nlsLM.\n",
         "Error message: ", conditionMessage(e), "\n",
         "Inspect 'CCE_sigma_age_binned.csv' and consider adjusting\n",
         "starting values or binning if you want to experiment further.")
  }
)

coef_log <- coef(fit_log)
saveRDS(coef_log, coef_file)
message("Saved logistic coefficients to: ", normalizePath(coef_file, winslash = "/", mustWork = FALSE))

# ---------- 13. Compute residuals & fit stats ----------

obs   <- binned$median_age
pred  <- with(as.list(coef_log),
              L / (1 + exp(-k * (binned$sigma_mid - x0))))
resid <- obs - pred

SSR  <- sum(resid^2)
SST  <- sum((obs - mean(obs))^2)
R2   <- 1 - SSR / SST
RMSE <- sqrt(mean(resid^2))
MAE  <- mean(abs(resid))
Bias <- mean(resid)

cat("\nLogistic fit parameters (age = L / (1 + exp(-k*(σθ - x0)))):\n")
print(coef_log)
cat(sprintf(
  "\nFit stats:\n  R^2   = %.4f\n  RMSE  = %.2f years\n  MAE   = %.2f years\n  Bias  = %.2f years\n",
  R2, RMSE, MAE, Bias
))

cat("\nExample R helper function with these coefficients:\n")
cat(sprintf(
  "age_from_sigma_log <- function(sig) {\n  %0.1f / (1 + exp(-%0.3f * (sig - %0.3f)))\n}\n",
  coef_log[["L"]], coef_log[["k"]], coef_log[["x0"]]
))
cat("\n")

# ---------- 14. Plots: main fit + residuals ----------

res_df <- binned %>%
  mutate(
    fitted = pred,
    resid  = resid
  )

p_main <- ggplot(binned, aes(x = sigma_mid)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.18) +
  geom_point(aes(y = median_age), size = 1.6) +
  geom_line(aes(y = pred), linetype = "dashed", linewidth = 1) +
  labs(
    x = expression(sigma[theta]),
    y = "Ventilation age (years)",
    title = expression("σ"[theta] * "–age (CCE): binned medians with IQR and logistic fit"),
    subtitle = sprintf("R^2=%.3f, RMSE=%.1f y  |  L=%.1f, k=%.2f, x0=%.3f",
                       R2, RMSE, coef_log[["L"]], coef_log[["k"]], coef_log[["x0"]])
  ) +
  theme_bw()

p_res1 <- ggplot(res_df, aes(x = sigma_mid, y = resid)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point() +
  labs(
    x = expression(sigma[theta]),
    y = "Residual (observed - fitted age, years)",
    title = "Residuals vs σθ"
  ) +
  theme_bw()

p_res2 <- ggplot(res_df, aes(x = resid)) +
  geom_histogram(bins = 20, color = "black", fill = "grey80") +
  labs(
    x = "Residual (years)",
    y = "Count",
    title = "Residual distribution"
  ) +
  theme_bw()

ggsave(png_fit, p_main, width = 7.5, height = 5, dpi = 300)
ggsave(
  png_resid,
  gridExtra::grid.arrange(p_res1, p_res2, ncol = 2),
  width = 9, height = 4, dpi = 300
)

message("Saved main fit plot to:  ", normalizePath(png_fit, winslash = "/", mustWork = FALSE))
message("Saved residual plots to: ", normalizePath(png_resid, winslash = "/", mustWork = FALSE))