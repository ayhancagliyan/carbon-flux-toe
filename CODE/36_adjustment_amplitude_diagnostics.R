# Check the size of the fitted circulation component.

rm(list = ls())

# 1. PATHS

root <- getwd()

adjusted_dir <- file.path(root, "DATA_INTERMEDIATE", "adjusted_series")
script34_file <- file.path(
  root, "DATA_OUTPUT", "34_noise_signal_decomposition_site_level.csv"
)

site_output_file <- file.path(
  root, "DATA_OUTPUT", "36_adjustment_amplitude_site_level.csv"
)
summary_output_file <- file.path(
  root, "DATA_OUTPUT", "36_adjustment_amplitude_summary.csv"
)
relationship_output_file <- file.path(
  root, "DATA_OUTPUT", "36_adjustment_amplitude_relationships.csv"
)
validation_output_file <- file.path(
  root, "DATA_OUTPUT", "36_adjustment_amplitude_validation.csv"
)

# 2. INPUT CHECKS

if (!dir.exists(adjusted_dir)) {
  stop(paste("Adjusted-series directory not found:", adjusted_dir))
}

if (!file.exists(script34_file)) {
  stop(paste("Required Script 34 output not found:", script34_file))
}

# 3. HELPER FUNCTIONS

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  sd(x)
}

safe_var <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  var(x)
}

safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  if (sd(x[ok]) == 0 || sd(y[ok]) == 0) return(NA_real_)
  cor(x[ok], y[ok])
}

safe_ratio <- function(numerator, denominator) {
  if (!is.finite(numerator) || !is.finite(denominator) || denominator == 0) {
    return(NA_real_)
  }
  numerator / denominator
}

safe_percent_reduction <- function(raw_value, adjusted_value) {
  if (!is.finite(raw_value) || !is.finite(adjusted_value) || raw_value == 0) {
    return(NA_real_)
  }
  100 * (raw_value - adjusted_value) / raw_value
}

safe_stat <- function(x, fun, ...) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  fun(x, ...)
}

safe_test <- function(x, y, method = "pearson") {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3 || sd(x[ok]) == 0 || sd(y[ok]) == 0) {
    return(c(estimate = NA_real_, p_value = NA_real_, n = sum(ok)))
  }
  test <- suppressWarnings(cor.test(x[ok], y[ok], method = method, exact = FALSE))
  c(estimate = unname(test$estimate), p_value = test$p.value, n = sum(ok))
}

get_numeric_column <- function(dat, column_name) {
  if (!column_name %in% names(dat)) {
    return(rep(NA_real_, nrow(dat)))
  }
  suppressWarnings(as.numeric(dat[[column_name]]))
}

round_numeric_columns <- function(dat, digits = 6) {
  numeric_columns <- vapply(dat, is.numeric, logical(1))
  dat[numeric_columns] <- lapply(dat[numeric_columns], round, digits = digits)
  dat
}

# 4. LOAD SCRIPT 34 SITE-LEVEL RESULTS

s34 <- read.csv(script34_file, stringsAsFactors = FALSE)

required_columns <- c(
  "site_id", "variable", "group", "analysis_pool",
  "adjustment_status", "adjustment_R2",
  "adjustment_applied_from_series", "paired_after_final_filter",
  "raw_noise", "adjusted_noise", "noise_percent_reduction"
)

missing_columns <- setdiff(required_columns, names(s34))
if (length(missing_columns) > 0) {
  stop(
    paste(
      "Required column(s) missing from Script 34 output:",
      paste(missing_columns, collapse = ", ")
    )
  )
}

analysis_rows <- s34[
  s34$analysis_pool == "Primary_A-C" &
    s34$paired_after_final_filter &
    s34$adjustment_applied_from_series,
  ,
  drop = FALSE
]

if (nrow(analysis_rows) == 0) {
  stop("No Primary A-C adjustment-applied observations were found.")
}

# 5. SITE-LEVEL AMPLITUDE DIAGNOSTICS

site_results <- vector("list", nrow(analysis_rows))

for (i in seq_len(nrow(analysis_rows))) {

  row_i <- analysis_rows[i, , drop = FALSE]
  site_id <- as.character(row_i$site_id)
  flux <- as.character(row_i$variable)

  series_file <- file.path(
    adjusted_dir,
    paste0(site_id, "_adjusted_series.csv")
  )

  if (!file.exists(series_file)) {
    warning(paste("Adjusted-series file not found for", site_id))
    next
  }

  dat <- read.csv(series_file, stringsAsFactors = FALSE)

  raw <- get_numeric_column(dat, paste0(flux, "_raw"))
  adjusted <- get_numeric_column(dat, paste0(flux, "_adj"))
  circ <- get_numeric_column(dat, paste0(flux, "_circ"))
  year <- get_numeric_column(dat, "YEAR")

  ok <- is.finite(raw) & is.finite(adjusted) & is.finite(circ)

  raw <- raw[ok]
  adjusted <- adjusted[ok]
  circ <- circ[ok]
  year <- year[ok]

  n <- length(raw)

  if (n < 3) {
    warning(paste("Too few valid observations for", site_id, flux))
    next
  }

  # Exact detrending convention used in Script 02.
  raw_anomaly <- residuals(lm(raw ~ seq_along(raw)))

  raw_anomaly_sd <- safe_sd(raw_anomaly)
  circ_sd_full <- safe_sd(circ)
  adjusted_anomaly <- residuals(lm(adjusted ~ seq_along(adjusted)))
  adjusted_anomaly_sd <- safe_sd(adjusted_anomaly)

  amplitude_ratio_full <- safe_ratio(circ_sd_full, raw_anomaly_sd)
  circulation_variance_fraction_full <- amplitude_ratio_full^2
  raw_circ_correlation_full <- safe_cor(raw_anomaly, circ)
  calculated_r2_full <- raw_circ_correlation_full^2

  # Baseline definition used by calculate_toe().
  baseline_n <- min(floor(n / 2), 10)
  baseline_idx <- seq_len(baseline_n)

  raw_baseline <- raw[baseline_idx]
  adjusted_baseline <- adjusted[baseline_idx]
  circ_baseline <- circ[baseline_idx]
  baseline_year_start <- min(year[baseline_idx], na.rm = TRUE)
  baseline_year_end <- max(year[baseline_idx], na.rm = TRUE)

  raw_sd_baseline <- safe_sd(raw_baseline)
  adjusted_sd_baseline <- safe_sd(adjusted_baseline)
  circ_sd_baseline <- safe_sd(circ_baseline)

  amplitude_ratio_baseline <- safe_ratio(circ_sd_baseline, raw_sd_baseline)
  circulation_variance_fraction_baseline <- amplitude_ratio_baseline^2
  raw_circ_correlation_baseline <- safe_cor(raw_baseline, circ_baseline)

  observed_variance_ratio_baseline <- safe_ratio(
    safe_var(adjusted_baseline),
    safe_var(raw_baseline)
  )

  # Var(raw - circ) / Var(raw), reconstructed from variance and covariance.
  raw_var_baseline <- safe_var(raw_baseline)
  circ_var_baseline <- safe_var(circ_baseline)
  covariance_baseline <- if (
    sum(is.finite(raw_baseline) & is.finite(circ_baseline)) >= 2
  ) {
    cov(raw_baseline, circ_baseline, use = "complete.obs")
  } else {
    NA_real_
  }

  reconstructed_variance_ratio_baseline <- if (
    is.finite(raw_var_baseline) && raw_var_baseline > 0 &&
    is.finite(circ_var_baseline) && is.finite(covariance_baseline)
  ) {
    (raw_var_baseline + circ_var_baseline - 2 * covariance_baseline) /
      raw_var_baseline
  } else {
    NA_real_
  }

  noise_reduction_from_series <- safe_percent_reduction(
    raw_sd_baseline,
    adjusted_sd_baseline
  )

  site_results[[i]] <- data.frame(
    site_id = site_id,
    variable = flux,
    group = as.character(row_i$group),
    n_valid_years = n,
    baseline_n = baseline_n,
    baseline_year_start = baseline_year_start,
    baseline_year_end = baseline_year_end,
    archived_adjustment_R2 = as.numeric(row_i$adjustment_R2),
    calculated_R2_full = calculated_r2_full,
    raw_anomaly_sd_full = raw_anomaly_sd,
    circulation_sd_full = circ_sd_full,
    adjusted_anomaly_sd_full = adjusted_anomaly_sd,
    amplitude_ratio_full = amplitude_ratio_full,
    circulation_variance_fraction_full = circulation_variance_fraction_full,
    raw_circ_correlation_full = raw_circ_correlation_full,
    raw_sd_baseline = raw_sd_baseline,
    circulation_sd_baseline = circ_sd_baseline,
    adjusted_sd_baseline = adjusted_sd_baseline,
    amplitude_ratio_baseline = amplitude_ratio_baseline,
    circulation_variance_fraction_baseline =
      circulation_variance_fraction_baseline,
    raw_circ_correlation_baseline = raw_circ_correlation_baseline,
    observed_variance_ratio_baseline = observed_variance_ratio_baseline,
    reconstructed_variance_ratio_baseline =
      reconstructed_variance_ratio_baseline,
    noise_percent_reduction_script34 =
      as.numeric(row_i$noise_percent_reduction),
    noise_percent_reduction_from_series = noise_reduction_from_series,
    stringsAsFactors = FALSE
  )
}

site_results <- site_results[!vapply(site_results, is.null, logical(1))]

if (length(site_results) == 0) {
  stop("No amplitude diagnostics were produced.")
}

site_results <- do.call(rbind, site_results)

# 6. SUMMARY BY FLUX

fluxes <- c("NEE", "GPP", "RECO")
summary_list <- list()

for (flux in fluxes) {

  x <- site_results[site_results$variable == flux, , drop = FALSE]
  if (nrow(x) == 0) next

  summary_list[[flux]] <- data.frame(
    variable = flux,
    n = nrow(x),
    amplitude_ratio_full_mean =
      safe_stat(x$amplitude_ratio_full, mean),
    amplitude_ratio_full_median =
      safe_stat(x$amplitude_ratio_full, median),
    amplitude_ratio_full_Q25 =
      safe_stat(x$amplitude_ratio_full, quantile, probs = 0.25, names = FALSE),
    amplitude_ratio_full_Q75 =
      safe_stat(x$amplitude_ratio_full, quantile, probs = 0.75, names = FALSE),
    amplitude_ratio_full_min =
      safe_stat(x$amplitude_ratio_full, min),
    amplitude_ratio_full_max =
      safe_stat(x$amplitude_ratio_full, max),
    circulation_variance_fraction_full_median =
      safe_stat(x$circulation_variance_fraction_full, median),
    amplitude_ratio_baseline_mean =
      safe_stat(x$amplitude_ratio_baseline, mean),
    amplitude_ratio_baseline_median =
      safe_stat(x$amplitude_ratio_baseline, median),
    amplitude_ratio_baseline_Q25 =
      safe_stat(x$amplitude_ratio_baseline, quantile, probs = 0.25, names = FALSE),
    amplitude_ratio_baseline_Q75 =
      safe_stat(x$amplitude_ratio_baseline, quantile, probs = 0.75, names = FALSE),
    baseline_correlation_median =
      safe_stat(x$raw_circ_correlation_baseline, median),
    observed_variance_ratio_baseline_median =
      safe_stat(x$observed_variance_ratio_baseline, median),
    noise_percent_reduction_median =
      safe_stat(x$noise_percent_reduction_from_series, median),
    noise_percent_reduction_mean =
      safe_stat(x$noise_percent_reduction_from_series, mean),
    amplitude_ratio_full_below_0.05_n =
      sum(x$amplitude_ratio_full < 0.05, na.rm = TRUE),
    amplitude_ratio_full_below_0.10_n =
      sum(x$amplitude_ratio_full < 0.10, na.rm = TRUE),
    amplitude_ratio_full_below_0.20_n =
      sum(x$amplitude_ratio_full < 0.20, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

summary_results <- do.call(rbind, summary_list)
rownames(summary_results) <- NULL

# 7. RELATIONSHIP TESTS

relationship_list <- list()

for (flux in fluxes) {

  x <- site_results[site_results$variable == flux, , drop = FALSE]
  if (nrow(x) == 0) next

  tests <- list(
    full_amplitude_vs_noise_reduction = list(
      predictor = x$amplitude_ratio_full,
      response = x$noise_percent_reduction_from_series
    ),
    baseline_amplitude_vs_noise_reduction = list(
      predictor = x$amplitude_ratio_baseline,
      response = x$noise_percent_reduction_from_series
    ),
    baseline_correlation_vs_noise_reduction = list(
      predictor = x$raw_circ_correlation_baseline,
      response = x$noise_percent_reduction_from_series
    )
  )

  for (test_name in names(tests)) {

    predictor <- tests[[test_name]]$predictor
    response <- tests[[test_name]]$response

    pearson <- safe_test(predictor, response, method = "pearson")
    spearman <- safe_test(predictor, response, method = "spearman")

    relationship_list[[paste(flux, test_name, sep = "_")]] <- data.frame(
      variable = flux,
      relationship = test_name,
      n = as.numeric(pearson["n"]),
      pearson_r = as.numeric(pearson["estimate"]),
      pearson_p = as.numeric(pearson["p_value"]),
      spearman_rho = as.numeric(spearman["estimate"]),
      spearman_p = as.numeric(spearman["p_value"]),
      stringsAsFactors = FALSE
    )
  }
}

relationship_results <- do.call(rbind, relationship_list)
rownames(relationship_results) <- NULL

# 8. VALIDATION

validation_list <- list()

for (flux in fluxes) {

  x <- site_results[site_results$variable == flux, , drop = FALSE]
  if (nrow(x) == 0) next

  validation_list[[flux]] <- data.frame(
    variable = flux,
    n = nrow(x),
    max_abs_R2_difference = safe_stat(
      abs(x$archived_adjustment_R2 - x$calculated_R2_full), max
    ),
    max_abs_noise_reduction_difference = safe_stat(
      abs(
        x$noise_percent_reduction_script34 -
          x$noise_percent_reduction_from_series
      ),
      max
    ),
    max_abs_variance_identity_residual = safe_stat(
      abs(
        x$observed_variance_ratio_baseline -
          x$reconstructed_variance_ratio_baseline
      ),
      max
    ),
    stringsAsFactors = FALSE
  )
}

validation_results <- do.call(rbind, validation_list)
rownames(validation_results) <- NULL

# 9. SAVE OUTPUTS

site_results <- round_numeric_columns(site_results, 8)
summary_results <- round_numeric_columns(summary_results, 8)
relationship_results <- round_numeric_columns(relationship_results, 8)
validation_results <- round_numeric_columns(validation_results, 8)

write.csv(site_results, site_output_file, row.names = FALSE)
write.csv(summary_results, summary_output_file, row.names = FALSE)
write.csv(relationship_results, relationship_output_file, row.names = FALSE)
write.csv(validation_results, validation_output_file, row.names = FALSE)

# 10. CONSOLE OUTPUT

cat("\n============================================================\n")
cat("36 ADJUSTMENT AMPLITUDE DIAGNOSTICS COMPLETED\n")
cat("============================================================\n")

cat("\nPrimary A-C adjustment-applied observations:", nrow(site_results), "\n")

cat("\nAmplitude and baseline-noise summary:\n")
print(
  summary_results[
    ,
    c(
      "variable", "n",
      "amplitude_ratio_full_median",
      "circulation_variance_fraction_full_median",
      "amplitude_ratio_baseline_median",
      "baseline_correlation_median",
      "noise_percent_reduction_median",
      "amplitude_ratio_full_below_0.10_n"
    )
  ]
)

cat("\nRelationships with baseline noise reduction:\n")
print(relationship_results)

cat("\nValidation checks:\n")
print(validation_results)

cat("\nOutputs saved to:\n")
cat(site_output_file, "\n")
cat(summary_output_file, "\n")
cat(relationship_output_file, "\n")
cat(validation_output_file, "\n")
cat("\nDONE.\n")
