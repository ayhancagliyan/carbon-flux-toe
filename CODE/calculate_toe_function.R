# Calculate observational ToE = 2 * N / abs(S).
# N is the SD of the first min(floor(n/2), 10) valid observations.
# Method A uses the full record. Method B uses the observations after the baseline.
# Based on Hawkins and Sutton (2012) and Li et al. (2026).
# Author: Ayhan Cagliyan; University of Wisconsin-Madison.

calculate_toe <- function(y) {

  # Remove missing values.
  total_years      <- length(y)
  valid_idx        <- which(!is.na(y))
  y_clean          <- y[valid_idx]
  valid_years      <- length(y_clean)
  missing_fraction <- (total_years - valid_years) / total_years

  if (valid_years < 6) {
    return(list(
      slope_A=NA, slope_B=NA, baseline_noise=NA,
      ToE_A=NA, ToE_B=NA,
      valid_years=valid_years, baseline_years=NA, signal_years=NA,
      missing_fraction=round(missing_fraction, 3),
      n_missing_base=NA, n_missing_sig=NA,
      p_value_A=NA, p_value_B=NA, trend_sign_A=NA,
      mean_shift=NA, mean_shift_ratio=NA,
      warnings="INSUFFICIENT_DATA"
    ))
  }

  # Define the baseline and signal periods.
  # Use at most 10 valid years for the baseline.
  baseline_years <- min(floor(valid_years / 2), 10)
  signal_years   <- valid_years - baseline_years
  y_baseline     <- y_clean[1:baseline_years]
  y_signal       <- y_clean[(baseline_years + 1):valid_years]
  t_full         <- 1:valid_years
  t_signal       <- (baseline_years + 1):valid_years

  # Calculate baseline variability.
  N <- sd(y_baseline)

  # Estimate the linear trends.
  # Method A: full-record trend.
  fit_A     <- lm(y_clean ~ t_full)
  slope_A   <- coef(fit_A)[2]
  p_value_A <- summary(fit_A)$coefficients[2, 4]

  # Method B: trend after the baseline.
  fit_B     <- lm(y_signal ~ t_signal)
  slope_B   <- coef(fit_B)[2]
  p_value_B <- summary(fit_B)$coefficients[2, 4]

  if (is.na(N) || is.na(slope_A) || is.na(slope_B)) {
    return(list(
      slope_A=NA, slope_B=NA, baseline_noise=NA,
      ToE_A=NA, ToE_B=NA,
      valid_years=valid_years, baseline_years=baseline_years,
      signal_years=signal_years,
      missing_fraction=round(missing_fraction, 3),
      n_missing_base=NA, n_missing_sig=NA,
      p_value_A=NA, p_value_B=NA, trend_sign_A=NA,
      mean_shift=NA, mean_shift_ratio=NA,
      warnings="COMPUTATION_FAILED"
    ))
  }

  # Calculate ToE.
  ToE_A <- ifelse(abs(slope_A) < 0.0001, NA, (2 * N) / abs(slope_A))
  ToE_B <- ifelse(abs(slope_B) < 0.0001, NA, (2 * N) / abs(slope_B))

  # Find the trend direction.
  trend_sign_A <- ifelse(abs(slope_A) < 0.1, "flat",
                         ifelse(slope_A > 0, "positive", "negative"))

  # Flag possible problems.
  warnings <- c()

  if (valid_years      < 10)  warnings <- c(warnings, "LOW_VALID_YEARS")
  if (baseline_years   <  5)  warnings <- c(warnings, "LOW_BASELINE_YEARS")
  if (signal_years     <  5)  warnings <- c(warnings, "LOW_SIGNAL_YEARS")
  if (missing_fraction > 0.2) warnings <- c(warnings, "HIGH_MISSING_FRACTION")

  if (abs(slope_A) < 0.1)                    warnings <- c(warnings, "NEAR_ZERO_SLOPE_A")
  if (!is.na(ToE_A) && ToE_A > 150)          warnings <- c(warnings, "TOE_EXTREME_A")
  if (!is.na(p_value_A) && p_value_A > 0.05) warnings <- c(warnings, "TREND_NOT_SIGNIFICANT_A")

  if (abs(slope_B) < 0.1)                    warnings <- c(warnings, "NEAR_ZERO_SLOPE_B")
  if (!is.na(ToE_B) && ToE_B > 150)          warnings <- c(warnings, "TOE_EXTREME_B")
  if (!is.na(p_value_B) && p_value_B > 0.05) warnings <- c(warnings, "TREND_NOT_SIGNIFICANT_B")

  mean_shift       <- abs(mean(y_signal) - mean(y_baseline))
  mean_shift_ratio <- if (!is.na(N) && N > 0) mean_shift / N else NA
  if (!is.na(mean_shift_ratio) && mean_shift_ratio > 3)
    warnings <- c(warnings, "HIGH_MEAN_SHIFT")
  if ("HIGH_MEAN_SHIFT" %in% warnings && !is.na(p_value_B) && p_value_B > 0.05)
    warnings <- c(warnings, "STRUCTURAL_BREAK_SUSPECT")

  if (total_years > valid_years) {
    missing_idx    <- which(is.na(y))
    half_point     <- floor(total_years / 2)
    n_missing_base <- sum(missing_idx <= half_point)
    n_missing_sig  <- sum(missing_idx >  half_point)
    if (n_missing_base > n_missing_sig) warnings <- c(warnings, "BASELINE_MISSING")
    if (n_missing_sig > n_missing_base) warnings <- c(warnings, "SIGNAL_MISSING")
  } else {
    n_missing_base <- 0
    n_missing_sig  <- 0
  }

  warnings <- unique(warnings)
  if (length(warnings) == 0) warnings <- "NONE"

  # Return the results.
  return(list(
    slope_A          = round(slope_A, 4),
    slope_B          = round(slope_B, 4),
    baseline_noise   = round(N, 4),
    ToE_A            = ifelse(is.na(ToE_A), NA, round(ToE_A, 2)),
    ToE_B            = ifelse(is.na(ToE_B), NA, round(ToE_B, 2)),
    valid_years      = valid_years,
    baseline_years   = baseline_years,
    signal_years     = signal_years,
    missing_fraction = round(missing_fraction, 3),
    n_missing_base   = n_missing_base,
    n_missing_sig    = n_missing_sig,
    p_value_A        = round(p_value_A, 4),
    p_value_B        = round(p_value_B, 4),
    trend_sign_A     = trend_sign_A,
    mean_shift       = round(mean_shift, 4),
    mean_shift_ratio = ifelse(is.na(mean_shift_ratio), NA,
                              round(mean_shift_ratio, 3)),
    warnings         = warnings
  ))
}
