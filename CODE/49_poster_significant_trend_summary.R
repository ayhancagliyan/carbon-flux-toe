# Summarize sites with significant trends.

rm(list = ls())

root <- file.path(getwd(), "DATA_OUTPUT")

# 1. Load files

decomp <- read.csv(
  file.path(root, "34_noise_signal_decomposition_site_level.csv"),
  stringsAsFactors = FALSE
)

slopes <- read.csv(
  file.path(root, "15_site_level_slopes.csv"),
  stringsAsFactors = FALSE
)

toe <- read.csv(
  file.path(root, "04_toe_results_filtered.csv"),
  stringsAsFactors = FALSE
)

# 2. Check required columns

required_slope_cols <- c(
  "site_id",
  "variable",
  "slope",
  "p_value"
)

if (!all(required_slope_cols %in% names(slopes))) {
  stop("Required columns are missing from 15_site_level_slopes.csv")
}

# 3. Merge trend significance with final decomposition pool

dat <- merge(
  decomp,
  slopes[, c(
    "site_id",
    "variable",
    "slope",
    "p_value",
    "significant_p_lt_0_05",
    "trend_direction"
  )],
  by = c("site_id", "variable"),
  all.x = TRUE
)

# 4. Final analysis pool
#
# Primary Groups A-C
# Final ToE filtering retained
# Dynamical adjustment actually applied
# Raw long-term trend significant at p < 0.05

sig <- dat[
  dat$analysis_pool == "Primary_A-C" &
    dat$paired_after_final_filter == TRUE &
    dat$adjustment_status == "adjusted" &
    !is.na(dat$p_value) &
    dat$p_value < 0.05,
]

# 5. Number of significant sites

cat("\nSIGNIFICANT-TREND SITE COUNTS\n")
cat("=================================\n")

print(
  table(sig$variable)
)

# Expected:
# NEE  = 24
# GPP  = 23
# RECO = 25


# 6. Median signed trends

fluxes <- c("NEE", "GPP", "RECO")

trend_summary <- do.call(
  rbind,
  lapply(fluxes, function(v) {

    x <- sig[sig$variable == v, ]

    data.frame(
      variable = v,
      n = nrow(x),

      median_trend =
        median(x$slope, na.rm = TRUE),

      mean_trend =
        mean(x$slope, na.rm = TRUE),

      median_absolute_trend =
        median(abs(x$slope), na.rm = TRUE),

      positive_n =
        sum(x$slope > 0, na.rm = TRUE),

      negative_n =
        sum(x$slope < 0, na.rm = TRUE)
    )
  })
)

cat("\nTREND SUMMARY\n")
cat("=================================\n")

print(trend_summary)


# 7. ToE response counts in same significant-trend pool

toe_response <- do.call(
  rbind,
  lapply(fluxes, function(v) {

    x <- sig[sig$variable == v, ]

    decrease_n <- sum(
      x$toe_change_direction == "decrease",
      na.rm = TRUE
    )

    increase_n <- sum(
      x$toe_change_direction == "increase",
      na.rm = TRUE
    )

    no_change_n <- sum(
      x$toe_change_direction == "no_change",
      na.rm = TRUE
    )

    # Exact binomial test excludes ties
    p_binom <- binom.test(
      decrease_n,
      decrease_n + increase_n,
      p = 0.5,
      alternative = "two.sided"
    )$p.value

    data.frame(
      variable = v,
      significant_n = nrow(x),
      decrease_n = decrease_n,
      increase_n = increase_n,
      no_change_n = no_change_n,
      binomial_denominator =
        decrease_n + increase_n,
      exact_binomial_p = p_binom
    )
  })
)

cat("\nTOE RESPONSE AMONG SIGNIFICANT-TREND SITES\n")
cat("=============================================\n")

print(toe_response)


# 8. Print exact sites

cat("\nSITE LISTS\n")
cat("=================================\n")

for (v in fluxes) {

  cat("\n", v, " (n=",
      sum(sig$variable == v),
      ")\n", sep = "")

  print(
    sig$site_id[sig$variable == v]
  )
}


# 9. Optional: save audit file

write.csv(
  sig[
    order(sig$variable, sig$site_id),
    c(
      "site_id",
      "variable",
      "group",
      "slope",
      "p_value",
      "trend_direction",
      "filtered_raw_toe",
      "filtered_adjusted_toe",
      "toe_difference_years",
      "toe_change_direction"
    )
  ],
  file.path(
    root,
    "POSTER_significant_trend_sites.csv"
  ),
  row.names = FALSE
)

cat("\nSaved: POSTER_significant_trend_sites.csv\n")
