# Calculate the signal and noise components of ToE.

rm(list = ls())


# 1. PATHS

root <- getwd()

adjusted_dir <- file.path(
  root,
  "DATA_INTERMEDIATE",
  "adjusted_series"
)

toe_function_file <- file.path(
  root,
  "CODE",
  "calculate_toe_function.R"
)

filtered_toe_file <- file.path(
  root,
  "DATA_OUTPUT",
  "04_toe_results_filtered.csv"
)

site_output_file <- file.path(
  root,
  "DATA_OUTPUT",
  "34_noise_signal_decomposition_site_level.csv"
)

summary_output_file <- file.path(
  root,
  "DATA_OUTPUT",
  "34_noise_signal_decomposition_summary.csv"
)

validation_output_file <- file.path(
  root,
  "DATA_OUTPUT",
  "34_noise_signal_decomposition_validation.csv"
)


# 2. INPUT CHECKS

required_files <- c(
  toe_function_file,
  filtered_toe_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    paste(
      "Required file(s) not found:",
      paste(missing_files, collapse = "\n"),
      sep = "\n"
    )
  )
}

if (!dir.exists(adjusted_dir)) {
  stop(
    paste(
      "Adjusted-series directory not found:",
      adjusted_dir
    )
  )
}


# 3. LOAD FUNCTION AND FILTERED TOE RESULTS

source(toe_function_file)

toe_filtered <- read.csv(
  filtered_toe_file,
  stringsAsFactors = FALSE
)

required_toe_columns <- c(
  "site_id",
  "group_NEE",
  "group_GPP",
  "group_RECO",
  "status_NEE",
  "status_GPP",
  "status_RECO",
  "R2_NEE",
  "R2_GPP",
  "R2_RECO",
  "NEE_raw_toe",
  "NEE_adj_toe",
  "NEE_raw_slope",
  "NEE_adj_slope",
  "GPP_raw_toe",
  "GPP_adj_toe",
  "GPP_raw_slope",
  "GPP_adj_slope",
  "RECO_raw_toe",
  "RECO_adj_toe",
  "RECO_raw_slope",
  "RECO_adj_slope"
)

missing_toe_columns <- setdiff(
  required_toe_columns,
  names(toe_filtered)
)

if (length(missing_toe_columns) > 0) {
  stop(
    paste(
      "Required column(s) missing from 04_toe_results_filtered.csv:",
      paste(missing_toe_columns, collapse = ", ")
    )
  )
}


# 4. HELPER FUNCTIONS

safe_ratio <- function(numerator, denominator) {

  if (
    is.na(numerator) ||
    is.na(denominator) ||
    denominator == 0
  ) {
    return(NA_real_)
  }

  numerator / denominator
}


safe_percent_change <- function(new_value, old_value) {

  if (
    is.na(new_value) ||
    is.na(old_value) ||
    old_value == 0
  ) {
    return(NA_real_)
  }

  100 * (new_value - old_value) / old_value
}


safe_percent_reduction <- function(raw_value, adjusted_value) {

  if (
    is.na(raw_value) ||
    is.na(adjusted_value) ||
    raw_value == 0
  ) {
    return(NA_real_)
  }

  100 * (raw_value - adjusted_value) / raw_value
}


safe_stat <- function(x, fun, ...) {

  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  fun(x, ...)
}


get_flux_column <- function(dat, column_name) {

  if (!column_name %in% names(dat)) {
    return(rep(NA_real_, nrow(dat)))
  }

  suppressWarnings(
    as.numeric(dat[[column_name]])
  )
}


classify_change <- function(
    adjusted_value,
    raw_value,
    tolerance = 1e-08
) {

  if (
    is.na(adjusted_value) ||
    is.na(raw_value)
  ) {
    return(NA_character_)
  }

  difference <- adjusted_value - raw_value

  if (abs(difference) <= tolerance) {
    return("no_change")
  }

  if (difference < 0) {
    return("decrease")
  }

  "increase"
}


detect_series_change <- function(
    raw_series,
    adjusted_series,
    tolerance = 1e-08
) {

  paired_valid <- (
    !is.na(raw_series) &
      !is.na(adjusted_series)
  )

  if (sum(paired_valid) == 0) {
    return(FALSE)
  }

  any(
    abs(
      raw_series[paired_valid] -
        adjusted_series[paired_valid]
    ) > tolerance
  )
}


# 5. FIND ADJUSTED-SERIES FILES

site_files <- list.files(
  adjusted_dir,
  pattern = "_adjusted_series\\.csv$",
  full.names = TRUE
)

if (length(site_files) == 0) {
  stop(
    paste(
      "No adjusted-series CSV files found in:",
      adjusted_dir
    )
  )
}


# 6. CALCULATE SITE-LEVEL NOISE AND SIGNAL COMPONENTS

fluxes <- c("NEE", "GPP", "RECO")

site_results <- list()
result_counter <- 1L

for (f in site_files) {

  site_id <- sub(
    "_adjusted_series\\.csv$",
    "",
    basename(f)
  )

  toe_row <- toe_filtered[
    toe_filtered$site_id == site_id,
    ,
    drop = FALSE
  ]

  if (nrow(toe_row) == 0) {
    cat(
      "Skipped — site not found in filtered ToE file:",
      site_id,
      "\n"
    )

    next
  }

  if (nrow(toe_row) > 1) {
    warning(
      paste(
        "Multiple rows found for site:",
        site_id,
        "- using the first row."
      )
    )

    toe_row <- toe_row[1, , drop = FALSE]
  }

  dat <- read.csv(
    f,
    stringsAsFactors = FALSE
  )

  for (flux in fluxes) {

    raw_column <- paste0(flux, "_raw")
    adjusted_column <- paste0(flux, "_adj")

    raw_series <- get_flux_column(
      dat,
      raw_column
    )

    adjusted_series <- get_flux_column(
      dat,
      adjusted_column
    )

    raw_result <- calculate_toe(raw_series)
    adjusted_result <- calculate_toe(adjusted_series)

    filtered_raw_toe_column <- paste0(
      flux,
      "_raw_toe"
    )

    filtered_adjusted_toe_column <- paste0(
      flux,
      "_adj_toe"
    )

    archived_raw_slope_column <- paste0(
      flux,
      "_raw_slope"
    )

    archived_adjusted_slope_column <- paste0(
      flux,
      "_adj_slope"
    )

    group_column <- paste0(
      "group_",
      flux
    )

    status_column <- paste0(
      "status_",
      flux
    )

    r2_column <- paste0(
      "R2_",
      flux
    )

    filtered_raw_toe <- toe_row[[filtered_raw_toe_column]]

    filtered_adjusted_toe <- toe_row[[filtered_adjusted_toe_column]]

    paired_after_filter <- (
      !is.na(filtered_raw_toe) &
        !is.na(filtered_adjusted_toe)
    )

    group_value <- as.character(
      toe_row[[group_column]]
    )

    analysis_pool <- ifelse(
      group_value %in% c("A", "B", "C"),
      "Primary_A-C",
      ifelse(
        group_value == "D",
        "Sensitivity_D",
        "Other"
      )
    )

    raw_noise <- raw_result$baseline_noise
    adjusted_noise <- adjusted_result$baseline_noise

    raw_slope <- raw_result$slope_A
    adjusted_slope <- adjusted_result$slope_A

    raw_slope_magnitude <- abs(raw_slope)
    adjusted_slope_magnitude <- abs(adjusted_slope)

    recalculated_raw_toe <- raw_result$ToE_A
    recalculated_adjusted_toe <- adjusted_result$ToE_A

    toe_difference_years <- (
      filtered_adjusted_toe -
        filtered_raw_toe
    )

    noise_difference <- (
      adjusted_noise -
        raw_noise
    )

    slope_magnitude_difference <- (
      adjusted_slope_magnitude -
        raw_slope_magnitude
    )

    site_results[[result_counter]] <- data.frame(

      site_id = site_id,
      variable = flux,

      group = group_value,
      analysis_pool = analysis_pool,

      adjustment_status = as.character(
        toe_row[[status_column]]
      ),

      adjustment_R2 = suppressWarnings(
        as.numeric(toe_row[[r2_column]])
      ),

      adjustment_applied_from_series =
        detect_series_change(
          raw_series,
          adjusted_series
        ),

      paired_after_final_filter =
        paired_after_filter,

      raw_valid_years =
        raw_result$valid_years,

      adjusted_valid_years =
        adjusted_result$valid_years,

      raw_baseline_years =
        raw_result$baseline_years,

      adjusted_baseline_years =
        adjusted_result$baseline_years,

      raw_noise =
        raw_noise,

      adjusted_noise =
        adjusted_noise,

      noise_difference =
        noise_difference,

      noise_ratio_adj_raw =
        safe_ratio(
          adjusted_noise,
          raw_noise
        ),

      noise_percent_change =
        safe_percent_change(
          adjusted_noise,
          raw_noise
        ),

      noise_percent_reduction =
        safe_percent_reduction(
          raw_noise,
          adjusted_noise
        ),

      noise_change_direction =
        classify_change(
          adjusted_noise,
          raw_noise
        ),

      raw_slope =
        raw_slope,

      adjusted_slope =
        adjusted_slope,

      raw_slope_magnitude =
        raw_slope_magnitude,

      adjusted_slope_magnitude =
        adjusted_slope_magnitude,

      slope_magnitude_difference =
        slope_magnitude_difference,

      slope_magnitude_ratio_adj_raw =
        safe_ratio(
          adjusted_slope_magnitude,
          raw_slope_magnitude
        ),

      slope_magnitude_percent_change =
        safe_percent_change(
          adjusted_slope_magnitude,
          raw_slope_magnitude
        ),

      slope_change_direction =
        classify_change(
          adjusted_slope_magnitude,
          raw_slope_magnitude
        ),

      archived_raw_slope =
        suppressWarnings(
          as.numeric(
            toe_row[[archived_raw_slope_column]]
          )
        ),

      archived_adjusted_slope =
        suppressWarnings(
          as.numeric(
            toe_row[[archived_adjusted_slope_column]]
          )
        ),

      filtered_raw_toe =
        filtered_raw_toe,

      filtered_adjusted_toe =
        filtered_adjusted_toe,

      recalculated_raw_toe =
        recalculated_raw_toe,

      recalculated_adjusted_toe =
        recalculated_adjusted_toe,

      toe_difference_years =
        toe_difference_years,

      toe_ratio_adj_raw =
        safe_ratio(
          filtered_adjusted_toe,
          filtered_raw_toe
        ),

      toe_percent_change =
        safe_percent_change(
          filtered_adjusted_toe,
          filtered_raw_toe
        ),

      toe_percent_reduction =
        safe_percent_reduction(
          filtered_raw_toe,
          filtered_adjusted_toe
        ),

      toe_change_direction =
        classify_change(
          filtered_adjusted_toe,
          filtered_raw_toe
        ),

      raw_toe_formula_check =
        ifelse(
          is.na(raw_noise) |
            is.na(raw_slope_magnitude) |
            raw_slope_magnitude == 0,
          NA_real_,
          2 * raw_noise /
            raw_slope_magnitude
        ),

      adjusted_toe_formula_check =
        ifelse(
          is.na(adjusted_noise) |
            is.na(adjusted_slope_magnitude) |
            adjusted_slope_magnitude == 0,
          NA_real_,
          2 * adjusted_noise /
            adjusted_slope_magnitude
        ),

      stringsAsFactors = FALSE
    )

    result_counter <- result_counter + 1L
  }

  cat(
    "Completed:",
    site_id,
    "\n"
  )
}

if (length(site_results) == 0) {
  stop(
    "No site-level decomposition results were produced."
  )
}

site_results <- do.call(
  rbind,
  site_results
)


# 7. RETAIN FINAL PAIRED SITE–VARIABLE RESULTS

paired_results <- site_results[
  site_results$paired_after_final_filter,
  ,
  drop = FALSE
]

if (nrow(paired_results) == 0) {
  stop(
    paste(
      "No paired site-variable observations remained after applying",
      "the final filtered ToE pool."
    )
  )
}


# 8. CREATE ANALYSIS SUBSETS

summary_subsets <- list(

  Primary_ABC_AllPaired =
    paired_results[
      paired_results$analysis_pool ==
        "Primary_A-C",
      ,
      drop = FALSE
    ],

  Primary_ABC_AdjustmentApplied =
    paired_results[
      paired_results$analysis_pool ==
        "Primary_A-C" &
        paired_results$adjustment_applied_from_series,
      ,
      drop = FALSE
    ],

  Sensitivity_D_AllPaired =
    paired_results[
      paired_results$analysis_pool ==
        "Sensitivity_D",
      ,
      drop = FALSE
    ],

  AllGroups_AllPaired =
    paired_results
)


# 9. SUMMARY FUNCTION

summarize_subset <- function(
    dat,
    subset_name
) {

  output <- list()
  counter <- 1L

  for (flux in fluxes) {

    x <- dat[
      dat$variable == flux,
      ,
      drop = FALSE
    ]

    if (nrow(x) == 0) {
      next
    }

    valid_noise <- (
      is.finite(x$raw_noise) &
        is.finite(x$adjusted_noise)
    )

    valid_slope <- (
      is.finite(x$raw_slope_magnitude) &
        is.finite(x$adjusted_slope_magnitude)
    )

    valid_toe <- (
      is.finite(x$filtered_raw_toe) &
        is.finite(x$filtered_adjusted_toe)
    )

    output[[counter]] <- data.frame(

      analysis_subset =
        subset_name,

      variable =
        flux,

      n_site_variable_pairs =
        nrow(x),

      n_noise_pairs =
        sum(valid_noise),

      n_slope_pairs =
        sum(valid_slope),

      n_toe_pairs =
        sum(valid_toe),

      raw_noise_mean =
        safe_stat(
          x$raw_noise,
          mean
        ),

      adjusted_noise_mean =
        safe_stat(
          x$adjusted_noise,
          mean
        ),

      raw_noise_median =
        safe_stat(
          x$raw_noise,
          median
        ),

      adjusted_noise_median =
        safe_stat(
          x$adjusted_noise,
          median
        ),

      noise_ratio_mean =
        safe_stat(
          x$noise_ratio_adj_raw,
          mean
        ),

      noise_ratio_median =
        safe_stat(
          x$noise_ratio_adj_raw,
          median
        ),

      noise_percent_reduction_mean =
        safe_stat(
          x$noise_percent_reduction,
          mean
        ),

      noise_percent_reduction_median =
        safe_stat(
          x$noise_percent_reduction,
          median
        ),

      noise_percent_reduction_Q25 =
        safe_stat(
          x$noise_percent_reduction,
          quantile,
          probs = 0.25,
          names = FALSE
        ),

      noise_percent_reduction_Q75 =
        safe_stat(
          x$noise_percent_reduction,
          quantile,
          probs = 0.75,
          names = FALSE
        ),

      noise_decrease_n =
        sum(
          x$noise_change_direction ==
            "decrease",
          na.rm = TRUE
        ),

      noise_increase_n =
        sum(
          x$noise_change_direction ==
            "increase",
          na.rm = TRUE
        ),

      noise_no_change_n =
        sum(
          x$noise_change_direction ==
            "no_change",
          na.rm = TRUE
        ),

      noise_reduction_gt10pct_n =
        sum(
          x$noise_percent_reduction > 10,
          na.rm = TRUE
        ),

      noise_reduction_gt20pct_n =
        sum(
          x$noise_percent_reduction > 20,
          na.rm = TRUE
        ),

      noise_reduction_max =
        safe_stat(
          x$noise_percent_reduction,
          max
        ),

      raw_slope_magnitude_mean =
        safe_stat(
          x$raw_slope_magnitude,
          mean
        ),

      adjusted_slope_magnitude_mean =
        safe_stat(
          x$adjusted_slope_magnitude,
          mean
        ),

      raw_slope_magnitude_median =
        safe_stat(
          x$raw_slope_magnitude,
          median
        ),

      adjusted_slope_magnitude_median =
        safe_stat(
          x$adjusted_slope_magnitude,
          median
        ),

      slope_magnitude_ratio_mean =
        safe_stat(
          x$slope_magnitude_ratio_adj_raw,
          mean
        ),

      slope_magnitude_ratio_median =
        safe_stat(
          x$slope_magnitude_ratio_adj_raw,
          median
        ),

      slope_magnitude_percent_change_mean =
        safe_stat(
          x$slope_magnitude_percent_change,
          mean
        ),

      slope_magnitude_percent_change_median =
        safe_stat(
          x$slope_magnitude_percent_change,
          median
        ),

      raw_toe_mean =
        safe_stat(
          x$filtered_raw_toe,
          mean
        ),

      adjusted_toe_mean =
        safe_stat(
          x$filtered_adjusted_toe,
          mean
        ),

      raw_toe_median =
        safe_stat(
          x$filtered_raw_toe,
          median
        ),

      adjusted_toe_median =
        safe_stat(
          x$filtered_adjusted_toe,
          median
        ),

      toe_difference_years_mean =
        safe_stat(
          x$toe_difference_years,
          mean
        ),

      toe_difference_years_median =
        safe_stat(
          x$toe_difference_years,
          median
        ),

      toe_percent_reduction_mean =
        safe_stat(
          x$toe_percent_reduction,
          mean
        ),

      toe_percent_reduction_median =
        safe_stat(
          x$toe_percent_reduction,
          median
        ),

      toe_decrease_n =
        sum(
          x$toe_change_direction ==
            "decrease",
          na.rm = TRUE
        ),

      toe_increase_n =
        sum(
          x$toe_change_direction ==
            "increase",
          na.rm = TRUE
        ),

      toe_no_change_n =
        sum(
          x$toe_change_direction ==
            "no_change",
          na.rm = TRUE
        ),

      adjustment_applied_n =
        sum(
          x$adjustment_applied_from_series,
          na.rm = TRUE
        ),

      stringsAsFactors = FALSE
    )

    counter <- counter + 1L
  }

  if (length(output) == 0) {
    return(NULL)
  }

  do.call(
    rbind,
    output
  )
}


# 10. BUILD SUMMARY TABLE

summary_tables <- list()
summary_counter <- 1L

for (subset_name in names(summary_subsets)) {

  subset_summary <- summarize_subset(
    summary_subsets[[subset_name]],
    subset_name
  )

  if (!is.null(subset_summary)) {
    summary_tables[[summary_counter]] <-
      subset_summary

    summary_counter <-
      summary_counter + 1L
  }
}

summary_results <- do.call(
  rbind,
  summary_tables
)


# 11. VALIDATION TABLE

validation_results <- data.frame(

  variable = fluxes,

  paired_n_primary_ABC =
    sapply(
      fluxes,
      function(flux) {
        sum(
          paired_results$variable == flux &
            paired_results$analysis_pool ==
            "Primary_A-C"
        )
      }
    ),

  adjustment_applied_n_primary_ABC =
    sapply(
      fluxes,
      function(flux) {
        sum(
          paired_results$variable == flux &
            paired_results$analysis_pool ==
            "Primary_A-C" &
            paired_results$adjustment_applied_from_series
        )
      }
    ),

  max_abs_raw_toe_difference =
    sapply(
      fluxes,
      function(flux) {

        x <- paired_results[
          paired_results$variable == flux,
          ,
          drop = FALSE
        ]

        differences <- abs(
          x$filtered_raw_toe -
            x$recalculated_raw_toe
        )

        safe_stat(
          differences,
          max
        )
      }
    ),

  max_abs_adjusted_toe_difference =
    sapply(
      fluxes,
      function(flux) {

        x <- paired_results[
          paired_results$variable == flux,
          ,
          drop = FALSE
        ]

        differences <- abs(
          x$filtered_adjusted_toe -
            x$recalculated_adjusted_toe
        )

        safe_stat(
          differences,
          max
        )
      }
    ),

  max_abs_raw_slope_difference =
    sapply(
      fluxes,
      function(flux) {

        x <- paired_results[
          paired_results$variable == flux,
          ,
          drop = FALSE
        ]

        differences <- abs(
          x$archived_raw_slope -
            x$raw_slope
        )

        safe_stat(
          differences,
          max
        )
      }
    ),

  max_abs_adjusted_slope_difference =
    sapply(
      fluxes,
      function(flux) {

        x <- paired_results[
          paired_results$variable == flux,
          ,
          drop = FALSE
        ]

        differences <- abs(
          x$archived_adjusted_slope -
            x$adjusted_slope
        )

        safe_stat(
          differences,
          max
        )
      }
    ),

  stringsAsFactors = FALSE
)


# 12. ROUND NUMERIC OUTPUTS

round_numeric_columns <- function(
    dat,
    digits = 6
) {

  numeric_columns <- vapply(
    dat,
    is.numeric,
    logical(1)
  )

  dat[numeric_columns] <- lapply(
    dat[numeric_columns],
    round,
    digits = digits
  )

  dat
}

site_results <- round_numeric_columns(
  site_results,
  digits = 6
)

summary_results <- round_numeric_columns(
  summary_results,
  digits = 6
)

validation_results <- round_numeric_columns(
  validation_results,
  digits = 6
)


# 13. SAVE OUTPUTS

write.csv(
  site_results,
  site_output_file,
  row.names = FALSE
)

write.csv(
  summary_results,
  summary_output_file,
  row.names = FALSE
)

write.csv(
  validation_results,
  validation_output_file,
  row.names = FALSE
)


# 14. CONSOLE SUMMARY

cat("\n")
cat("============================================================\n")
cat("34 NOISE–SIGNAL DECOMPOSITION COMPLETED\n")
cat("============================================================\n")

cat(
  "\nAdjusted-series files processed:",
  length(site_files),
  "\n"
)

cat(
  "Site-variable rows produced:",
  nrow(site_results),
  "\n"
)

cat(
  "Final paired site-variable rows:",
  nrow(paired_results),
  "\n"
)

cat("\nPrimary A-C paired counts:\n")

print(
  validation_results[
    ,
    c(
      "variable",
      "paired_n_primary_ABC",
      "adjustment_applied_n_primary_ABC"
    )
  ]
)

cat("\nPrimary A-C adjustment-applied decomposition:\n")

primary_adjusted_summary <- summary_results[
  summary_results$analysis_subset ==
    "Primary_ABC_AdjustmentApplied",
  ,
  drop = FALSE
]

print(
  primary_adjusted_summary[
    ,
    c(
      "variable",
      "n_site_variable_pairs",
      "noise_percent_reduction_median",
      "slope_magnitude_ratio_median",
      "toe_difference_years_median",
      "toe_percent_reduction_median",
      "noise_reduction_gt10pct_n"
    )
  ]
)

cat("\nValidation checks:\n")

print(validation_results)

cat("\nOutputs saved to:\n")
cat(site_output_file, "\n")
cat(summary_output_file, "\n")
cat(validation_output_file, "\n")

cat("\nDONE.\n")
