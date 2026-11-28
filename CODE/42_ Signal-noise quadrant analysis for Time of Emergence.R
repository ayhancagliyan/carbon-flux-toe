# Group records by trend strength and baseline noise.

options(stringsAsFactors = FALSE)
options(scipen = 999)

# 1. Paths

output_dir <- file.path(getwd(), "DATA_OUTPUT")

input_candidates <- c(
  file.path(output_dir, "34_noise_signal_decomposition_site_level.csv"),
  file.path(output_dir, "34_noise_signal_decomposition_site_level(1).csv"),
  file.path(output_dir, "34_noise_signal_decomposition_site_level(2).csv")
)

existing_inputs <- input_candidates[file.exists(input_candidates)]

if (length(existing_inputs) == 0L) {
  stop(
    paste0(
      "Input file was not found.\nExpected one of:\n",
      paste(input_candidates, collapse = "\n")
    )
  )
}

input_file <- existing_inputs[1]

site_output_file <- file.path(
  output_dir,
  "42_signal_noise_quadrant_site_level.csv"
)

summary_output_file <- file.path(
  output_dir,
  "42_signal_noise_quadrant_summary.csv"
)

threshold_output_file <- file.path(
  output_dir,
  "42_signal_noise_quadrant_thresholds.csv"
)

validation_output_file <- file.path(
  output_dir,
  "42_signal_noise_quadrant_validation.csv"
)

# 2. Helper functions

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  mean(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  median(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  sd(x)
}

safe_quantile <- function(x, probability) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(quantile(x, probs = probability, names = FALSE, type = 7))
}

safe_min <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  min(x)
}

safe_max <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  max(x)
}

to_logical <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c("true", "t", "1", "yes", "y")
}

round_numeric_columns <- function(data, digits = 4L) {
  numeric_columns <- vapply(data, is.numeric, logical(1))
  data[numeric_columns] <- lapply(
    data[numeric_columns],
    round,
    digits = digits
  )
  data
}

classify_quadrant <- function(slope_value, noise_value,
                              slope_threshold, noise_threshold) {
  if (!is.finite(slope_value) || !is.finite(noise_value) ||
      !is.finite(slope_threshold) || !is.finite(noise_threshold)) {
    return(NA_character_)
  }

  trend_class <- ifelse(
    slope_value >= slope_threshold,
    "Strong trend",
    "Weak trend"
  )

  noise_class <- ifelse(
    noise_value >= noise_threshold,
    "High variability",
    "Low variability"
  )

  if (trend_class == "Strong trend" && noise_class == "Low variability") {
    return("Strong trend + low variability")
  }

  if (trend_class == "Strong trend" && noise_class == "High variability") {
    return("Noise-limited")
  }

  if (trend_class == "Weak trend" && noise_class == "Low variability") {
    return("Signal-limited")
  }

  "Dual-limited"
}

quadrant_order <- c(
  "Strong trend + low variability",
  "Noise-limited",
  "Signal-limited",
  "Dual-limited"
)

analysis_order <- c("Raw annual", "Adjusted annual")
variable_order <- c("NEE", "GPP", "RECO")

# 3. Read and validate input

cat("Reading input:\n", input_file, "\n\n", sep = "")

input_data <- read.csv(
  input_file,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_columns <- c(
  "site_id",
  "variable",
  "group",
  "analysis_pool",
  "paired_after_final_filter",
  "raw_noise",
  "adjusted_noise",
  "raw_slope_magnitude",
  "adjusted_slope_magnitude",
  "filtered_raw_toe",
  "filtered_adjusted_toe"
)

missing_columns <- setdiff(required_columns, names(input_data))

if (length(missing_columns) > 0L) {
  stop(
    paste(
      "Required columns are missing:",
      paste(missing_columns, collapse = ", ")
    )
  )
}

input_data$paired_after_final_filter <- to_logical(
  input_data$paired_after_final_filter
)

input_data$variable <- toupper(trimws(input_data$variable))
input_data$group <- toupper(trimws(input_data$group))
input_data$analysis_pool <- trimws(input_data$analysis_pool)

# 4. Select Primary A-C paired records

primary_data <- input_data[
  input_data$variable %in% variable_order &
    input_data$group %in% c("A", "B", "C") &
    input_data$analysis_pool == "Primary_A-C" &
    input_data$paired_after_final_filter,
  ,
  drop = FALSE
]

if (nrow(primary_data) == 0L) {
  stop("No Primary A-C paired rows were found.")
}

duplicated_keys <- duplicated(
  primary_data[, c("site_id", "variable")]
)

if (any(duplicated_keys)) {
  duplicate_values <- primary_data[
    duplicated_keys |
      duplicated(
        primary_data[, c("site_id", "variable")],
        fromLast = TRUE
      ),
    c("site_id", "variable"),
    drop = FALSE
  ]

  stop(
    paste0(
      "Duplicated site-variable rows were found:\n",
      paste(
        apply(duplicate_values, 1, paste, collapse = " / "),
        collapse = "\n"
      )
    )
  )
}

# 5. Convert raw and adjusted values to a common long format

raw_data <- data.frame(
  site_id = primary_data$site_id,
  variable = primary_data$variable,
  group = primary_data$group,
  analysis = "Raw annual",
  slope_magnitude = primary_data$raw_slope_magnitude,
  background_variability = primary_data$raw_noise,
  toe_years = primary_data$filtered_raw_toe,
  stringsAsFactors = FALSE
)

adjusted_data <- data.frame(
  site_id = primary_data$site_id,
  variable = primary_data$variable,
  group = primary_data$group,
  analysis = "Adjusted annual",
  slope_magnitude = primary_data$adjusted_slope_magnitude,
  background_variability = primary_data$adjusted_noise,
  toe_years = primary_data$filtered_adjusted_toe,
  stringsAsFactors = FALSE
)

long_data <- rbind(raw_data, adjusted_data)

valid_row <- (
  is.finite(long_data$slope_magnitude) &
    long_data$slope_magnitude > 0 &
    is.finite(long_data$background_variability) &
    long_data$background_variability >= 0 &
    is.finite(long_data$toe_years) &
    long_data$toe_years > 0 &
    long_data$toe_years <= 150
)

long_data <- long_data[valid_row, , drop = FALSE]

if (nrow(long_data) == 0L) {
  stop("No valid rows remained after applying finite-value checks.")
}

# 6. Calculate flux-specific median thresholds

threshold_rows <- list()
threshold_counter <- 1L

for (analysis_name in analysis_order) {
  for (flux_name in variable_order) {
    current <- long_data[
      long_data$analysis == analysis_name &
        long_data$variable == flux_name,
      ,
      drop = FALSE
    ]

    threshold_rows[[threshold_counter]] <- data.frame(
      analysis = analysis_name,
      variable = flux_name,
      n = nrow(current),
      median_slope_magnitude = safe_median(current$slope_magnitude),
      median_background_variability = safe_median(
        current$background_variability
      ),
      stringsAsFactors = FALSE
    )

    threshold_counter <- threshold_counter + 1L
  }
}

threshold_results <- do.call(rbind, threshold_rows)

# 7. Assign signal-noise classes

long_data$trend_class <- NA_character_
long_data$variability_class <- NA_character_
long_data$quadrant <- NA_character_
long_data$slope_median_threshold <- NA_real_
long_data$noise_median_threshold <- NA_real_

for (row_index in seq_len(nrow(long_data))) {
  threshold_row <- threshold_results[
    threshold_results$analysis == long_data$analysis[row_index] &
      threshold_results$variable == long_data$variable[row_index],
    ,
    drop = FALSE
  ]

  if (nrow(threshold_row) != 1L) {
    stop("A unique threshold row could not be identified.")
  }

  slope_threshold <- threshold_row$median_slope_magnitude
  noise_threshold <- threshold_row$median_background_variability

  long_data$slope_median_threshold[row_index] <- slope_threshold
  long_data$noise_median_threshold[row_index] <- noise_threshold

  long_data$trend_class[row_index] <- ifelse(
    long_data$slope_magnitude[row_index] >= slope_threshold,
    "Strong trend",
    "Weak trend"
  )

  long_data$variability_class[row_index] <- ifelse(
    long_data$background_variability[row_index] >= noise_threshold,
    "High variability",
    "Low variability"
  )

  long_data$quadrant[row_index] <- classify_quadrant(
    slope_value = long_data$slope_magnitude[row_index],
    noise_value = long_data$background_variability[row_index],
    slope_threshold = slope_threshold,
    noise_threshold = noise_threshold
  )
}

long_data$analysis <- factor(
  long_data$analysis,
  levels = analysis_order
)

long_data$variable <- factor(
  long_data$variable,
  levels = variable_order
)

long_data$quadrant <- factor(
  long_data$quadrant,
  levels = quadrant_order
)

long_data <- long_data[
  order(
    long_data$analysis,
    long_data$variable,
    long_data$quadrant,
    long_data$site_id
  ),
  ,
  drop = FALSE
]

long_data$analysis <- as.character(long_data$analysis)
long_data$variable <- as.character(long_data$variable)
long_data$quadrant <- as.character(long_data$quadrant)

# 8. Summarize each quadrant by flux and analysis

summary_rows <- list()
summary_counter <- 1L

for (analysis_name in analysis_order) {
  for (flux_name in variable_order) {
    for (quadrant_name in quadrant_order) {
      current <- long_data[
        long_data$analysis == analysis_name &
          long_data$variable == flux_name &
          long_data$quadrant == quadrant_name,
        ,
        drop = FALSE
      ]

      summary_rows[[summary_counter]] <- data.frame(
        analysis = analysis_name,
        variable = flux_name,
        quadrant = quadrant_name,
        n = nrow(current),
        median_toe_years = safe_median(current$toe_years),
        mean_toe_years = safe_mean(current$toe_years),
        toe_Q25_years = safe_quantile(current$toe_years, 0.25),
        toe_Q75_years = safe_quantile(current$toe_years, 0.75),
        toe_sd_years = safe_sd(current$toe_years),
        toe_min_years = safe_min(current$toe_years),
        toe_max_years = safe_max(current$toe_years),
        median_slope_magnitude = safe_median(current$slope_magnitude),
        mean_slope_magnitude = safe_mean(current$slope_magnitude),
        median_background_variability = safe_median(
          current$background_variability
        ),
        mean_background_variability = safe_mean(
          current$background_variability
        ),
        stringsAsFactors = FALSE
      )

      summary_counter <- summary_counter + 1L
    }
  }
}

summary_results <- do.call(rbind, summary_rows)

# 9. Add pooled descriptive summaries across all fluxes
#
# These rows are descriptive only because flux units and magnitudes differ.
# Flux-specific medians are still used to define each site's quadrant.
# The pooled rows summarize the ToE distribution after classification.

pooled_rows <- list()
pooled_counter <- 1L

for (analysis_name in analysis_order) {
  for (quadrant_name in quadrant_order) {
    current <- long_data[
      long_data$analysis == analysis_name &
        long_data$quadrant == quadrant_name,
      ,
      drop = FALSE
    ]

    pooled_rows[[pooled_counter]] <- data.frame(
      analysis = analysis_name,
      variable = "ALL",
      quadrant = quadrant_name,
      n = nrow(current),
      median_toe_years = safe_median(current$toe_years),
      mean_toe_years = safe_mean(current$toe_years),
      toe_Q25_years = safe_quantile(current$toe_years, 0.25),
      toe_Q75_years = safe_quantile(current$toe_years, 0.75),
      toe_sd_years = safe_sd(current$toe_years),
      toe_min_years = safe_min(current$toe_years),
      toe_max_years = safe_max(current$toe_years),
      median_slope_magnitude = NA_real_,
      mean_slope_magnitude = NA_real_,
      median_background_variability = NA_real_,
      mean_background_variability = NA_real_,
      stringsAsFactors = FALSE
    )

    pooled_counter <- pooled_counter + 1L
  }
}

summary_results <- rbind(
  summary_results,
  do.call(rbind, pooled_rows)
)

# 10. Validation checks

validation_rows <- list()
validation_counter <- 1L

for (analysis_name in analysis_order) {
  for (flux_name in variable_order) {
    current <- long_data[
      long_data$analysis == analysis_name &
        long_data$variable == flux_name,
      ,
      drop = FALSE
    ]

    summarized_n <- sum(
      summary_results$n[
        summary_results$analysis == analysis_name &
          summary_results$variable == flux_name
      ],
      na.rm = TRUE
    )

    identity_residual <- (
      current$toe_years -
        (2 * current$background_variability /
           current$slope_magnitude)
    )

    validation_rows[[validation_counter]] <- data.frame(
      analysis = analysis_name,
      variable = flux_name,
      input_n = nrow(current),
      summarized_n = summarized_n,
      count_status = ifelse(
        nrow(current) == summarized_n,
        "PASS",
        "FAIL"
      ),
      missing_quadrant_n = sum(is.na(current$quadrant)),
      maximum_abs_toe_identity_residual = ifelse(
        length(identity_residual) == 0L,
        NA_real_,
        max(abs(identity_residual), na.rm = TRUE)
      ),
      strong_trend_n = sum(current$trend_class == "Strong trend"),
      weak_trend_n = sum(current$trend_class == "Weak trend"),
      high_variability_n = sum(
        current$variability_class == "High variability"
      ),
      low_variability_n = sum(
        current$variability_class == "Low variability"
      ),
      stringsAsFactors = FALSE
    )

    validation_counter <- validation_counter + 1L
  }
}

validation_results <- do.call(rbind, validation_rows)

if (any(validation_results$count_status != "PASS")) {
  stop("At least one summary count validation failed.")
}

if (any(validation_results$missing_quadrant_n != 0L)) {
  stop("At least one valid row was not assigned to a quadrant.")
}

# 11. Round export tables

site_results_to_write <- round_numeric_columns(long_data, digits = 6L)
summary_results_to_write <- round_numeric_columns(
  summary_results,
  digits = 4L
)
threshold_results_to_write <- round_numeric_columns(
  threshold_results,
  digits = 6L
)
validation_results_to_write <- round_numeric_columns(
  validation_results,
  digits = 8L
)

# 12. Write outputs

write.csv(
  site_results_to_write,
  site_output_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  summary_results_to_write,
  summary_output_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  threshold_results_to_write,
  threshold_output_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  validation_results_to_write,
  validation_output_file,
  row.names = FALSE,
  na = ""
)

# 13. Console output

cat("\n============================================================\n")
cat("SCRIPT 42 COMPLETED SUCCESSFULLY\n")
cat("============================================================\n\n")

cat("Primary A-C paired site-variable records used:\n")
print(
  aggregate(
    site_id ~ analysis + variable,
    data = long_data,
    FUN = length
  ),
  row.names = FALSE
)

cat("\nFlux-specific median thresholds:\n")
print(threshold_results_to_write, row.names = FALSE)

cat("\nRAW ANNUAL SIGNAL-NOISE QUADRANT SUMMARY:\n")
print(
  summary_results_to_write[
    summary_results_to_write$analysis == "Raw annual" &
      summary_results_to_write$variable != "ALL",
    c(
      "variable",
      "quadrant",
      "n",
      "median_toe_years",
      "mean_toe_years",
      "toe_Q25_years",
      "toe_Q75_years",
      "median_slope_magnitude",
      "median_background_variability"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\nADJUSTED ANNUAL SIGNAL-NOISE QUADRANT SUMMARY:\n")
print(
  summary_results_to_write[
    summary_results_to_write$analysis == "Adjusted annual" &
      summary_results_to_write$variable != "ALL",
    c(
      "variable",
      "quadrant",
      "n",
      "median_toe_years",
      "mean_toe_years",
      "toe_Q25_years",
      "toe_Q75_years",
      "median_slope_magnitude",
      "median_background_variability"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\nPOOLED DESCRIPTIVE ToE SUMMARY:\n")
print(
  summary_results_to_write[
    summary_results_to_write$variable == "ALL",
    c(
      "analysis",
      "quadrant",
      "n",
      "median_toe_years",
      "mean_toe_years",
      "toe_Q25_years",
      "toe_Q75_years"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\nValidation checks:\n")
print(validation_results_to_write, row.names = FALSE)

cat("\nOutputs saved to:\n")
cat(" - ", site_output_file, "\n", sep = "")
cat(" - ", summary_output_file, "\n", sep = "")
cat(" - ", threshold_output_file, "\n", sep = "")
cat(" - ", validation_output_file, "\n", sep = "")

cat("\nInterpretation guide:\n")
cat(" - Strong trend + low variability: favorable signal-to-noise conditions.\n")
cat(" - Noise-limited: strong trend but high background variability.\n")
cat(" - Signal-limited: weak trend despite low background variability.\n")
cat(" - Dual-limited: weak trend and high background variability.\n")
cat(" - Raw annual results are the main descriptive classification.\n")
cat(" - Adjusted annual results are supplied as a sensitivity comparison.\n")









