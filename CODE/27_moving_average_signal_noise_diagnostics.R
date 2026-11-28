# Compare trend and noise before and after moving averages.

required_packages <- c(
  "ncdf4",
  "glmnet",
  "zoo",
  "ggplot2",
  "dplyr",
  "tidyr",
  "patchwork"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  stop(
    "Missing packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them before running this script."
  )
}

library(ncdf4)
library(glmnet)
library(zoo)
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)


# 2. ANALYSIS SETTINGS

flux_variables <- c(
  "NEE",
  "GPP",
  "RECO"
)

moving_average_windows <- c(
  5,
  8
)

n_pcs <- 5

site_domain_degrees <- 20

minimum_primary_years <- 15

toe_limit <- 150

slope_no_change_tolerance <- 5

set.seed(42)


# 3. FILE PATHS

flux_dir <- paste0(
  paste0(getwd(), "/"),
  "DATA_INPUT/flux_sites"
)

slp_file <- paste0(
  paste0(getwd(), "/DATA_INPUT/slp/"),
  "era5_djf_slp_global_1989_2025.nc"
)

coords_file <- file.path(getwd(), "METADATA", "site_coords.csv")

toe_function_file <- paste0(
  paste0(getwd(), "/"),
  "CODE/calculate_toe_function.R"
)

results_dir <- paste0(
  paste0(getwd(), "/"),
  "DATA_OUTPUT"
)

diagnostic_figure_dir <- paste0(
  paste0(getwd(), "/"),
  "FIGURES/diagnostics"
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  diagnostic_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 4. CHECK REQUIRED INPUTS

required_files <- c(
  slp_file,
  coords_file,
  toe_function_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  stop(
    "The following required files were not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

if (!dir.exists(flux_dir)) {
  stop(
    "Flux directory was not found:\n",
    flux_dir
  )
}

source(
  toe_function_file
)

if (!exists("calculate_toe")) {
  stop(
    "calculate_toe() was not loaded successfully."
  )
}


# 5. HELPER FUNCTIONS

assign_record_group <- function(n_years) {

  if (is.na(n_years)) {
    return(NA_character_)
  }

  if (n_years >= 25) {
    return("A")
  }

  if (n_years >= 20) {
    return("B")
  }

  if (n_years >= 15) {
    return("C")
  }

  return("D_or_shorter")
}


safe_percent_change <- function(
    new_value,
    reference_value
) {

  if (
    is.na(new_value) ||
    is.na(reference_value) ||
    abs(reference_value) < 1e-10
  ) {
    return(NA_real_)
  }

  100 * (
    new_value - reference_value
  ) / reference_value
}


classify_percent_change <- function(
    percent_change,
    tolerance = 5
) {

  if (is.na(percent_change)) {
    return(NA_character_)
  }

  if (percent_change > tolerance) {
    return("Increase")
  }

  if (percent_change < -tolerance) {
    return("Decrease")
  }

  return("Approximately unchanged")
}


safe_ratio <- function(
    numerator,
    denominator
) {

  if (
    is.na(numerator) ||
    is.na(denominator) ||
    abs(denominator) < 1e-10
  ) {
    return(NA_real_)
  }

  numerator / denominator
}


extract_toe_metrics <- function(y) {

  toe_result <- calculate_toe(
    y
  )

  data.frame(
    valid_years = toe_result$valid_years,
    baseline_years = toe_result$baseline_years,
    slope = toe_result$slope_A,
    slope_magnitude = abs(
      toe_result$slope_A
    ),
    noise = toe_result$baseline_noise,
    toe = toe_result$ToE_A,
    warnings = paste(
      toe_result$warnings,
      collapse = ";"
    ),
    stringsAsFactors = FALSE
  )
}


# 6. READ SITE COORDINATES

coords <- read.csv(
  coords_file,
  encoding = "latin-1",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_coord_columns <- c(
  "site_id",
  "lat",
  "lon"
)

missing_coord_columns <- setdiff(
  required_coord_columns,
  names(coords)
)

if (length(missing_coord_columns) > 0) {
  stop(
    "Missing coordinate columns: ",
    paste(missing_coord_columns, collapse = ", ")
  )
}

coords <- coords %>%
  mutate(
    site_id = as.character(site_id),
    lat = as.numeric(lat),
    lon = as.numeric(lon)
  )


# 7. READ ERA5 DJF SLP DATA

cat("\n")
cat("============================================================\n")
cat("READING ERA5 DJF SLP DATA\n")
cat("============================================================\n")

nc <- nc_open(
  slp_file
)

lon <- ncvar_get(
  nc,
  "longitude"
)

lat <- ncvar_get(
  nc,
  "latitude"
)

time <- ncvar_get(
  nc,
  "valid_time"
)

msl <- ncvar_get(
  nc,
  "msl"
)

nc_close(
  nc
)

dates <- as.Date(
  time / 86400,
  origin = "1970-01-01"
)

months <- as.integer(
  format(dates, "%m")
)

years <- as.integer(
  format(dates, "%Y")
)

year_djf <- ifelse(
  months == 12,
  years + 1,
  years
)

djf_mask <- months %in% c(
  12,
  1,
  2
)

slp_years <- 1989:2025

slp_djf <- array(
  NA_real_,
  dim = c(
    length(lon),
    length(lat),
    length(slp_years)
  )
)

for (i in seq_along(slp_years)) {

  selected_months <- (
    djf_mask &
      year_djf == slp_years[i]
  )

  if (sum(selected_months) == 3) {

    slp_djf[, , i] <- apply(
      msl[
        ,
        ,
        selected_months,
        drop = FALSE
      ],
      c(1, 2),
      mean
    )
  }
}

rm(msl)
gc()

cat(
  "SLP years:",
  min(slp_years),
  "to",
  max(slp_years),
  "\n"
)


# 8. SITE-SPECIFIC PCA FUNCTION

create_site_pcs <- function(
    site_lat,
    site_lon
) {

  site_lon360 <- ifelse(
    site_lon < 0,
    site_lon + 360,
    site_lon
  )

  lat_idx <- which(
    lat >= site_lat - site_domain_degrees &
      lat <= site_lat + site_domain_degrees
  )

  lon_idx <- which(
    lon >= site_lon360 - site_domain_degrees &
      lon <= site_lon360 + site_domain_degrees
  )

  if (
    length(lat_idx) < 5 ||
    length(lon_idx) < 5
  ) {
    return(NULL)
  }

  slp_domain <- slp_djf[
    lon_idx,
    lat_idx,
    ,
    drop = FALSE
  ]

  slp_matrix <- matrix(
    NA_real_,
    nrow = length(slp_years),
    ncol = length(lon_idx) * length(lat_idx)
  )

  for (i in seq_along(slp_years)) {

    slp_matrix[i, ] <- as.vector(
      slp_domain[, , i]
    )
  }

  if (anyNA(slp_matrix)) {
    return(NULL)
  }

  pca <- prcomp(
    slp_matrix,
    center = TRUE,
    scale. = TRUE
  )

  if (ncol(pca$x) < n_pcs) {
    return(NULL)
  }

  pcs <- pca$x[
    ,
    seq_len(n_pcs),
    drop = FALSE
  ]

  return(
    list(
      pcs = pcs,
      cumulative_variance = sum(
        summary(pca)$importance[
          "Proportion of Variance",
          seq_len(n_pcs)
        ]
      ),
      n_lon = length(lon_idx),
      n_lat = length(lat_idx)
    )
  )
}


# 9. DYNAMICAL ADJUSTMENT FUNCTION

run_adjustment_diagnostic <- function(
    flux_values,
    flux_years,
    pcs_all
) {

  common_years <- intersect(
    flux_years[!is.na(flux_values)],
    slp_years
  )

  common_years <- sort(
    common_years
  )

  if (length(common_years) < 10) {

    return(
      list(
        status = "insufficient_data",
        years = NULL,
        raw = NULL,
        adjusted = NULL,
        circulation_component = NULL,
        r2 = NA_real_
      )
    )
  }

  flux_indices <- match(
    common_years,
    flux_years
  )

  slp_indices <- match(
    common_years,
    slp_years
  )

  y_raw <- as.numeric(
    flux_values[flux_indices]
  )

  x_raw <- pcs_all[
    slp_indices,
    ,
    drop = FALSE
  ]

  if (
    anyNA(y_raw) ||
    anyNA(x_raw)
  ) {

    return(
      list(
        status = "matching_failure",
        years = NULL,
        raw = NULL,
        adjusted = NULL,
        circulation_component = NULL,
        r2 = NA_real_
      )
    )
  }

  time_index <- seq_along(
    y_raw
  )

  anomalies <- residuals(
    lm(
      y_raw ~ I(time_index)
    )
  )

  anomaly_sd <- sd(
    anomalies
  )

  if (
    is.na(anomaly_sd) ||
    anomaly_sd == 0
  ) {

    return(
      list(
        status = "zero_anomaly_variance",
        years = common_years,
        raw = y_raw,
        adjusted = y_raw,
        circulation_component = rep(
          0,
          length(y_raw)
        ),
        r2 = 0
      )
    )
  }

  y_scaled <- as.numeric(
    scale(anomalies)
  )

  x_scaled <- scale(
    x_raw
  )

  if (anyNA(x_scaled)) {

    return(
      list(
        status = "invalid_predictors",
        years = common_years,
        raw = y_raw,
        adjusted = y_raw,
        circulation_component = rep(
          0,
          length(y_raw)
        ),
        r2 = 0
      )
    )
  }

  set.seed(42)

  ridge_cv <- cv.glmnet(
    x = x_scaled,
    y = y_scaled,
    alpha = 0,
    nfolds = length(y_scaled),
    standardize = FALSE,
    intercept = TRUE,
    type.measure = "mse"
  )

  predicted_standardized <- as.numeric(
    predict(
      ridge_cv,
      newx = x_scaled,
      s = "lambda.min"
    )
  )

  circulation_component <- (
    predicted_standardized *
      anomaly_sd
  )

  if (sd(predicted_standardized) < 1e-6) {

    return(
      list(
        status = "no_circulation_signal",
        years = common_years,
        raw = y_raw,
        adjusted = y_raw,
        circulation_component = rep(
          0,
          length(y_raw)
        ),
        r2 = 0
      )
    )
  }

  adjusted <- (
    y_raw -
      circulation_component
  )

  r2 <- round(
    cor(
      anomalies,
      circulation_component
    )^2,
    3
  )

  return(
    list(
      status = "adjusted",
      years = common_years,
      raw = y_raw,
      adjusted = adjusted,
      circulation_component = circulation_component,
      r2 = r2
    )
  )
}


# 10. MOVING-AVERAGE DIAGNOSTIC FUNCTION

compute_window_diagnostics <- function(
    adjusted_values,
    years,
    window
) {

  moving_average <- zoo::rollmean(
    adjusted_values,
    k = window,
    fill = NA,
    align = "center"
  )

  valid_ma <- !is.na(
    moving_average
  )

  if (sum(valid_ma) < 10) {
    return(NULL)
  }

  adjusted_full_metrics <- extract_toe_metrics(
    adjusted_values
  )

  adjusted_matched_values <- adjusted_values[
    valid_ma
  ]

  moving_average_valid <- moving_average[
    valid_ma
  ]

  matched_years <- years[
    valid_ma
  ]

  adjusted_matched_metrics <- extract_toe_metrics(
    adjusted_matched_values
  )

  ma_metrics <- extract_toe_metrics(
    moving_average_valid
  )

  full_slope <- adjusted_full_metrics$slope_magnitude
  matched_slope <- adjusted_matched_metrics$slope_magnitude
  ma_slope <- ma_metrics$slope_magnitude

  full_noise <- adjusted_full_metrics$noise
  matched_noise <- adjusted_matched_metrics$noise
  ma_noise <- ma_metrics$noise

  full_toe <- adjusted_full_metrics$toe
  matched_toe <- adjusted_matched_metrics$toe
  ma_toe <- ma_metrics$toe

  slope_edge_percent <- safe_percent_change(
    matched_slope,
    full_slope
  )

  slope_smoothing_percent <- safe_percent_change(
    ma_slope,
    matched_slope
  )

  slope_total_percent <- safe_percent_change(
    ma_slope,
    full_slope
  )

  noise_edge_percent <- safe_percent_change(
    matched_noise,
    full_noise
  )

  noise_smoothing_percent <- safe_percent_change(
    ma_noise,
    matched_noise
  )

  noise_total_percent <- safe_percent_change(
    ma_noise,
    full_noise
  )

  toe_edge_percent <- safe_percent_change(
    matched_toe,
    full_toe
  )

  toe_smoothing_percent <- safe_percent_change(
    ma_toe,
    matched_toe
  )

  toe_total_percent <- safe_percent_change(
    ma_toe,
    full_toe
  )

  noise_factor_total <- safe_ratio(
    ma_noise,
    full_noise
  )

  signal_factor_total <- safe_ratio(
    full_slope,
    ma_slope
  )

  toe_factor_total <- safe_ratio(
    ma_toe,
    full_toe
  )

  decomposition_product <- (
    noise_factor_total *
      signal_factor_total
  )

  noise_factor_matched <- safe_ratio(
    ma_noise,
    matched_noise
  )

  signal_factor_matched <- safe_ratio(
    matched_slope,
    ma_slope
  )

  toe_factor_matched <- safe_ratio(
    ma_toe,
    matched_toe
  )

  matched_decomposition_product <- (
    noise_factor_matched *
      signal_factor_matched
  )

  data.frame(
    window = window,

    full_start_year = min(
      years
    ),

    full_end_year = max(
      years
    ),

    matched_start_year = min(
      matched_years
    ),

    matched_end_year = max(
      matched_years
    ),

    n_full = length(
      adjusted_values
    ),

    n_matched = length(
      adjusted_matched_values
    ),

    years_removed = (
      length(adjusted_values) -
        length(adjusted_matched_values)
    ),

    slope_adj_full = full_slope,
    slope_adj_matched = matched_slope,
    slope_ma = ma_slope,

    slope_edge_percent = slope_edge_percent,
    slope_smoothing_percent = slope_smoothing_percent,
    slope_total_percent = slope_total_percent,

    slope_total_class = classify_percent_change(
      slope_total_percent,
      slope_no_change_tolerance
    ),

    slope_smoothing_class = classify_percent_change(
      slope_smoothing_percent,
      slope_no_change_tolerance
    ),

    noise_adj_full = full_noise,
    noise_adj_matched = matched_noise,
    noise_ma = ma_noise,

    noise_edge_percent = noise_edge_percent,
    noise_smoothing_percent = noise_smoothing_percent,
    noise_total_percent = noise_total_percent,

    toe_adj_full = full_toe,
    toe_adj_matched = matched_toe,
    toe_ma = ma_toe,

    toe_edge_percent = toe_edge_percent,
    toe_smoothing_percent = toe_smoothing_percent,
    toe_total_percent = toe_total_percent,

    noise_factor_total = noise_factor_total,
    signal_factor_total = signal_factor_total,
    toe_factor_total = toe_factor_total,

    decomposition_product = decomposition_product,

    decomposition_difference = (
      toe_factor_total -
        decomposition_product
    ),

    noise_factor_matched = noise_factor_matched,
    signal_factor_matched = signal_factor_matched,
    toe_factor_matched = toe_factor_matched,

    matched_decomposition_product = (
      matched_decomposition_product
    ),

    matched_decomposition_difference = (
      toe_factor_matched -
        matched_decomposition_product
    ),

    stringsAsFactors = FALSE
  )
}


# 11. IDENTIFY FLUX FILES

flux_files <- list.files(
  flux_dir,
  pattern = "\\.csv$",
  full.names = TRUE,
  ignore.case = TRUE
)

if (length(flux_files) == 0) {
  stop(
    "No CSV flux files were found in:\n",
    flux_dir
  )
}

cat("\n")
cat("============================================================\n")
cat("NETWORK ANALYSIS\n")
cat("============================================================\n")

cat(
  "Flux files found:",
  length(flux_files),
  "\n"
)


# 12. MAIN NETWORK LOOP

site_level_results <- list()

site_counter <- 0

for (flux_file in flux_files) {

  site_id <- tools::file_path_sans_ext(
    basename(flux_file)
  )

  site_counter <- site_counter + 1

  cat(
    "\n[",
    site_counter,
    "/",
    length(flux_files),
    "] ",
    site_id,
    "\n",
    sep = ""
  )

  site_row <- coords[
    coords$site_id == site_id,
    ,
    drop = FALSE
  ]

  if (nrow(site_row) == 0) {

    cat(
      "  Skipped: coordinates not found.\n"
    )

    next
  }

  site_lat <- as.numeric(
    site_row$lat[1]
  )

  site_lon <- as.numeric(
    site_row$lon[1]
  )

  site_pca <- create_site_pcs(
    site_lat = site_lat,
    site_lon = site_lon
  )

  if (is.null(site_pca)) {

    cat(
      "  Skipped: PCA/domain failure.\n"
    )

    next
  }

  flux_data <- tryCatch(
    read.csv(
      flux_file,
      stringsAsFactors = FALSE,
      check.names = FALSE
    ),
    error = function(e) {
      return(NULL)
    }
  )

  if (is.null(flux_data)) {

    cat(
      "  Skipped: file read failure.\n"
    )

    next
  }

  if (!"YEAR" %in% names(flux_data)) {

    cat(
      "  Skipped: YEAR column absent.\n"
    )

    next
  }

  flux_data$YEAR <- as.integer(
    flux_data$YEAR
  )

  flux_data <- flux_data[
    order(flux_data$YEAR),
    ,
    drop = FALSE
  ]

  for (flux_variable in flux_variables) {

    if (!flux_variable %in% names(flux_data)) {

      cat(
        "  ",
        flux_variable,
        ": column absent.\n",
        sep = ""
      )

      next
    }

    flux_values <- as.numeric(
      flux_data[[flux_variable]]
    )

    adjustment <- run_adjustment_diagnostic(
      flux_values = flux_values,
      flux_years = flux_data$YEAR,
      pcs_all = site_pca$pcs
    )

    if (
      adjustment$status %in% c(
        "insufficient_data",
        "matching_failure",
        "invalid_predictors"
      )
    ) {

      cat(
        "  ",
        flux_variable,
        ": ",
        adjustment$status,
        "\n",
        sep = ""
      )

      next
    }

    n_valid <- length(
      adjustment$years
    )

    record_group <- assign_record_group(
      n_valid
    )

    if (n_valid < minimum_primary_years) {

      cat(
        "  ",
        flux_variable,
        ": <15 valid years, excluded from A–C diagnostics.\n",
        sep = ""
      )

      next
    }

    for (window in moving_average_windows) {

      window_result <- compute_window_diagnostics(
        adjusted_values = adjustment$adjusted,
        years = adjustment$years,
        window = window
      )

      if (is.null(window_result)) {

        cat(
          "  ",
          flux_variable,
          " MA-",
          window,
          ": insufficient smoothed observations.\n",
          sep = ""
        )

        next
      }

      window_result$site_id <- site_id
      window_result$flux <- flux_variable
      window_result$group <- record_group
      window_result$n_valid_flux_years <- n_valid
      window_result$adjustment_status <- adjustment$status
      window_result$r2 <- adjustment$r2
      window_result$pca_variance_5pc <- (
        site_pca$cumulative_variance
      )

      site_level_results[[length(site_level_results) + 1]] <- window_result

    }  # closes: for (window in moving_average_windows)

    cat(
      "  ",
      flux_variable,
      ": ",
      n_valid,
      " years, Group ",
      record_group,
      ", status = ",
      adjustment$status,
      "\n",
      sep = ""
    )

  }  # closes: for (flux_variable in flux_variables)

}  # closes: for (flux_file in flux_files)


# 13. COMBINE SITE-LEVEL RESULTS

if (length(site_level_results) == 0) {
  stop(
    "No valid site-level diagnostics were produced."
  )
}

site_level_results <- bind_rows(
  site_level_results
)

site_level_results <- site_level_results %>%
  select(
    site_id,
    flux,
    group,
    window,
    n_valid_flux_years,
    full_start_year,
    full_end_year,
    matched_start_year,
    matched_end_year,
    n_full,
    n_matched,
    years_removed,
    adjustment_status,
    r2,
    pca_variance_5pc,
    everything()
  ) %>%
  arrange(
    flux,
    window,
    group,
    site_id
  )

site_level_results$window_label <- paste0(
  "MA-",
  site_level_results$window
)

site_level_results$group <- factor(
  site_level_results$group,
  levels = c(
    "A",
    "B",
    "C"
  )
)

site_level_results$flux <- factor(
  site_level_results$flux,
  levels = c(
    "NEE",
    "GPP",
    "RECO"
  )
)

site_level_results$window_label <- factor(
  site_level_results$window_label,
  levels = c(
    "MA-5",
    "MA-8"
  )
)


# 14. APPLY VALID ToE PAIR FILTER FOR REPORTED ToE COMPARISONS
# The slope and noise diagnostics are retained even when ToE exceeds 150.
# A separate flag identifies rows valid under the primary ToE threshold.

site_level_results <- site_level_results %>%
  mutate(
    valid_toe_pair = (
      !is.na(toe_adj_full) &
        !is.na(toe_ma) &
        toe_adj_full <= toe_limit &
        toe_ma <= toe_limit
    )
  )


# 15. DECOMPOSITION CONSISTENCY CHECK

decomposition_failures <- site_level_results %>%
  filter(
    !is.na(decomposition_difference),
    abs(decomposition_difference) > 0.02
  )

matched_decomposition_failures <- site_level_results %>%
  filter(
    !is.na(matched_decomposition_difference),
    abs(matched_decomposition_difference) > 0.02
  )

if (nrow(decomposition_failures) > 0) {
  warning(
    nrow(decomposition_failures),
    " rows failed the full-record ToE decomposition tolerance."
  )
}

if (nrow(matched_decomposition_failures) > 0) {
  warning(
    nrow(matched_decomposition_failures),
    " rows failed the matched-span decomposition tolerance."
  )
}


# 16. FLUX-LEVEL SUMMARY

summary_flux <- site_level_results %>%
  group_by(
    flux,
    window_label
  ) %>%
  summarise(
    n_sites = n(),

    median_slope_adj_full = median(
      slope_adj_full,
      na.rm = TRUE
    ),

    median_slope_adj_matched = median(
      slope_adj_matched,
      na.rm = TRUE
    ),

    median_slope_ma = median(
      slope_ma,
      na.rm = TRUE
    ),

    median_slope_edge_percent = median(
      slope_edge_percent,
      na.rm = TRUE
    ),

    median_slope_smoothing_percent = median(
      slope_smoothing_percent,
      na.rm = TRUE
    ),

    median_slope_total_percent = median(
      slope_total_percent,
      na.rm = TRUE
    ),

    mean_slope_total_percent = mean(
      slope_total_percent,
      na.rm = TRUE
    ),

    slope_increase_n = sum(
      slope_total_class == "Increase",
      na.rm = TRUE
    ),

    slope_decrease_n = sum(
      slope_total_class == "Decrease",
      na.rm = TRUE
    ),

    slope_unchanged_n = sum(
      slope_total_class ==
        "Approximately unchanged",
      na.rm = TRUE
    ),

    slope_increase_percent = 100 * mean(
      slope_total_class == "Increase",
      na.rm = TRUE
    ),

    slope_decrease_percent = 100 * mean(
      slope_total_class == "Decrease",
      na.rm = TRUE
    ),

    slope_unchanged_percent = 100 * mean(
      slope_total_class ==
        "Approximately unchanged",
      na.rm = TRUE
    ),

    median_noise_edge_percent = median(
      noise_edge_percent,
      na.rm = TRUE
    ),

    median_noise_smoothing_percent = median(
      noise_smoothing_percent,
      na.rm = TRUE
    ),

    median_noise_total_percent = median(
      noise_total_percent,
      na.rm = TRUE
    ),

    median_toe_edge_percent = median(
      toe_edge_percent,
      na.rm = TRUE
    ),

    median_toe_smoothing_percent = median(
      toe_smoothing_percent,
      na.rm = TRUE
    ),

    median_toe_total_percent = median(
      toe_total_percent,
      na.rm = TRUE
    ),

    median_noise_factor_total = median(
      noise_factor_total,
      na.rm = TRUE
    ),

    median_signal_factor_total = median(
      signal_factor_total,
      na.rm = TRUE
    ),

    median_toe_factor_total = median(
      toe_factor_total,
      na.rm = TRUE
    ),

    n_valid_toe_pairs = sum(
      valid_toe_pair,
      na.rm = TRUE
    ),

    .groups = "drop"
  )


# 17. GROUP-LEVEL SUMMARY

summary_group <- site_level_results %>%
  group_by(
    flux,
    window_label,
    group
  ) %>%
  summarise(
    n_sites = n(),

    median_slope_edge_percent = median(
      slope_edge_percent,
      na.rm = TRUE
    ),

    median_slope_smoothing_percent = median(
      slope_smoothing_percent,
      na.rm = TRUE
    ),

    median_slope_total_percent = median(
      slope_total_percent,
      na.rm = TRUE
    ),

    median_noise_edge_percent = median(
      noise_edge_percent,
      na.rm = TRUE
    ),

    median_noise_smoothing_percent = median(
      noise_smoothing_percent,
      na.rm = TRUE
    ),

    median_noise_total_percent = median(
      noise_total_percent,
      na.rm = TRUE
    ),

    median_toe_edge_percent = median(
      toe_edge_percent,
      na.rm = TRUE
    ),

    median_toe_smoothing_percent = median(
      toe_smoothing_percent,
      na.rm = TRUE
    ),

    median_toe_total_percent = median(
      toe_total_percent,
      na.rm = TRUE
    ),

    slope_increase_percent = 100 * mean(
      slope_total_class == "Increase",
      na.rm = TRUE
    ),

    slope_decrease_percent = 100 * mean(
      slope_total_class == "Decrease",
      na.rm = TRUE
    ),

    slope_unchanged_percent = 100 * mean(
      slope_total_class ==
        "Approximately unchanged",
      na.rm = TRUE
    ),

    .groups = "drop"
  )


# 18. MATCHED-SPAN SMOOTHING SUMMARY
# This is the cleanest estimate of the smoothing effect because both series
# use exactly the same retained years.

summary_matched <- site_level_results %>%
  group_by(
    flux,
    window_label
  ) %>%
  summarise(
    n_sites = n(),

    median_slope_smoothing_percent = median(
      slope_smoothing_percent,
      na.rm = TRUE
    ),

    q25_slope_smoothing_percent = quantile(
      slope_smoothing_percent,
      0.25,
      na.rm = TRUE
    ),

    q75_slope_smoothing_percent = quantile(
      slope_smoothing_percent,
      0.75,
      na.rm = TRUE
    ),

    median_noise_smoothing_percent = median(
      noise_smoothing_percent,
      na.rm = TRUE
    ),

    q25_noise_smoothing_percent = quantile(
      noise_smoothing_percent,
      0.25,
      na.rm = TRUE
    ),

    q75_noise_smoothing_percent = quantile(
      noise_smoothing_percent,
      0.75,
      na.rm = TRUE
    ),

    median_toe_smoothing_percent = median(
      toe_smoothing_percent,
      na.rm = TRUE
    ),

    q25_toe_smoothing_percent = quantile(
      toe_smoothing_percent,
      0.25,
      na.rm = TRUE
    ),

    q75_toe_smoothing_percent = quantile(
      toe_smoothing_percent,
      0.75,
      na.rm = TRUE
    ),

    .groups = "drop"
  )


# 19. SAVE NUMERICAL OUTPUTS

site_level_file <- file.path(
  results_dir,
  "27_MA_signal_noise_site_level.csv"
)

summary_flux_file <- file.path(
  results_dir,
  "27_MA_signal_noise_summary_flux.csv"
)

summary_group_file <- file.path(
  results_dir,
  "27_MA_signal_noise_summary_group.csv"
)

summary_matched_file <- file.path(
  results_dir,
  "27_MA_signal_noise_summary_matched_span.csv"
)

decomposition_file <- file.path(
  results_dir,
  "27_MA_signal_noise_decomposition.csv"
)

write.csv(
  site_level_results,
  site_level_file,
  row.names = FALSE
)

write.csv(
  summary_flux,
  summary_flux_file,
  row.names = FALSE
)

write.csv(
  summary_group,
  summary_group_file,
  row.names = FALSE
)

write.csv(
  summary_matched,
  summary_matched_file,
  row.names = FALSE
)

write.csv(
  site_level_results %>%
    select(
      site_id,
      flux,
      group,
      window_label,
      noise_factor_total,
      signal_factor_total,
      toe_factor_total,
      decomposition_product,
      decomposition_difference,
      noise_factor_matched,
      signal_factor_matched,
      toe_factor_matched,
      matched_decomposition_product,
      matched_decomposition_difference
    ),
  decomposition_file,
  row.names = FALSE
)


# 20. FIGURE THEME

diagnostic_theme <- theme_classic(
  base_size = 11
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 12
    ),

    plot.subtitle = element_text(
      size = 10
    ),

    strip.text = element_text(
      face = "bold"
    ),

    legend.position = "bottom",

    axis.title = element_text(
      size = 10
    ),

    axis.text = element_text(
      size = 9
    )
  )


# 21. FIGURE A — ADJUSTED MATCHED-SPAN VS MA SLOPE

slope_scatter <- ggplot(
  site_level_results,
  aes(
    x = slope_adj_matched,
    y = slope_ma,
    shape = group
  )
) +

  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.6
  ) +

  geom_point(
    alpha = 0.7,
    size = 2.1
  ) +

  facet_grid(
    window_label ~ flux,
    scales = "free"
  ) +

  labs(
    title = "Matched-span trend magnitude comparison",
    subtitle = paste0(
      "Points above the 1:1 line indicate larger |S| after smoothing; ",
      "both series use identical retained years."
    ),
    x = expression(
      "|"*S[adjusted*", matched span"]*"|"
    ),
    y = expression(
      "|"*S[MA]*"|"
    ),
    shape = "Record group"
  ) +

  coord_cartesian() +

  diagnostic_theme

slope_scatter_file <- file.path(
  diagnostic_figure_dir,
  "27A_adjusted_vs_MA_slope_matched_span.png"
)

ggsave(
  slope_scatter_file,
  slope_scatter,
  width = 10.5,
  height = 7.5,
  units = "in",
  dpi = 500,
  bg = "white"
)


# 22. FIGURE B — SLOPE CHANGE DISTRIBUTION

slope_distribution <- ggplot(
  site_level_results,
  aes(
    x = window_label,
    y = slope_total_percent
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_hline(
    yintercept = c(
      -slope_no_change_tolerance,
      slope_no_change_tolerance
    ),
    linetype = "dotted",
    linewidth = 0.4
  ) +

  geom_boxplot(
    outlier.shape = NA,
    width = 0.58
  ) +

  geom_jitter(
    aes(
      shape = group
    ),
    width = 0.12,
    alpha = 0.55,
    size = 1.6
  ) +

  facet_wrap(
    ~flux,
    scales = "free_y"
  ) +

  labs(
    title = "Total change in trend magnitude after moving-average analysis",
    subtitle = paste0(
      "Adjusted full record to MA series; dotted lines show ±",
      slope_no_change_tolerance,
      "%."
    ),
    x = NULL,
    y = "Change in |S| (%)",
    shape = "Record group"
  ) +

  diagnostic_theme

slope_distribution_file <- file.path(
  diagnostic_figure_dir,
  "27B_slope_percent_change_distribution.png"
)

ggsave(
  slope_distribution_file,
  slope_distribution,
  width = 10,
  height = 5.8,
  units = "in",
  dpi = 500,
  bg = "white"
)


# 23. FIGURE C — EDGE VS SMOOTHING EFFECT ON SLOPE

slope_components_long <- site_level_results %>%
  select(
    site_id,
    flux,
    group,
    window_label,
    slope_edge_percent,
    slope_smoothing_percent
  ) %>%
  pivot_longer(
    cols = c(
      slope_edge_percent,
      slope_smoothing_percent
    ),
    names_to = "component",
    values_to = "percent_change"
  ) %>%
  mutate(
    component = recode(
      component,
      slope_edge_percent = "Edge truncation",
      slope_smoothing_percent = "Smoothing"
    )
  )

slope_components <- ggplot(
  slope_components_long,
  aes(
    x = component,
    y = percent_change
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_boxplot(
    outlier.shape = NA,
    width = 0.6
  ) +

  geom_jitter(
    aes(
      shape = group
    ),
    width = 0.13,
    alpha = 0.5,
    size = 1.4
  ) +

  facet_grid(
    window_label ~ flux,
    scales = "free_y"
  ) +

  labs(
    title = "Separation of record-edge and smoothing effects on |S|",
    x = NULL,
    y = "Change in trend magnitude (%)",
    shape = "Record group"
  ) +

  diagnostic_theme

slope_components_file <- file.path(
  diagnostic_figure_dir,
  "27C_slope_edge_vs_smoothing_effects.png"
)

ggsave(
  slope_components_file,
  slope_components,
  width = 10.5,
  height = 7.2,
  units = "in",
  dpi = 500,
  bg = "white"
)


# 24. FIGURE D — NOISE AND SIGNAL DECOMPOSITION

decomposition_long <- site_level_results %>%
  select(
    site_id,
    flux,
    group,
    window_label,
    noise_factor_total,
    signal_factor_total,
    toe_factor_total
  ) %>%
  pivot_longer(
    cols = c(
      noise_factor_total,
      signal_factor_total,
      toe_factor_total
    ),
    names_to = "factor_type",
    values_to = "factor"
  ) %>%
  mutate(
    factor_type = recode(
      factor_type,
      noise_factor_total = "Noise factor",
      signal_factor_total = "Signal factor",
      toe_factor_total = "Observed ToE factor"
    ),

    factor_type = factor(
      factor_type,
      levels = c(
        "Noise factor",
        "Signal factor",
        "Observed ToE factor"
      )
    )
  )

decomposition_plot <- ggplot(
  decomposition_long,
  aes(
    x = factor_type,
    y = factor
  )
) +

  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_boxplot(
    outlier.shape = NA,
    width = 0.62
  ) +

  geom_jitter(
    aes(
      shape = group
    ),
    width = 0.13,
    alpha = 0.5,
    size = 1.35
  ) +

  facet_grid(
    window_label ~ flux,
    scales = "free_y"
  ) +

  labs(
    title = "Decomposition of MA-based ToE change",
    subtitle = paste0(
      "ToE factor = noise factor × signal factor; ",
      "values below 1 advance emergence."
    ),
    x = NULL,
    y = "Multiplicative factor",
    shape = "Record group"
  ) +

  diagnostic_theme +

  theme(
    axis.text.x = element_text(
      angle = 20,
      hjust = 1
    )
  )

decomposition_plot_file <- file.path(
  diagnostic_figure_dir,
  "27D_ToE_noise_signal_decomposition.png"
)

ggsave(
  decomposition_plot_file,
  decomposition_plot,
  width = 11,
  height = 7.5,
  units = "in",
  dpi = 500,
  bg = "white"
)


# 25. FIGURE E — RECORD-GROUP COMPARISON

group_comparison <- ggplot(
  site_level_results,
  aes(
    x = group,
    y = slope_total_percent
  )
) +

  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.5
  ) +

  geom_boxplot(
    outlier.shape = NA,
    width = 0.62
  ) +

  geom_jitter(
    width = 0.12,
    alpha = 0.5,
    size = 1.45
  ) +

  facet_grid(
    window_label ~ flux,
    scales = "free_y"
  ) +

  labs(
    title = "Moving-average slope changes by record-length group",
    x = "Record-length group",
    y = "Total change in |S| (%)"
  ) +

  diagnostic_theme +

  theme(
    legend.position = "none"
  )

group_comparison_file <- file.path(
  diagnostic_figure_dir,
  "27E_slope_change_by_record_group.png"
)

ggsave(
  group_comparison_file,
  group_comparison,
  width = 10.5,
  height = 7.2,
  units = "in",
  dpi = 500,
  bg = "white"
)


# 26. COMBINED DIAGNOSTIC FIGURE

combined_diagnostic <- (
  slope_scatter /
    slope_components /
    decomposition_plot
) +

  plot_layout(
    heights = c(
      1,
      1,
      1.1
    )
  ) +

  plot_annotation(
    title = "Network-wide moving-average signal and noise diagnostics",

    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 15,
        hjust = 0.5
      )
    )
  )

combined_diagnostic_file <- file.path(
  diagnostic_figure_dir,
  "27_combined_MA_signal_noise_diagnostics.pdf"
)

ggsave(
  combined_diagnostic_file,
  combined_diagnostic,
  width = 12,
  height = 20,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# 27. PRINT KEY SUMMARIES

cat("\n")
cat("============================================================\n")
cat("FLUX-LEVEL SUMMARY\n")
cat("============================================================\n")

print(
  summary_flux,
  n = Inf,
  width = Inf
)

cat("\n")
cat("============================================================\n")
cat("MATCHED-SPAN SMOOTHING SUMMARY\n")
cat("============================================================\n")

print(
  summary_matched,
  n = Inf,
  width = Inf
)

cat("\n")
cat("============================================================\n")
cat("GROUP-LEVEL SUMMARY\n")
cat("============================================================\n")

print(
  summary_group,
  n = Inf,
  width = Inf
)


# 28. SAVE SESSION INFORMATION

session_info_file <- file.path(
  results_dir,
  "27_MA_signal_noise_sessionInfo.txt"
)

capture.output(
  sessionInfo(),
  file = session_info_file
)


# 29. FINAL REPORT

cat("\n")
cat("============================================================\n")
cat("SCRIPT COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")

cat("\nNumerical outputs\n")
cat("-----------------\n")

cat(
  site_level_file,
  "\n"
)

cat(
  summary_flux_file,
  "\n"
)

cat(
  summary_group_file,
  "\n"
)

cat(
  summary_matched_file,
  "\n"
)

cat(
  decomposition_file,
  "\n"
)

cat("\nDiagnostic figures\n")
cat("------------------\n")

cat(
  slope_scatter_file,
  "\n"
)

cat(
  slope_distribution_file,
  "\n"
)

cat(
  slope_components_file,
  "\n"
)

cat(
  decomposition_plot_file,
  "\n"
)

cat(
  group_comparison_file,
  "\n"
)

cat(
  combined_diagnostic_file,
  "\n"
)

cat("\n")
cat(
  "Total diagnostic rows:",
  nrow(site_level_results),
  "\n"
)

cat(
  "Unique sites:",
  n_distinct(site_level_results$site_id),
  "\n"
)

cat(
  "Decomposition failures:",
  nrow(decomposition_failures),
  "\n"
)

cat(
  "Matched-span decomposition failures:",
  nrow(matched_decomposition_failures),
  "\n"
)

cat("\nDone.\n")


