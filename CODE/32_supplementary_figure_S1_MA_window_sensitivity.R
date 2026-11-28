# Compare moving-average windows using the same sites.

rm(list = ls())

required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "zoo"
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

library(dplyr)
library(tidyr)
library(ggplot2)
library(zoo)


# 2. USER SETTINGS

root <- getwd()

toe_limit <- 150
ma_windows <- 4:8
min_smoothed_years <- 12

flux_levels <- c("NEE", "GPP", "RECO")
group_levels <- c("A", "B", "C")

figure_width <- 11.8
figure_height <- 4.7
figure_dpi <- 600


# 3. FILE PATHS

adjusted_dir <- file.path(
  root,
  "DATA_INTERMEDIATE",
  "adjusted_series"
)

filtered_toe_file <- file.path(
  root,
  "DATA_OUTPUT",
  "04_toe_results_filtered.csv"
)

toe_function_file <- file.path(
  root,
  "CODE",
  "calculate_toe_function.R"
)

figure_dir <- file.path(
  root,
  "FIGURES",
  "supplementary"
)

output_dir <- file.path(
  root,
  "DATA_OUTPUT"
)

site_output_file <- file.path(
  output_dir,
  "32_MA_window_sensitivity_site_level_ratios.csv"
)

complete_case_output_file <- file.path(
  output_dir,
  "32_MA_window_sensitivity_complete_case_sites.csv"
)

summary_output_file <- file.path(
  output_dir,
  "32_MA_window_sensitivity_ratio_summary.csv"
)

table_s7_output_file <- file.path(
  output_dir,
  "32_Table_S7_source_summary.csv"
)

png_output_file <- file.path(
  figure_dir,
  "Figure_S1_MA_window_sensitivity_ratios.png"
)

pdf_output_file <- file.path(
  figure_dir,
  "Figure_S1_MA_window_sensitivity_ratios.pdf"
)

session_output_file <- file.path(
  output_dir,
  "32_MA_window_sensitivity_sessionInfo.txt"
)

dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)


# 4. CHECK REQUIRED INPUTS

if (!dir.exists(adjusted_dir)) {
  stop(
    "Adjusted-series directory was not found:\n",
    adjusted_dir
  )
}

if (!file.exists(filtered_toe_file)) {
  stop(
    "Filtered ToE file was not found:\n",
    filtered_toe_file,
    "\nRun Scripts 01-04 first."
  )
}

if (!file.exists(toe_function_file)) {
  stop(
    "calculate_toe_function.R was not found:\n",
    toe_function_file
  )
}

# Source the archived project function so this script remains linked to the
# main workflow and its Method A definition.
source(toe_function_file)


# 5. HELPER FUNCTIONS

median_safe <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  median(x, na.rm = TRUE)
}

quantile_safe <- function(x, probability) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(
    quantile(
      x,
      probs = probability,
      na.rm = TRUE,
      names = FALSE,
      type = 7
    )
  )
}

safe_ratio <- function(numerator, denominator) {
  if (
    !is.finite(numerator) ||
    !is.finite(denominator) ||
    abs(denominator) < .Machine$double.eps
  ) {
    return(NA_real_)
  }
  numerator / denominator
}

get_column_or_na <- function(data, column_name) {
  if (!column_name %in% names(data)) {
    return(rep(NA_real_, nrow(data)))
  }

  suppressWarnings(
    as.numeric(data[[column_name]])
  )
}

# Exact, unrounded Method A components.
# This mirrors calculate_toe() but avoids ratio distortion caused by rounding
# slope, noise and ToE before the site-level ratios are calculated.
calculate_toe_components_exact <- function(y) {
  y <- as.numeric(y)
  y_clean <- y[is.finite(y)]
  valid_years <- length(y_clean)

  if (valid_years < 6) {
    return(list(
      valid_years = valid_years,
      baseline_years = NA_integer_,
      noise = NA_real_,
      slope = NA_real_,
      signal = NA_real_,
      toe = NA_real_
    ))
  }

  baseline_years <- min(floor(valid_years / 2), 10)
  baseline_values <- y_clean[seq_len(baseline_years)]
  noise_value <- sd(baseline_values)

  time_index <- seq_len(valid_years)
  trend_model <- lm(y_clean ~ time_index)
  slope_value <- unname(coef(trend_model)[2])
  signal_value <- abs(slope_value)

  toe_value <- if (
    is.finite(noise_value) &&
    is.finite(signal_value) &&
    signal_value >= 0.0001
  ) {
    2 * noise_value / signal_value
  } else {
    NA_real_
  }

  list(
    valid_years = valid_years,
    baseline_years = baseline_years,
    noise = noise_value,
    slope = slope_value,
    signal = signal_value,
    toe = toe_value
  )
}

calculate_centered_ma <- function(y, window) {
  zoo::rollmean(
    as.numeric(y),
    k = window,
    fill = NA_real_,
    align = "center",
    na.rm = FALSE
  )
}


# 6. READ FILTERED ANNUAL TOE RESULTS

toe_filtered <- read.csv(
  filtered_toe_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_toe_columns <- c(
  "site_id",
  "group_NEE",
  "group_GPP",
  "group_RECO",
  "NEE_raw_toe",
  "NEE_adj_toe",
  "GPP_raw_toe",
  "GPP_adj_toe",
  "RECO_raw_toe",
  "RECO_adj_toe"
)

missing_toe_columns <- setdiff(
  required_toe_columns,
  names(toe_filtered)
)

if (length(missing_toe_columns) > 0) {
  stop(
    "04_toe_results_filtered.csv is missing required columns:\n",
    paste(missing_toe_columns, collapse = ", ")
  )
}

toe_filtered$site_id <- as.character(toe_filtered$site_id)


# 7. IDENTIFY ADJUSTED-SERIES FILES

site_files <- list.files(
  adjusted_dir,
  pattern = "_adjusted_series\\.csv$",
  full.names = TRUE
)

if (length(site_files) == 0) {
  stop(
    "No adjusted-series CSV files were found in:\n",
    adjusted_dir
  )
}

cat("\nAdjusted-series files found:", length(site_files), "\n")


# 8. CALCULATE SITE-LEVEL MATCHED-SPAN RATIOS

site_level_results <- list()
result_counter <- 1L

for (file_path in site_files) {

  site_id <- sub(
    "_adjusted_series\\.csv$",
    "",
    basename(file_path)
  )

  toe_row <- toe_filtered %>%
    filter(site_id == !!site_id)

  if (nrow(toe_row) != 1) {
    next
  }

  annual_data <- read.csv(
    file_path,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  for (flux_name in flux_levels) {

    group_column <- paste0("group_", flux_name)
    raw_toe_column <- paste0(flux_name, "_raw_toe")
    adjusted_toe_column <- paste0(flux_name, "_adj_toe")
    adjusted_series_column <- paste0(flux_name, "_adj")

    site_group <- as.character(toe_row[[group_column]][1])

    annual_raw_toe <- suppressWarnings(
      as.numeric(toe_row[[raw_toe_column]][1])
    )

    annual_adjusted_toe <- suppressWarnings(
      as.numeric(toe_row[[adjusted_toe_column]][1])
    )

    # Primary analysis eligibility.
    if (!site_group %in% group_levels) next

    # The filtered file already contains the paired annual-ToE rule. Requiring
    # both values to be finite preserves the same eligible annual sample.
    if (
      !is.finite(annual_raw_toe) ||
      !is.finite(annual_adjusted_toe)
    ) {
      next
    }

    if (!adjusted_series_column %in% names(annual_data)) {
      warning(
        "Column ", adjusted_series_column,
        " was not found for site ", site_id, "."
      )
      next
    }

    adjusted_series <- get_column_or_na(
      annual_data,
      adjusted_series_column
    )

    full_adjusted_components <- calculate_toe_components_exact(
      adjusted_series
    )

    if (
      !is.finite(full_adjusted_components$toe) ||
      full_adjusted_components$toe > toe_limit
    ) {
      next
    }

    for (ma_window in ma_windows) {

      ma_series <- calculate_centered_ma(
        adjusted_series,
        ma_window
      )

      # These indices define the exact temporal support of the moving-average
      # series. The annual adjusted comparator is restricted to the same years.
      matched_indices <- which(
        is.finite(ma_series) &
          is.finite(adjusted_series)
      )

      if (length(matched_indices) < min_smoothed_years) {
        next
      }

      matched_adjusted_series <- adjusted_series[matched_indices]
      matched_ma_series <- ma_series[matched_indices]

      matched_adjusted_components <- calculate_toe_components_exact(
        matched_adjusted_series
      )

      ma_components <- calculate_toe_components_exact(
        matched_ma_series
      )

      valid_pair <- (
        is.finite(matched_adjusted_components$noise) &&
          is.finite(matched_adjusted_components$signal) &&
          is.finite(matched_adjusted_components$toe) &&
          is.finite(ma_components$noise) &&
          is.finite(ma_components$signal) &&
          is.finite(ma_components$toe) &&
          matched_adjusted_components$toe <= toe_limit &&
          ma_components$toe <= toe_limit
      )

      if (!valid_pair) {
        next
      }

      noise_ratio <- safe_ratio(
        ma_components$noise,
        matched_adjusted_components$noise
      )

      signal_ratio <- safe_ratio(
        ma_components$signal,
        matched_adjusted_components$signal
      )

      toe_ratio <- safe_ratio(
        ma_components$toe,
        matched_adjusted_components$toe
      )

      # Edge-effect ratios quantify the influence of shortening the adjusted
      # annual record before smoothing is applied.
      edge_noise_ratio <- safe_ratio(
        matched_adjusted_components$noise,
        full_adjusted_components$noise
      )

      edge_signal_ratio <- safe_ratio(
        matched_adjusted_components$signal,
        full_adjusted_components$signal
      )

      edge_toe_ratio <- safe_ratio(
        matched_adjusted_components$toe,
        full_adjusted_components$toe
      )

      site_level_results[[result_counter]] <- data.frame(
        site_id = site_id,
        flux = flux_name,
        group = site_group,
        window = ma_window,
        window_label = paste0("MA-", ma_window),

        annual_raw_toe_filtered = annual_raw_toe,
        annual_adjusted_toe_filtered = annual_adjusted_toe,

        full_adjusted_n = full_adjusted_components$valid_years,
        matched_n = matched_adjusted_components$valid_years,

        full_adjusted_noise = full_adjusted_components$noise,
        full_adjusted_signal = full_adjusted_components$signal,
        full_adjusted_toe = full_adjusted_components$toe,

        matched_adjusted_noise = matched_adjusted_components$noise,
        matched_adjusted_signal = matched_adjusted_components$signal,
        matched_adjusted_toe = matched_adjusted_components$toe,

        ma_noise = ma_components$noise,
        ma_signal = ma_components$signal,
        ma_toe = ma_components$toe,

        noise_ratio = noise_ratio,
        signal_ratio = signal_ratio,
        toe_ratio = toe_ratio,

        edge_noise_ratio = edge_noise_ratio,
        edge_signal_ratio = edge_signal_ratio,
        edge_toe_ratio = edge_toe_ratio,

        edge_noise_change_pct = 100 * (edge_noise_ratio - 1),
        edge_signal_change_pct = 100 * (edge_signal_ratio - 1),
        edge_toe_change_pct = 100 * (edge_toe_ratio - 1),

        stringsAsFactors = FALSE
      )

      result_counter <- result_counter + 1L
    }
  }

  cat("Completed:", site_id, "\n")
}

if (length(site_level_results) == 0) {
  stop(
    "No site-level matched-span results were generated.\n",
    "The input paths are valid, so inspect MA validity and ToE filters."
  )
}

site_level_results <- bind_rows(site_level_results) %>%
  mutate(
    flux = factor(flux, levels = flux_levels),
    group = factor(group, levels = group_levels),
    window = as.integer(window)
  ) %>%
  arrange(flux, site_id, window)

write.csv(
  site_level_results,
  site_output_file,
  row.names = FALSE
)


# 9. COMPLETE-CASE SITE SELECTION
# Complete-case selection is performed separately for each flux. A site must
# have finite N, |S| and ToE ratios for every window MA-4 through MA-8.

complete_case_sites <- site_level_results %>%
  mutate(
    valid_ratio_set = (
      is.finite(noise_ratio) &
        is.finite(signal_ratio) &
        is.finite(toe_ratio)
    )
  ) %>%
  group_by(flux, site_id) %>%
  summarise(
    n_valid_windows = n_distinct(window[valid_ratio_set]),
    complete_case = (
      n_valid_windows == length(ma_windows) &&
        all(ma_windows %in% window[valid_ratio_set])
    ),
    .groups = "drop"
  ) %>%
  filter(complete_case)

if (nrow(complete_case_sites) == 0) {
  stop(
    "No complete-case sites remained across MA-4 through MA-8."
  )
}

write.csv(
  complete_case_sites,
  complete_case_output_file,
  row.names = FALSE
)

complete_case_data <- site_level_results %>%
  semi_join(
    complete_case_sites,
    by = c("flux", "site_id")
  ) %>%
  filter(window %in% ma_windows) %>%
  arrange(flux, site_id, window)


# 10. QUALITY CONTROL: CONSTANT N WITHIN EACH FLUX

n_diagnostic <- complete_case_data %>%
  count(flux, window, name = "n_sites") %>%
  arrange(flux, window)

constant_n_check <- n_diagnostic %>%
  group_by(flux) %>%
  summarise(
    distinct_n_values = n_distinct(n_sites),
    .groups = "drop"
  )

if (any(constant_n_check$distinct_n_values != 1)) {
  stop(
    "Complete-case sample size is not constant across windows for at least ",
    "one flux."
  )
}

expected_rows_check <- complete_case_data %>%
  count(flux, site_id, name = "n_windows") %>%
  filter(n_windows != length(ma_windows))

if (nrow(expected_rows_check) > 0) {
  stop(
    "Some complete-case site-flux combinations do not contain exactly ",
    length(ma_windows), " windows."
  )
}


# 11. SUMMARIZE RATIOS FOR FIGURE S1

figure_summary <- complete_case_data %>%
  select(
    flux,
    site_id,
    window,
    noise_ratio,
    signal_ratio,
    toe_ratio
  ) %>%
  pivot_longer(
    cols = c(noise_ratio, signal_ratio, toe_ratio),
    names_to = "metric",
    values_to = "ratio"
  ) %>%
  group_by(flux, window, metric) %>%
  summarise(
    n = n(),
    median_ratio = median_safe(ratio),
    q25_ratio = quantile_safe(ratio, 0.25),
    q75_ratio = quantile_safe(ratio, 0.75),
    .groups = "drop"
  ) %>%
  mutate(
    flux = factor(flux, levels = flux_levels),
    metric = factor(
      metric,
      levels = c("noise_ratio", "signal_ratio", "toe_ratio"),
      labels = c(
        "A. Baseline noise, N",
        "B. Trend magnitude, |S|",
        "C. Time of Emergence"
      )
    ),
    main_window = window %in% c(5, 8)
  ) %>%
  arrange(metric, flux, window)

write.csv(
  figure_summary,
  summary_output_file,
  row.names = FALSE
)


# 12. TABLE S7 SOURCE SUMMARY
# Median ratios are calculated independently; therefore median(ToE ratio) is
# not expected to equal median(noise ratio) / median(signal ratio).

table_s7_summary <- complete_case_data %>%
  group_by(flux, window) %>%
  summarise(
    n = n(),

    noise_ratio_median = median_safe(noise_ratio),
    noise_ratio_q25 = quantile_safe(noise_ratio, 0.25),
    noise_ratio_q75 = quantile_safe(noise_ratio, 0.75),

    signal_ratio_median = median_safe(signal_ratio),
    signal_ratio_q25 = quantile_safe(signal_ratio, 0.25),
    signal_ratio_q75 = quantile_safe(signal_ratio, 0.75),

    toe_ratio_median = median_safe(toe_ratio),
    toe_ratio_q25 = quantile_safe(toe_ratio, 0.25),
    toe_ratio_q75 = quantile_safe(toe_ratio, 0.75),

    edge_noise_ratio_median = median_safe(edge_noise_ratio),
    edge_noise_ratio_q25 = quantile_safe(edge_noise_ratio, 0.25),
    edge_noise_ratio_q75 = quantile_safe(edge_noise_ratio, 0.75),

    edge_signal_ratio_median = median_safe(edge_signal_ratio),
    edge_signal_ratio_q25 = quantile_safe(edge_signal_ratio, 0.25),
    edge_signal_ratio_q75 = quantile_safe(edge_signal_ratio, 0.75),

    edge_toe_ratio_median = median_safe(edge_toe_ratio),
    edge_toe_ratio_q25 = quantile_safe(edge_toe_ratio, 0.25),
    edge_toe_ratio_q75 = quantile_safe(edge_toe_ratio, 0.75),

    .groups = "drop"
  ) %>%
  arrange(flux, window)

write.csv(
  table_s7_summary,
  table_s7_output_file,
  row.names = FALSE
)


# 13. REFERENCE-LINE DATA

noise_reference <- data.frame(
  window = ma_windows,
  ratio = 1 / sqrt(ma_windows),
  metric = factor(
    "A. Baseline noise, N",
    levels = levels(figure_summary$metric)
  )
)

unity_reference <- data.frame(
  metric = factor(
    c(
      "B. Trend magnitude, |S|",
      "C. Time of Emergence"
    ),
    levels = levels(figure_summary$metric)
  ),
  ratio = 1
)


# 14. CREATE FIGURE S1

flux_colors <- c(
  "NEE" = "#2C6DB2",
  "GPP" = "#2C8C5A",
  "RECO" = "#C05A3D"
)

position_offset <- position_dodge(width = 0.18)

figure_s1 <- ggplot(
  figure_summary,
  aes(
    x = window,
    y = median_ratio,
    colour = flux,
    group = flux
  )
) +

  # Unity references in the signal and ToE panels.
  geom_hline(
    data = unity_reference,
    aes(yintercept = ratio),
    inherit.aes = FALSE,
    linetype = "dotted",
    linewidth = 0.6,
    colour = "grey45"
  ) +

  # Approximate expectation for independent annual variability.
  geom_line(
    data = noise_reference,
    aes(x = window, y = ratio),
    inherit.aes = FALSE,
    linetype = "dashed",
    linewidth = 0.7,
    colour = "grey30"
  ) +

  # IQR across the fixed complete-case subset.
  geom_errorbar(
    aes(
      ymin = q25_ratio,
      ymax = q75_ratio
    ),
    width = 0.10,
    linewidth = 0.55,
    position = position_offset
  ) +

  geom_line(
    linewidth = 0.8,
    position = position_offset
  ) +

  geom_point(
    data = figure_summary %>% filter(!main_window),
    aes(fill = flux),
    shape = 21,
    size = 2.7,
    stroke = 0.75,
    position = position_offset
  ) +

  # MA-5 and MA-8 are emphasized because they are the focal windows used in
  # the main analysis.
  geom_point(
    data = figure_summary %>% filter(main_window),
    aes(fill = flux),
    shape = 21,
    size = 4.2,
    stroke = 0.9,
    position = position_offset
  ) +

  facet_wrap(
    ~ metric,
    nrow = 1,
    scales = "free_y"
  ) +

  scale_x_continuous(
    breaks = ma_windows,
    labels = paste0("MA-", ma_windows),
    expand = expansion(mult = c(0.04, 0.04))
  ) +

  scale_colour_manual(
    values = flux_colors,
    breaks = flux_levels
  ) +

  scale_fill_manual(
    values = flux_colors,
    breaks = flux_levels
  ) +

  labs(
    x = "Centered moving-average window",
    y = "Ratio relative to adjusted annual series\nover matched years",
    colour = NULL,
    fill = NULL
  ) +

  guides(
    colour = guide_legend(
      override.aes = list(
        linewidth = 0.9,
        size = 3.2
      )
    ),
    fill = "none"
  ) +

  theme_classic(base_size = 11) +

  theme(
    legend.position = "top",
    legend.justification = "center",

    axis.title.x = element_text(
      margin = margin(t = 9)
    ),

    axis.title.y = element_text(
      margin = margin(r = 9)
    ),

    axis.text = element_text(
      colour = "black"
    ),

    axis.line = element_line(
      linewidth = 0.5,
      colour = "black"
    ),

    axis.ticks = element_line(
      linewidth = 0.45,
      colour = "black"
    ),

    strip.background = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 11.3,
      margin = margin(b = 7)
    ),

    panel.spacing = grid::unit(1.0, "lines"),

    plot.margin = margin(
      t = 7,
      r = 9,
      b = 7,
      l = 7
    )
  )


# 15. SAVE FIGURE

ggsave(
  filename = png_output_file,
  plot = figure_s1,
  width = figure_width,
  height = figure_height,
  units = "in",
  dpi = figure_dpi,
  bg = "white"
)

ggsave(
  filename = pdf_output_file,
  plot = figure_s1,
  width = figure_width,
  height = figure_height,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# 16. SAVE SESSION INFORMATION

capture.output(
  sessionInfo(),
  file = session_output_file
)


# 17. PRINT FINAL CHECKS

cat("\n============================================================\n")
cat("SCRIPT 32 COMPLETED SUCCESSFULLY\n")
cat("============================================================\n\n")

cat("Complete-case sample sizes by flux:\n")
print(
  complete_case_sites %>%
    count(flux, name = "n_complete_case_sites"),
  n = Inf
)

cat("\nSample-size check across windows:\n")
  print(as.data.frame(n_diagnostic), row.names = FALSE)

cat("\nFigure summary:\n")
print(
  figure_summary %>%
    select(
      metric,
      flux,
      window,
      n,
      median_ratio,
      q25_ratio,
      q75_ratio
    ),
  n = Inf
)

cat("\nOutputs written to:\n")
cat("Site-level ratios: ", site_output_file, "\n", sep = "")
cat("Complete-case sites: ", complete_case_output_file, "\n", sep = "")
cat("Figure summary: ", summary_output_file, "\n", sep = "")
cat("Table S7 summary: ", table_s7_output_file, "\n", sep = "")
cat("PNG figure: ", png_output_file, "\n", sep = "")
cat("PDF figure: ", pdf_output_file, "\n", sep = "")
cat("Session information: ", session_output_file, "\n", sep = "")
