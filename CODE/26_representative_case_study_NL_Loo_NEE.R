# Plot the DK-Sor RECO example.

rm(list = ls())

required_packages <- c(
  "zoo",
  "ggplot2",
  "patchwork",
  "scales"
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

library(zoo)
library(ggplot2)
library(patchwork)
library(scales)


# 2. USER SETTINGS

site_id <- "DK-Sor"
flux_var <- "RECO"

ma5_window <- 5L
ma8_window <- 8L

min_smoothed_values <- 12L
toe_limit <- 150
validation_tolerance <- 0.05

root <- getwd()


# 3. FILE PATHS

adjusted_series_file <- file.path(
  root,
  "DATA_INTERMEDIATE",
  "adjusted_series",
  paste0(site_id, "_adjusted_series.csv")
)

filtered_results_file <- file.path(
  root,
  "DATA_OUTPUT",
  "04_toe_results_filtered.csv"
)

toe_function_file <- file.path(
  root,
  "CODE",
  "calculate_toe_function.R"
)

results_dir <- file.path(
  root,
  "DATA_OUTPUT"
)

figure_dir <- file.path(
  root,
  "FIGURES",
  "main"
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

required_files <- c(
  adjusted_series_file,
  filtered_results_file,
  toe_function_file
)

missing_files <- required_files[
  !file.exists(required_files)
]

if (length(missing_files) > 0) {
  stop(
    "Required files not found:\n",
    paste(missing_files, collapse = "\n")
  )
}

source(toe_function_file)

if (!exists("calculate_toe")) {
  stop(
    "calculate_toe() was not loaded from:\n",
    toe_function_file
  )
}


# 4. HELPER FUNCTIONS

find_column <- function(df, candidates, description) {

  found <- candidates[
    candidates %in% names(df)
  ]

  if (length(found) == 0) {
    stop(
      "Could not find ", description, ". Tried:\n",
      paste(candidates, collapse = ", ")
    )
  }

  if (length(found) > 1) {
    warning(
      "Multiple candidate columns found for ",
      description,
      ". Using ",
      found[1],
      "."
    )
  }

  found[1]
}


extract_numeric_value <- function(df, candidates, description) {

  column_name <- find_column(
    df,
    candidates,
    description
  )

  value <- suppressWarnings(
    as.numeric(df[[column_name]][1])
  )

  if (length(value) != 1 || is.na(value)) {
    stop(
      description,
      " is missing or non-numeric."
    )
  }

  value
}


summarize_toe_components <- function(y) {

  result <- calculate_toe(y)

  data.frame(
    valid_values = result$valid_years,
    baseline_years = result$baseline_years,
    slope = result$slope_A,
    trend_magnitude = abs(result$slope_A),
    baseline_noise = result$baseline_noise,
    reproduced_toe = result$ToE_A,
    stringsAsFactors = FALSE
  )
}


calculate_official_style_ma <- function(
    values,
    years,
    window,
    min_values = 12L
) {

  if (length(values) != length(years)) {
    stop(
      "Values and years have different lengths for MA-",
      window,
      "."
    )
  }

  # This is deliberately identical to the main workflow:
  # rollmean() is applied to the observation vector as stored.
  ma_values <- zoo::rollmean(
    values,
    k = window,
    fill = NA,
    align = "center"
  )

  valid <- !is.na(ma_values)

  if (sum(valid) < min_values) {
    stop(
      "Only ",
      sum(valid),
      " valid MA-",
      window,
      " values remain; at least ",
      min_values,
      " are required."
    )
  }

  list(
    values_full = as.numeric(ma_values),
    years_full = years,
    valid_mask = valid,
    values_valid = as.numeric(ma_values[valid]),
    years_valid = years[valid],
    diagnostic = summarize_toe_components(
      ma_values[valid]
    )
  )
}


validate_toe_identity <- function(
    toe,
    noise,
    slope,
    method,
    tolerance = 0.05
) {

  expected_toe <- 2 * noise / abs(slope)
  difference <- expected_toe - toe

  if (
    is.na(expected_toe) ||
    abs(difference) > tolerance
  ) {
    stop(
      method,
      " failed the ToE identity check.\n",
      "ToE: ", toe, "\n",
      "2N/|S|: ", expected_toe, "\n",
      "Difference: ", difference
    )
  }

  invisible(TRUE)
}


# 5. READ OFFICIAL FILTERED RESULTS

official_results <- read.csv(
  filtered_results_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

site_column <- find_column(
  official_results,
  c("site_id", "SITE_ID", "site", "Site"),
  "site ID column"
)

official_row <- official_results[
  official_results[[site_column]] == site_id,
  ,
  drop = FALSE
]

if (nrow(official_row) == 0) {
  stop(
    site_id,
    " was not found in:\n",
    filtered_results_file
  )
}

if (nrow(official_row) > 1) {
  stop(
    "More than one official-results row was found for ",
    site_id,
    "."
  )
}

status_candidates <- c(
  "status_RECO",
  "RECO_status",
  "status_reco"
)

status_found <- status_candidates[
  status_candidates %in% names(official_row)
]

if (length(status_found) > 0) {

  official_status <- as.character(
    official_row[[status_found[1]]][1]
  )

  if (!identical(official_status, "adjusted")) {
    stop(
      site_id,
      " RECO is not classified as adjusted.\n",
      "Official status: ",
      official_status
    )
  }

} else {
  official_status <- NA_character_
  warning(
    "No RECO adjustment-status column was found."
  )
}

official_toe <- c(
  Raw = extract_numeric_value(
    official_row,
    c("RECO_raw_toe", "RECO_raw"),
    "official RECO raw ToE"
  ),
  Adjusted = extract_numeric_value(
    official_row,
    c("RECO_adj_toe", "RECO_adj"),
    "official RECO adjusted ToE"
  ),
  `MA-5` = extract_numeric_value(
    official_row,
    c("RECO_ma5_toe", "RECO_ma5"),
    "official RECO MA-5 ToE"
  ),
  `MA-8` = extract_numeric_value(
    official_row,
    c("RECO_ma8_toe", "RECO_ma8"),
    "official RECO MA-8 ToE"
  )
)

if (any(official_toe > toe_limit)) {
  stop(
    "At least one official ToE exceeds ",
    toe_limit,
    " years."
  )
}


# 6. READ ARCHIVED ANNUAL SERIES

series_input <- read.csv(
  adjusted_series_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

year_column <- find_column(
  series_input,
  c("YEAR", "year", "Year"),
  "year column"
)

raw_column <- find_column(
  series_input,
  c("RECO_raw", "raw_RECO", "RECO"),
  "raw RECO column"
)

adjusted_column <- find_column(
  series_input,
  c("RECO_adj", "adjusted_RECO", "RECO_adjusted"),
  "adjusted RECO column"
)

series_data <- data.frame(
  year = as.integer(
    series_input[[year_column]]
  ),
  raw = suppressWarnings(
    as.numeric(series_input[[raw_column]])
  ),
  adjusted = suppressWarnings(
    as.numeric(series_input[[adjusted_column]])
  ),
  stringsAsFactors = FALSE
)

series_data <- series_data[
  order(series_data$year),
  ,
  drop = FALSE
]

if (anyDuplicated(series_data$year) > 0) {
  stop(
    "Duplicated years were found in:\n",
    adjusted_series_file
  )
}

if (all(is.na(series_data$raw))) {
  stop("The raw RECO series contains no valid values.")
}

if (all(is.na(series_data$adjusted))) {
  stop("The adjusted RECO series contains no valid values.")
}

n_rows <- nrow(series_data)
n_raw <- sum(!is.na(series_data$raw))
n_adjusted <- sum(!is.na(series_data$adjusted))

if (n_raw != n_adjusted) {
  stop(
    "Raw and adjusted valid-value counts differ.\n",
    "Raw: ",
    n_raw,
    "; adjusted: ",
    n_adjusted
  )
}

calendar_span <- max(series_data$year) - min(series_data$year) + 1
missing_calendar_years <- setdiff(
  seq.int(
    min(series_data$year),
    max(series_data$year)
  ),
  series_data$year
)

cat("\n")
cat("============================================================\n")
cat("DK-Sor RECO SERIES SUMMARY\n")
cat("============================================================\n")
cat(
  "Observation rows:      ",
  n_rows,
  "\n"
)
cat(
  "Valid raw values:      ",
  n_raw,
  "\n"
)
cat(
  "Valid adjusted values: ",
  n_adjusted,
  "\n"
)
cat(
  "Calendar span:         ",
  min(series_data$year),
  "-",
  max(series_data$year),
  " (",
  calendar_span,
  " years)\n",
  sep = ""
)

if (length(missing_calendar_years) > 0) {
  cat(
    "Calendar years absent from file: ",
    paste(missing_calendar_years, collapse = ", "),
    "\n"
  )
} else {
  cat(
    "Calendar years absent from file: none\n"
  )
}


# 7. OFFICIAL-STYLE MA-5 AND MA-8
# The moving averages below are calculated across consecutive valid
# observations in the archived series, exactly as in 03_calculate_toe.R.
#
# No missing calendar years are inserted before rollmean().

ma5 <- calculate_official_style_ma(
  values = series_data$adjusted,
  years = series_data$year,
  window = ma5_window,
  min_values = min_smoothed_values
)

ma8 <- calculate_official_style_ma(
  values = series_data$adjusted,
  years = series_data$year,
  window = ma8_window,
  min_values = min_smoothed_values
)

series_data$adjusted_ma5 <- ma5$values_full
series_data$adjusted_ma8 <- ma8$values_full


# 8. DIAGNOSTIC SLOPE, NOISE, AND REPRODUCED ToE

raw_diagnostic <- summarize_toe_components(
  series_data$raw
)

adjusted_diagnostic <- summarize_toe_components(
  series_data$adjusted
)

ma5_diagnostic <- ma5$diagnostic
ma8_diagnostic <- ma8$diagnostic

method_summary <- rbind(
  data.frame(
    method = "Raw annual",
    short_label = "Raw",
    raw_diagnostic,
    official_toe = unname(official_toe["Raw"]),
    stringsAsFactors = FALSE
  ),
  data.frame(
    method = "Adjusted annual",
    short_label = "Adjusted",
    adjusted_diagnostic,
    official_toe = unname(official_toe["Adjusted"]),
    stringsAsFactors = FALSE
  ),
  data.frame(
    method = "Adjusted MA-5",
    short_label = "MA-5",
    ma5_diagnostic,
    official_toe = unname(official_toe["MA-5"]),
    stringsAsFactors = FALSE
  ),
  data.frame(
    method = "Adjusted MA-8",
    short_label = "MA-8",
    ma8_diagnostic,
    official_toe = unname(official_toe["MA-8"]),
    stringsAsFactors = FALSE
  )
)

method_summary$method <- factor(
  method_summary$method,
  levels = c(
    "Raw annual",
    "Adjusted annual",
    "Adjusted MA-5",
    "Adjusted MA-8"
  )
)

method_summary$short_label <- factor(
  method_summary$short_label,
  levels = c(
    "Raw",
    "Adjusted",
    "MA-5",
    "MA-8"
  )
)

method_summary$toe_difference <- (
  method_summary$reproduced_toe -
    method_summary$official_toe
)


# 9. VALIDATE AGAINST OFFICIAL RESULTS

if (anyNA(method_summary$official_toe)) {
  stop("At least one official ToE is NA.")
}

if (anyNA(method_summary$slope)) {
  stop("At least one slope is NA.")
}

if (anyNA(method_summary$baseline_noise)) {
  stop("At least one baseline-noise estimate is NA.")
}

if (anyNA(method_summary$reproduced_toe)) {
  stop("At least one reproduced ToE is NA.")
}

validation_table <- data.frame(
  site_id = site_id,
  flux = flux_var,
  method = as.character(method_summary$method),
  official_toe = method_summary$official_toe,
  reproduced_toe = method_summary$reproduced_toe,
  difference = method_summary$toe_difference,
  matches = (
    abs(method_summary$toe_difference) <=
      validation_tolerance
  ),
  stringsAsFactors = FALSE
)

cat("\n")
cat("============================================================\n")
cat("OFFICIAL-ToE VALIDATION\n")
cat("============================================================\n")

print(
  validation_table,
  row.names = FALSE
)

if (any(!validation_table$matches)) {
  stop(
    paste0(
      "At least one locally reproduced ToE differs from the official ",
      "filtered result by more than ",
      validation_tolerance,
      " years.\n",
      "The figure was not created."
    )
  )
}

for (i in seq_len(nrow(method_summary))) {

  validate_toe_identity(
    toe = method_summary$reproduced_toe[i],
    noise = method_summary$baseline_noise[i],
    slope = method_summary$slope[i],
    method = as.character(
      method_summary$method[i]
    ),
    tolerance = validation_tolerance
  )
}

cat("\nAll four methods match the official workflow.\n")

cat("\n")
cat("============================================================\n")
cat("METHOD SUMMARY USED IN FIGURE\n")
cat("============================================================\n")

print(
  method_summary[
    ,
    c(
      "method",
      "valid_values",
      "baseline_years",
      "slope",
      "trend_magnitude",
      "baseline_noise",
      "official_toe"
    )
  ],
  row.names = FALSE
)


# 10. SAVE NUMERICAL OUTPUTS

series_output <- data.frame(
  site_id = site_id,
  flux = flux_var,
  observation_index = seq_len(nrow(series_data)),
  year = series_data$year,
  raw = series_data$raw,
  adjusted = series_data$adjusted,
  adjusted_ma5 = series_data$adjusted_ma5,
  adjusted_ma8 = series_data$adjusted_ma8,
  stringsAsFactors = FALSE
)

method_output <- data.frame(
  site_id = site_id,
  flux = flux_var,
  method = as.character(method_summary$method),
  short_label = as.character(method_summary$short_label),
  valid_values = method_summary$valid_values,
  baseline_years = method_summary$baseline_years,
  slope = method_summary$slope,
  trend_magnitude = method_summary$trend_magnitude,
  baseline_noise = method_summary$baseline_noise,
  official_toe = method_summary$official_toe,
  reproduced_toe = method_summary$reproduced_toe,
  difference = method_summary$toe_difference,
  stringsAsFactors = FALSE
)

series_output_file <- file.path(
  results_dir,
  "27_DK_Sor_RECO_series_used.csv"
)

method_output_file <- file.path(
  results_dir,
  "27_DK_Sor_RECO_method_summary.csv"
)

validation_output_file <- file.path(
  results_dir,
  "27_DK_Sor_RECO_validation.csv"
)

write.csv(
  series_output,
  series_output_file,
  row.names = FALSE
)

write.csv(
  method_output,
  method_output_file,
  row.names = FALSE
)

write.csv(
  validation_table,
  validation_output_file,
  row.names = FALSE
)


# 11. PREPARE FIGURE DATA

series_long <- rbind(
  data.frame(
    year = series_data$year,
    value = series_data$raw,
    series = "Raw annual",
    stringsAsFactors = FALSE
  ),
  data.frame(
    year = series_data$year,
    value = series_data$adjusted,
    series = "Adjusted annual",
    stringsAsFactors = FALSE
  ),
  data.frame(
    year = series_data$year,
    value = series_data$adjusted_ma5,
    series = "Adjusted MA-5",
    stringsAsFactors = FALSE
  ),
  data.frame(
    year = series_data$year,
    value = series_data$adjusted_ma8,
    series = "Adjusted MA-8",
    stringsAsFactors = FALSE
  )
)

series_long$series <- factor(
  series_long$series,
  levels = c(
    "Raw annual",
    "Adjusted annual",
    "Adjusted MA-5",
    "Adjusted MA-8"
  )
)

plot_summary <- method_output

plot_summary$short_label <- factor(
  plot_summary$short_label,
  levels = c(
    "Raw",
    "Adjusted",
    "MA-5",
    "MA-8"
  )
)


# 12. FIGURE STYLE

method_colors <- c(
  "Raw annual" = "#6E6E6E",
  "Adjusted annual" = "#0072B2",
  "Adjusted MA-5" = "#E69F00",
  "Adjusted MA-8" = "#009E73"
)

method_linetypes <- c(
  "Raw annual" = "solid",
  "Adjusted annual" = "solid",
  "Adjusted MA-5" = "longdash",
  "Adjusted MA-8" = "dotdash"
)

summary_colors <- c(
  "Raw" = "#595959",
  "Adjusted" = "#0072B2",
  "MA-5" = "#E69F00",
  "MA-8" = "#009E73"
)

base_theme <- theme_classic(
  base_size = 11
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 11,
      margin = margin(b = 6)
    ),
    axis.title = element_text(
      size = 10
    ),
    axis.text = element_text(
      size = 9
    ),
    legend.title = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(
      size = 9
    ),
    plot.margin = margin(
      7,
      10,
      7,
      10
    )
  )


# 13. PANEL A — ANNUAL AND SMOOTHED SERIES
# Real observation years are used on the x-axis.
# MA values remain those calculated across consecutive valid observations.

panel_a <- ggplot() +

  geom_line(
    data = subset(
      series_long,
      series == "Raw annual"
    ),
    aes(
      x = year,
      y = value,
      color = series,
      linetype = series
    ),
    linewidth = 0.55,
    alpha = 0.68,
    na.rm = TRUE
  ) +

  geom_point(
    data = subset(
      series_long,
      series == "Raw annual"
    ),
    aes(
      x = year,
      y = value,
      color = series
    ),
    size = 1.20,
    alpha = 0.68,
    na.rm = TRUE
  ) +

  geom_line(
    data = subset(
      series_long,
      series == "Adjusted annual"
    ),
    aes(
      x = year,
      y = value,
      color = series,
      linetype = series
    ),
    linewidth = 0.78,
    alpha = 0.90,
    na.rm = TRUE
  ) +

  geom_point(
    data = subset(
      series_long,
      series == "Adjusted annual"
    ),
    aes(
      x = year,
      y = value,
      color = series
    ),
    size = 1.38,
    alpha = 0.90,
    na.rm = TRUE
  ) +

  geom_line(
    data = subset(
      series_long,
      series == "Adjusted MA-5"
    ),
    aes(
      x = year,
      y = value,
      color = series,
      linetype = series
    ),
    linewidth = 1.15,
    na.rm = TRUE
  ) +

  geom_line(
    data = subset(
      series_long,
      series == "Adjusted MA-8"
    ),
    aes(
      x = year,
      y = value,
      color = series,
      linetype = series
    ),
    linewidth = 1.25,
    na.rm = TRUE
  ) +

  scale_color_manual(
    values = method_colors,
    breaks = names(method_colors),
    drop = FALSE
  ) +

  scale_linetype_manual(
    values = method_linetypes,
    breaks = names(method_linetypes),
    drop = FALSE
  ) +

  scale_x_continuous(
    breaks = scales::pretty_breaks(n = 7),
    limits = range(series_data$year)
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(0.06, 0.08)
    )
  ) +

  labs(
    title = "A  Annual time series",
    x = NULL,
    y = expression(
      RECO~(g~C~m^{-2}~yr^{-1})
    ),
    color = NULL,
    linetype = NULL
  ) +

  guides(
    color = guide_legend(
      nrow = 1,
      byrow = TRUE,
      override.aes = list(
        linewidth = c(
          0.7,
          0.9,
          1.2,
          1.3
        ),
        linetype = c(
          "solid",
          "solid",
          "longdash",
          "dotdash"
        ),
        shape = c(
          16,
          16,
          NA,
          NA
        ),
        size = c(
          2,
          2,
          NA,
          NA
        ),
        alpha = 1
      )
    ),
    linetype = "none"
  ) +

  base_theme


# 14. PANEL B — TREND MAGNITUDE

panel_b <- ggplot(
  plot_summary,
  aes(
    x = short_label,
    y = trend_magnitude,
    fill = short_label
  )
) +

  geom_col(
    width = 0.67
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.2f",
        trend_magnitude
      )
    ),
    vjust = -0.55,
    size = 3.15
  ) +

  scale_fill_manual(
    values = summary_colors,
    drop = FALSE
  ) +

  scale_y_continuous(
    limits = c(
      0,
      max(plot_summary$trend_magnitude) * 1.20
    ),
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    title = "B  Trend magnitude",
    x = NULL,
    y = expression(
      "|"*S*"|"~
        (g~C~m^{-2}~yr^{-2})
    )
  ) +

  base_theme +

  theme(
    legend.position = "none"
  )


# 15. PANEL C — BASELINE VARIABILITY

panel_c <- ggplot(
  plot_summary,
  aes(
    x = short_label,
    y = baseline_noise,
    fill = short_label
  )
) +

  geom_col(
    width = 0.67
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.1f",
        baseline_noise
      )
    ),
    vjust = -0.55,
    size = 3.15
  ) +

  scale_fill_manual(
    values = summary_colors,
    drop = FALSE
  ) +

  scale_y_continuous(
    limits = c(
      0,
      max(plot_summary$baseline_noise) * 1.18
    ),
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    title = "C  Baseline variability",
    x = NULL,
    y = expression(
      N~(g~C~m^{-2}~yr^{-1})
    )
  ) +

  base_theme +

  theme(
    legend.position = "none"
  )


# 16. PANEL D — OFFICIAL TIME OF EMERGENCE

panel_d <- ggplot(
  plot_summary,
  aes(
    x = short_label,
    y = official_toe,
    group = 1
  )
) +

  geom_line(
    linewidth = 0.7,
    color = "grey45"
  ) +

  geom_point(
    aes(
      fill = short_label
    ),
    shape = 21,
    size = 4.2,
    stroke = 0.55,
    color = "black"
  ) +

  geom_text(
    aes(
      label = sprintf(
        "%.1f yr",
        official_toe
      )
    ),
    vjust = -0.9,
    size = 3.15
  ) +

  scale_fill_manual(
    values = summary_colors,
    drop = FALSE
  ) +

  scale_y_continuous(
    limits = c(
      0,
      max(plot_summary$official_toe) * 1.18
    ),
    expand = expansion(mult = c(0, 0))
  ) +

  labs(
    title = "D  Time of emergence",
    x = NULL,
    y = "ToE (years)"
  ) +

  base_theme +

  theme(
    legend.position = "none"
  )


# 17. COMBINE FIGURE

subtitle_text <- paste0(
  n_adjusted,
  " valid annual observations spanning ",
  min(series_data$year),
  "-",
  max(series_data$year)
)

caption_text <- paste0(

)

figure_2 <- (
  panel_a /
    (
      panel_b |
        panel_c |
        panel_d
    )
) +

  plot_layout(
    heights = c(
      1.45,
      1
    )
  ) +

  plot_annotation(
    title = paste0(
      "Representative case study: ",
      site_id,
      " ",
      flux_var
    ),
    subtitle = subtitle_text,
    caption = caption_text,
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 14,
        hjust = 0.5,
        margin = margin(b = 3)
      ),
      plot.subtitle = element_text(
        size = 10.5,
        hjust = 0.5,
        margin = margin(b = 8)
      ),
      plot.caption = element_text(
        size = 8.5,
        hjust = 0,
        lineheight = 1.05,
        margin = margin(t = 8)
      ),
      plot.margin = margin(
        8,
        8,
        8,
        8
      )
    )
  ) &

  theme(
    text = element_text(
      family = "sans"
    )
  )

print(figure_2)


# 18. SAVE FIGURE

png_file <- file.path(
  figure_dir,
  "Figure_2_representative_case_DK_Sor_RECO.png"
)

pdf_file <- file.path(
  figure_dir,
  "Figure_2_representative_case_DK_Sor_RECO.pdf"
)

ggsave(
  filename = png_file,
  plot = figure_2,
  width = 11.5,
  height = 8.4,
  units = "in",
  dpi = 600,
  bg = "white"
)

pdf_device <- if (
  capabilities("cairo")
) {
  cairo_pdf
} else {
  "pdf"
}

ggsave(
  filename = pdf_file,
  plot = figure_2,
  width = 11.5,
  height = 8.4,
  units = "in",
  device = pdf_device,
  bg = "white"
)


# 19. SAVE SESSION INFORMATION

session_info_file <- file.path(
  results_dir,
  "27_DK_Sor_RECO_sessionInfo.txt"
)

capture.output(
  sessionInfo(),
  file = session_info_file
)


# 20. FINAL REPORT

cat("\n")
cat("============================================================\n")
cat("SCRIPT COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")

cat("\nFigure outputs\n")
cat("--------------\n")
cat(png_file, "\n")
cat(pdf_file, "\n")

cat("\nNumerical outputs\n")
cat("-----------------\n")
cat(series_output_file, "\n")
cat(method_output_file, "\n")
cat(validation_output_file, "\n")
cat(session_info_file, "\n")

cat("\nOfficial ToE values\n")
cat("-------------------\n")
cat(
  "Raw:      ",
  sprintf("%.2f", official_toe["Raw"]),
  " years\n"
)
cat(
  "Adjusted: ",
  sprintf("%.2f", official_toe["Adjusted"]),
  " years\n"
)
cat(
  "MA-5:     ",
  sprintf("%.2f", official_toe["MA-5"]),
  " years\n"
)
cat(
  "MA-8:     ",
  sprintf("%.2f", official_toe["MA-8"]),
  " years\n"
)

cat("\nDone.\n")
