# Plot ToE and matched-span noise and trend ratios.

rm(list = ls())


# 2. REQUIRED PACKAGES

required_packages <- c(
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

library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)


# 3. FILE PATHS

root <- getwd()

toe_file <- file.path(
  root,
  "DATA_OUTPUT",
  "04_toe_results_filtered.csv"
)

diagnostic_file <- file.path(
  root,
  "DATA_OUTPUT",
  "27_MA_signal_noise_site_level.csv"
)

fig_dir <- file.path(
  root,
  "FIGURES",
  "main"
)

output_dir <- file.path(
  root,
  "DATA_OUTPUT"
)

dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# 4. CHECK REQUIRED INPUTS

required_files <- c(
  toe_file,
  diagnostic_file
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


# 5. READ INPUT DATA

toe <- read.csv(
  toe_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

diagnostics <- read.csv(
  diagnostic_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)


# 6. ANALYSIS AND FIGURE SETTINGS

flux_levels <- c(
  "NEE",
  "GPP",
  "RECO"
)

method_levels <- c(
  "Raw",
  "Adjusted",
  "MA-5",
  "MA-8"
)

window_levels <- c(
  "MA-5",
  "MA-8"
)

component_levels <- c(
  "Trend magnitude, |S|",
  "Baseline variability, N"
)

flux_colors <- c(
  "NEE"  = "#8da0cb",
  "GPP"  = "#a6dba0",
  "RECO" = "#fb8072"
)

window_colors <- c(
  "MA-5" = "#4D4D4D",
  "MA-8" = "#2166AC"
)

window_shapes <- c(
  "MA-5" = 16,
  "MA-8" = 17
)

toe_limit <- 150

set.seed(42)


# 7. HELPER FUNCTIONS

is_primary_group <- function(x) {

  x %in% c(
    "A",
    "B",
    "C",
    "A (>=25 yr)",
    "B (20-24 yr)",
    "C (15-19 yr)",
    "A (≥25 yr)",
    "B (20–24 yr)",
    "C (15–19 yr)"
  )
}


is_valid_toe <- function(x) {

  !is.na(x) &
    is.finite(x) &
    x <= toe_limit
}


bootstrap_median_log_ci <- function(
    ratio,
    n_boot = 5000,
    confidence = 0.95
) {

  ratio <- ratio[
    !is.na(ratio) &
      is.finite(ratio) &
      ratio > 0
  ]

  n_values <- length(ratio)

  if (n_values == 0) {

    return(
      data.frame(
        n = 0,
        median = NA_real_,
        lower = NA_real_,
        upper = NA_real_
      )
    )
  }

  log_ratio <- log(ratio)

  observed_median <- exp(
    median(
      log_ratio,
      na.rm = TRUE
    )
  )

  if (n_values == 1) {

    return(
      data.frame(
        n = 1,
        median = observed_median,
        lower = observed_median,
        upper = observed_median
      )
    )
  }

  bootstrap_medians <- replicate(
    n_boot,
    median(
      sample(
        log_ratio,
        size = n_values,
        replace = TRUE
      ),
      na.rm = TRUE
    )
  )

  alpha <- (
    1 - confidence
  ) / 2

  confidence_interval <- quantile(
    bootstrap_medians,
    probs = c(
      alpha,
      1 - alpha
    ),
    na.rm = TRUE,
    names = FALSE
  )

  data.frame(
    n = n_values,
    median = observed_median,
    lower = exp(confidence_interval[1]),
    upper = exp(confidence_interval[2])
  )
}


# 8. CHECK PANEL A COLUMNS

required_toe_columns <- "site_id"

for (flux_name in flux_levels) {

  required_toe_columns <- c(
    required_toe_columns,
    paste0("group_", flux_name),
    paste0("status_", flux_name),
    paste0(flux_name, "_raw_toe"),
    paste0(flux_name, "_adj_toe"),
    paste0(flux_name, "_ma5_toe"),
    paste0(flux_name, "_ma8_toe")
  )
}

missing_toe_columns <- setdiff(
  required_toe_columns,
  names(toe)
)

if (length(missing_toe_columns) > 0) {
  stop(
    "Missing columns in 04_toe_results_filtered.csv:\n",
    paste(missing_toe_columns, collapse = ", ")
  )
}


# 9. CREATE PANEL A LONG DATA

make_panel_a_data <- function(
    df,
    flux_name
) {

  group_column <- paste0(
    "group_",
    flux_name
  )

  status_column <- paste0(
    "status_",
    flux_name
  )

  raw_column <- paste0(
    flux_name,
    "_raw_toe"
  )

  adjusted_column <- paste0(
    flux_name,
    "_adj_toe"
  )

  ma5_column <- paste0(
    flux_name,
    "_ma5_toe"
  )

  ma8_column <- paste0(
    flux_name,
    "_ma8_toe"
  )

  selected_data <- df[
    is_primary_group(df[[group_column]]) &
      df[[status_column]] %in% c(
        "adjusted",
        "no_circulation_signal"
      ),
    ,
    drop = FALSE
  ]

  wide_data <- data.frame(
    site_id = as.character(selected_data$site_id),
    flux = flux_name,
    Raw = selected_data[[raw_column]],
    Adjusted = selected_data[[adjusted_column]],
    `MA-5` = selected_data[[ma5_column]],
    `MA-8` = selected_data[[ma8_column]],
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  wide_data %>%
    pivot_longer(
      cols = all_of(method_levels),
      names_to = "method",
      values_to = "toe"
    ) %>%
    filter(
      is_valid_toe(toe)
    )
}


panel_a_data <- bind_rows(
  lapply(
    flux_levels,
    function(flux_name) {
      make_panel_a_data(
        df = toe,
        flux_name = flux_name
      )
    }
  )
) %>%
  mutate(
    flux = factor(
      flux,
      levels = flux_levels
    ),
    method = factor(
      method,
      levels = method_levels
    )
  )


# 10. PANEL A SAMPLE SIZES

panel_a_sample_sizes <- panel_a_data %>%
  group_by(
    flux,
    method
  ) %>%
  summarise(
    n = n_distinct(site_id),
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0(
      "n = ",
      n
    )
  )


# 11. CREATE MA-SPECIFIC VALID SITE POOLS FOR PANEL B
# Panel B must use the same site population as the corresponding Panel A
# Adjusted–MA comparison.
#
# For each flux:
#   MA-5 pool:
#     valid adjusted ToE AND valid MA-5 ToE
#
#   MA-8 pool:
#     valid adjusted ToE AND valid MA-8 ToE

make_valid_site_pool <- function(
    df,
    flux_name,
    window
) {

  group_column <- paste0(
    "group_",
    flux_name
  )

  status_column <- paste0(
    "status_",
    flux_name
  )

  adjusted_column <- paste0(
    flux_name,
    "_adj_toe"
  )

  ma_column <- paste0(
    flux_name,
    "_ma",
    window,
    "_toe"
  )

  selected_data <- df[
    is_primary_group(df[[group_column]]) &
      df[[status_column]] %in% c(
        "adjusted",
        "no_circulation_signal"
      ) &
      is_valid_toe(df[[adjusted_column]]) &
      is_valid_toe(df[[ma_column]]),
    ,
    drop = FALSE
  ]

  data.frame(
    site_id = as.character(selected_data$site_id),
    flux = flux_name,
    window_label = paste0(
      "MA-",
      window
    ),
    stringsAsFactors = FALSE
  ) %>%
    distinct(
      site_id,
      flux,
      window_label
    )
}


panel_b_valid_sites <- bind_rows(

  make_valid_site_pool(
    df = toe,
    flux_name = "NEE",
    window = 5
  ),

  make_valid_site_pool(
    df = toe,
    flux_name = "NEE",
    window = 8
  ),

  make_valid_site_pool(
    df = toe,
    flux_name = "GPP",
    window = 5
  ),

  make_valid_site_pool(
    df = toe,
    flux_name = "GPP",
    window = 8
  ),

  make_valid_site_pool(
    df = toe,
    flux_name = "RECO",
    window = 5
  ),

  make_valid_site_pool(
    df = toe,
    flux_name = "RECO",
    window = 8
  )
) %>%
  mutate(
    flux = factor(
      flux,
      levels = flux_levels
    ),
    window_label = factor(
      window_label,
      levels = window_levels
    )
  )


# 12. CHECK PANEL B DIAGNOSTIC COLUMNS

required_diagnostic_columns <- c(
  "site_id",
  "flux",
  "group",
  "window",
  "noise_adj_matched",
  "noise_ma",
  "slope_adj_matched",
  "slope_ma"
)

missing_diagnostic_columns <- setdiff(
  required_diagnostic_columns,
  names(diagnostics)
)

if (length(missing_diagnostic_columns) > 0) {
  stop(
    "Missing columns in 27_MA_signal_noise_site_level.csv:\n",
    paste(missing_diagnostic_columns, collapse = ", ")
  )
}


# 13. PREPARE SITE-LEVEL PANEL B DATA

diagnostics_clean <- diagnostics %>%
  mutate(
    site_id = as.character(site_id),
    flux = as.character(flux),
    group = as.character(group),
    window = as.numeric(window),
    window_label = paste0(
      "MA-",
      window
    )
  ) %>%
  filter(
    flux %in% flux_levels,
    window %in% c(
      5,
      8
    ),
    is_primary_group(group)
  )


panel_b_site_data <- diagnostics_clean %>%

  inner_join(
    panel_b_valid_sites %>%
      mutate(
        flux = as.character(flux),
        window_label = as.character(window_label)
      ),
    by = c(
      "site_id",
      "flux",
      "window_label"
    )
  ) %>%

  mutate(

    noise_ratio = ifelse(
      !is.na(noise_adj_matched) &
        is.finite(noise_adj_matched) &
        noise_adj_matched > 0 &
        !is.na(noise_ma) &
        is.finite(noise_ma) &
        noise_ma > 0,
      noise_ma / noise_adj_matched,
      NA_real_
    ),

    trend_ratio = ifelse(
      !is.na(slope_adj_matched) &
        is.finite(slope_adj_matched) &
        slope_adj_matched > 0 &
        !is.na(slope_ma) &
        is.finite(slope_ma) &
        slope_ma > 0,
      slope_ma / slope_adj_matched,
      NA_real_
    )
  ) %>%

  select(
    site_id,
    flux,
    group,
    window,
    window_label,
    noise_ratio,
    trend_ratio
  ) %>%

  pivot_longer(
    cols = c(
      noise_ratio,
      trend_ratio
    ),
    names_to = "component",
    values_to = "ratio"
  ) %>%

  mutate(

    component = recode(
      component,
      noise_ratio = "Baseline variability, N",
      trend_ratio = "Trend magnitude, |S|"
    ),

    flux = factor(
      flux,
      levels = flux_levels
    ),

    window_label = factor(
      window_label,
      levels = window_levels
    ),

    component = factor(
      component,
      levels = component_levels
    )
  ) %>%

  filter(
    !is.na(ratio),
    is.finite(ratio),
    ratio > 0
  )


# 14. CHECK MATCHED SITE COUNTS

valid_pool_counts <- panel_b_valid_sites %>%
  group_by(
    flux,
    window_label
  ) %>%
  summarise(
    n_valid_toe_pairs = n_distinct(site_id),
    .groups = "drop"
  )


component_counts <- panel_b_site_data %>%
  group_by(
    flux,
    window_label,
    component
  ) %>%
  summarise(
    n_component_ratios = n_distinct(site_id),
    .groups = "drop"
  )


count_check <- component_counts %>%
  left_join(
    valid_pool_counts,
    by = c(
      "flux",
      "window_label"
    )
  )


if (
  any(
    count_check$n_component_ratios !=
    count_check$n_valid_toe_pairs
  )
) {

  warning(
    paste0(
      "Some valid ToE pairs do not have finite component ratios. ",
      "See count_check in the R environment and the saved summary files."
    )
  )
}


# 15. BOOTSTRAP PANEL B MEDIANS AND 95% CONFIDENCE INTERVALS

panel_b_summary_list <- list()

summary_counter <- 0

for (flux_name in flux_levels) {

  for (window_name in window_levels) {

    for (component_name in component_levels) {

      ratio_values <- panel_b_site_data %>%
        filter(
          flux == flux_name,
          window_label == window_name,
          component == component_name
        ) %>%
        pull(ratio)

      bootstrap_result <- bootstrap_median_log_ci(
        ratio = ratio_values,
        n_boot = 5000,
        confidence = 0.95
      )

      summary_counter <- summary_counter + 1

      panel_b_summary_list[[summary_counter]] <- data.frame(
        flux = flux_name,
        window_label = window_name,
        component = component_name,
        n = bootstrap_result$n,
        median = bootstrap_result$median,
        lower = bootstrap_result$lower,
        upper = bootstrap_result$upper,
        stringsAsFactors = FALSE
      )
    }
  }
}


panel_b_summary <- bind_rows(
  panel_b_summary_list
) %>%
  mutate(

    flux = factor(
      flux,
      levels = flux_levels
    ),

    window_label = factor(
      window_label,
      levels = window_levels
    ),

    component = factor(
      component,
      levels = component_levels
    ),

    n_label = paste0(
      "n = ",
      n
    )
  )


# 16. PANEL A PLOT

panel_a <- ggplot(
  panel_a_data,
  aes(
    x = method,
    y = toe,
    fill = flux
  )
) +

  geom_violin(
    width = 0.82,
    trim = FALSE,
    alpha = 0.68,
    color = NA,
    na.rm = TRUE
  ) +

  geom_boxplot(
    width = 0.17,
    outlier.shape = NA,
    fill = "white",
    color = "gray25",
    linewidth = 0.45,
    na.rm = TRUE
  ) +

  geom_jitter(
    width = 0.075,
    height = 0,
    size = 1.0,
    alpha = 0.32,
    color = "gray25",
    na.rm = TRUE
  ) +

  geom_text(
    data = panel_a_sample_sizes,
    aes(
      x = method,
      y = Inf,
      label = label
    ),
    inherit.aes = FALSE,
    vjust = 1.35,
    size = 3.0,
    color = "gray25"
  ) +

  facet_wrap(
    ~flux,
    nrow = 1
  ) +

  scale_fill_manual(
    values = flux_colors,
    drop = FALSE
  ) +

  scale_y_continuous(
    limits = c(
      0,
      150
    ),
    breaks = seq(
      0,
      150,
      by = 25
    ),
    expand = expansion(
      mult = c(
        0.01,
        0.08
      )
    )
  ) +

  labs(
    x = NULL,
    y = "Time of Emergence (years)"
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    legend.position = "none",

    strip.background = element_blank(),

    strip.text = element_text(
      size = 12,
      face = "bold"
    ),

    axis.text.x = element_text(
      size = 10.5,
      face = "bold"
    ),

    axis.text.y = element_text(
      size = 10
    ),

    axis.title.y = element_text(
      size = 11.5
    ),

    plot.margin = margin(
      7,
      12,
      5,
      7
    )
  )


# 17. DETERMINE PANEL B AXIS LIMITS

valid_lower_limits <- panel_b_summary$lower[
  !is.na(panel_b_summary$lower) &
    is.finite(panel_b_summary$lower) &
    panel_b_summary$lower > 0
]

valid_upper_limits <- panel_b_summary$upper[
  !is.na(panel_b_summary$upper) &
    is.finite(panel_b_summary$upper) &
    panel_b_summary$upper > 0
]

if (
  length(valid_lower_limits) == 0 ||
  length(valid_upper_limits) == 0
) {
  stop(
    "No valid Panel B confidence intervals were produced."
  )
}

panel_b_x_min <- min(
  c(
    valid_lower_limits,
    1
  )
) / 1.35

panel_b_x_max <- max(
  c(
    valid_upper_limits,
    1
  )
) * 1.55


# 18. PANEL B PLOT

dodge_position <- position_dodge(
  width = 0.42
)

panel_b <- ggplot(
  panel_b_summary,
  aes(
    x = median,
    y = component,
    color = window_label,
    shape = window_label,
    group = window_label
  )
) +

  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.6,
    color = "black"
  ) +

  geom_errorbarh(
    aes(
      xmin = lower,
      xmax = upper
    ),
    height = 0,
    linewidth = 0.75,
    position = dodge_position
  ) +

  geom_point(
    size = 3.1,
    position = dodge_position
  ) +

  geom_text(
    aes(
      x = upper,
      label = n_label
    ),
    hjust = -0.18,
    size = 2.8,
    show.legend = FALSE,
    position = dodge_position
  ) +

  facet_wrap(
    ~flux,
    nrow = 1
  ) +

  scale_color_manual(
    values = window_colors,
    breaks = window_levels,
    name = NULL,
    drop = FALSE
  ) +

  scale_shape_manual(
    values = window_shapes,
    breaks = window_levels,
    name = NULL,
    drop = FALSE
  ) +

  scale_x_log10(
    limits = c(
      panel_b_x_min,
      panel_b_x_max
    ),
    breaks = c(
      0.25,
      0.50,
      1.00,
      2.00
    ),
    labels = c(
      "0.25",
      "0.50",
      "1",
      "2"
    )
  ) +

  labs(
    x = "Ratio relative to adjusted annual series over matched years",
    y = NULL
  ) +

  guides(
    color = guide_legend(
      order = 1,
      override.aes = list(
        linewidth = 0.8
      )
    ),
    shape = guide_legend(
      order = 1
    )
  ) +

  theme_classic(
    base_size = 12
  ) +

  theme(
    legend.position = "bottom",

    legend.direction = "horizontal",

    legend.text = element_text(
      size = 10.5
    ),

    strip.background = element_blank(),

    strip.text = element_text(
      size = 12,
      face = "bold"
    ),

    axis.text.x = element_text(
      size = 10
    ),

    axis.text.y = element_text(
      size = 10.5
    ),

    axis.title.x = element_text(
      size = 11.5,
      margin = margin(
        t = 7
      )
    ),

    panel.grid.major.x = element_line(
      color = "gray90",
      linewidth = 0.35
    ),

    panel.grid.minor.x = element_blank(),

    plot.margin = margin(
      5,
      12,
      8,
      7
    )
  )


# 19. COMBINE PANELS
# Panel A has no legend.
# Panel B retains the MA-5 / MA-8 legend.

final_plot <- (
  panel_a /
    panel_b
) +

  plot_layout(
    heights = c(
      1.15,
      0.85
    )
  ) +

  plot_annotation(
    tag_levels = "A"
  ) &

  theme(
    plot.tag = element_text(
      face = "bold",
      size = 14
    )
  )


# 20. SAVE FIGURE

png_file <- file.path(
  fig_dir,
  "Figure5_moving_average_effects.png"
)

pdf_file <- file.path(
  fig_dir,
  "Figure5_moving_average_effects.pdf"
)

ggsave(
  filename = png_file,
  plot = final_plot,
  width = 12,
  height = 9.2,
  units = "in",
  dpi = 500,
  bg = "white"
)

ggsave(
  filename = pdf_file,
  plot = final_plot,
  width = 12,
  height = 9.2,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)


# 21. SAVE FIGURE-SPECIFIC NUMERICAL OUTPUTS

panel_a_summary_file <- file.path(
  output_dir,
  "29_Figure5_panelA_sample_sizes.csv"
)

panel_b_summary_file <- file.path(
  output_dir,
  "29_Figure5_panelB_component_ratios.csv"
)

panel_b_valid_sites_file <- file.path(
  output_dir,
  "29_Figure5_panelB_valid_site_pool.csv"
)

panel_b_count_check_file <- file.path(
  output_dir,
  "29_Figure5_panelB_count_check.csv"
)

write.csv(
  panel_a_sample_sizes,
  panel_a_summary_file,
  row.names = FALSE
)

write.csv(
  panel_b_summary,
  panel_b_summary_file,
  row.names = FALSE
)

write.csv(
  panel_b_valid_sites,
  panel_b_valid_sites_file,
  row.names = FALSE
)

write.csv(
  count_check,
  panel_b_count_check_file,
  row.names = FALSE
)


# 22. PRINT CHECKS AND FINAL REPORT

cat("\n")
cat("============================================================\n")
cat("FIGURE 5 — PANEL A SAMPLE SIZES\n")
cat("============================================================\n")

print(
  as.data.frame(
    panel_a_sample_sizes
  )
)

cat("\n")
cat("============================================================\n")
cat("FIGURE 5 — PANEL B VALID ToE SITE POOLS\n")
cat("============================================================\n")

print(
  as.data.frame(
    valid_pool_counts
  )
)

cat("\n")
cat("============================================================\n")
cat("FIGURE 5 — PANEL B COMPONENT COUNTS\n")
cat("============================================================\n")

print(
  as.data.frame(
    component_counts
  )
)

cat("\n")
cat("============================================================\n")
cat("FIGURE 5 — PANEL B COMPONENT RATIOS\n")
cat("============================================================\n")

print(
  as.data.frame(
    panel_b_summary
  )
)

cat("\n")
cat("============================================================\n")
cat("FIGURE 5 SAVED\n")
cat("============================================================\n")

cat(
  png_file,
  "\n"
)

cat(
  pdf_file,
  "\n"
)

cat("\nFigure-specific numerical outputs:\n")

cat(
  panel_a_summary_file,
  "\n"
)

cat(
  panel_b_summary_file,
  "\n"
)

cat(
  panel_b_valid_sites_file,
  "\n"
)

cat(
  panel_b_count_check_file,
  "\n"
)

cat("\nDone.\n")
