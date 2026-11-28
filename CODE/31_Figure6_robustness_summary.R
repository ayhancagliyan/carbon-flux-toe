# Plot the LOYO, Monte Carlo and regression results.

rm(list = ls())
graphics.off()

options(
  stringsAsFactors = FALSE,
  scipen = 999
)


# 1. Packages

required_packages <- c(
  "ggplot2",
  "dplyr",
  "readr",
  "patchwork"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  stop("Missing packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(patchwork)
})


# 2. Project paths

root <- getwd()

data_output_dir <- file.path(
  root,
  "DATA_OUTPUT"
)

main_figure_dir <- file.path(
  root,
  "FIGURES",
  "main"
)

dir.create(
  data_output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  main_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


loyo_file <- file.path(
  data_output_dir,
  "12_LOYO_results_ABCD.csv"
)

mc_file <- file.path(
  data_output_dir,
  "13_MC_uncertainty_results.csv"
)

regression_file <- file.path(
  data_output_dir,
  "30_LOYO_primary_regression_table.csv"
)


required_input_files <- c(
  loyo_file,
  mc_file,
  regression_file
)

missing_input_files <- required_input_files[
  !file.exists(required_input_files)
]

if (length(missing_input_files) > 0) {

  stop(
    paste0(
      "\nRequired input files were not found:\n\n",
      paste(
        missing_input_files,
        collapse = "\n"
      ),
      "\n\nRun the corresponding analysis scripts first."
    )
  )
}


# 3. Shared settings

flux_levels <- c(
  "NEE",
  "GPP",
  "RECO"
)

flux_colors <- c(
  "NEE" = "#4C566A",
  "GPP" = "#1A9850",
  "RECO" = "#D73027"
)

group_colors <- c(
  "A" = "#D95F59",
  "B" = "#E99A48",
  "C" = "#4EAD73",
  "D" = "#9460A8"
)

group_shapes <- c(
  "A" = 16,
  "B" = 17,
  "C" = 15
)


base_theme <- theme_classic(
  base_size = 11
) +
  theme(
    axis.line = element_line(
      linewidth = 0.45,
      colour = "black"
    ),

    axis.ticks = element_line(
      linewidth = 0.40,
      colour = "black"
    ),

    axis.text = element_text(
      colour = "black",
      size = 9.5
    ),

    axis.title = element_text(
      colour = "black",
      size = 11
    ),

    strip.background = element_blank(),

    strip.text = element_text(
      colour = "black",
      size = 11,
      face = "bold"
    ),

    legend.title = element_text(
      size = 9.5,
      face = "bold"
    ),

    legend.text = element_text(
      size = 9
    )
  )


# PANEL A
# LOYO instability by record-length group


# 4. Read and prepare LOYO data

loyo_raw <- read_csv(
  loyo_file,
  show_col_types = FALSE
)


required_loyo_columns <- c(
  "site_id",
  "variable",
  "group",
  "n_valid",
  "loyo_cv_percent"
)

missing_loyo_columns <- setdiff(
  required_loyo_columns,
  names(loyo_raw)
)

if (length(missing_loyo_columns) > 0) {

  stop(
    paste0(
      "Missing LOYO columns: ",
      paste(
        missing_loyo_columns,
        collapse = ", "
      )
    )
  )
}


loyo_plot_df <- loyo_raw %>%
  filter(
    variable %in% flux_levels,
    group %in% c("A", "B", "C", "D"),
    !is.na(loyo_cv_percent),
    loyo_cv_percent >= 0
  ) %>%
  mutate(
    variable = factor(
      variable,
      levels = flux_levels
    ),

    group = factor(
      group,
      levels = c(
        "A",
        "B",
        "C",
        "D"
      )
    )
  )


# 5. LOYO summary table

loyo_summary <- loyo_plot_df %>%
  group_by(
    variable,
    group
  ) %>%
  summarise(
    n = n(),

    median_cv = median(
      loyo_cv_percent,
      na.rm = TRUE
    ),

    mean_cv = mean(
      loyo_cv_percent,
      na.rm = TRUE
    ),

    sd_cv = sd(
      loyo_cv_percent,
      na.rm = TRUE
    ),

    q25_cv = quantile(
      loyo_cv_percent,
      0.25,
      na.rm = TRUE
    ),

    q75_cv = quantile(
      loyo_cv_percent,
      0.75,
      na.rm = TRUE
    ),

    .groups = "drop"
  )


write_csv(
  loyo_summary,
  file.path(
    data_output_dir,
    "31_Figure6_LOYO_summary_REVISED.csv"
  )
)


# 6. Panel A
#
# Boxplot + jitter is preferred over violin plots because some record-length
# groups contain relatively small samples. The individual observations,
# median, and interquartile range remain directly visible.

panel_a <- ggplot(
  loyo_plot_df,
  aes(
    x = group,
    y = loyo_cv_percent,
    fill = group
  )
) +
  geom_boxplot(
    width = 0.58,
    outlier.shape = NA,
    colour = "gray20",
    linewidth = 0.48,
    alpha = 0.88
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    size = 1.20,
    alpha = 0.52,
    colour = "gray25"
  ) +
  facet_wrap(
    ~ variable,
    nrow = 1,
    scales = "free_y"
  ) +
  scale_fill_manual(
    values = group_colors,
    guide = "none"
  ) +
  scale_x_discrete(
    labels = c(
      "A" = "A",
      "B" = "B",
      "C" = "C",
      "D" = "D"
    )
  ) +
  labs(
    x = "Record-length group",
    y = "LOYO coefficient of variation (%)"
  ) +
  base_theme +
  theme(
    axis.text.x = element_text(
      size = 9.5,
      angle = 0,
      hjust = 0.5
    ),

    plot.margin = margin(
      t = 7,
      r = 24,
      b = 7,
      l = 7
    )
  )


# PANEL B
# Monte Carlo uncertainty versus absolute trend magnitude


# 7. Read and prepare Monte Carlo data

mc_raw <- read_csv(
  mc_file,
  show_col_types = FALSE
)


required_mc_columns <- c(
  "site_id",
  "variable",
  "group",
  "original_slope",
  "rel_width",
  "pct_above_150"
)

missing_mc_columns <- setdiff(
  required_mc_columns,
  names(mc_raw)
)

if (length(missing_mc_columns) > 0) {

  stop(
    paste0(
      "Missing Monte Carlo columns: ",
      paste(
        missing_mc_columns,
        collapse = ", "
      )
    )
  )
}


mc_plot_df <- mc_raw %>%
  mutate(
    abs_slope = abs(
      original_slope
    ),

    variable = factor(
      variable,
      levels = flux_levels
    ),

    group = factor(
      group,
      levels = c(
        "A",
        "B",
        "C"
      )
    )
  ) %>%
  filter(
    variable %in% flux_levels,
    group %in% c(
      "A",
      "B",
      "C"
    ),
    !is.na(abs_slope),
    !is.na(rel_width),
    abs_slope > 0,
    rel_width >= 0
  )


# 8. Monte Carlo summary

mc_summary <- mc_plot_df %>%
  group_by(
    variable,
    group
  ) %>%
  summarise(
    n = n(),

    median_relative_width = median(
      rel_width,
      na.rm = TRUE
    ),

    mean_relative_width = mean(
      rel_width,
      na.rm = TRUE
    ),

    q25_relative_width = quantile(
      rel_width,
      0.25,
      na.rm = TRUE
    ),

    q75_relative_width = quantile(
      rel_width,
      0.75,
      na.rm = TRUE
    ),

    median_pct_above_150 = median(
      pct_above_150,
      na.rm = TRUE
    ),

    .groups = "drop"
  )


write_csv(
  mc_summary,
  file.path(
    data_output_dir,
    "31_Figure6_MC_summary_REVISED.csv"
  )
)


# 9. Fit nonlinear power-law curves
#
# Functional form:
#   relative uncertainty = a * (absolute slope + 0.1)^(-b) + c

fit_mc_curve <- function(data_subset) {

  if (nrow(data_subset) < 8) {
    return(NULL)
  }

  fit <- tryCatch(

    nls(
      rel_width ~
        a * (abs_slope + 0.1)^(-b) + c,

      data = data_subset,

      start = list(
        a = 3,
        b = 1,
        c = 0.2
      ),

      algorithm = "port",

      lower = c(
        a = 0,
        b = 0,
        c = 0
      ),

      upper = c(
        a = Inf,
        b = Inf,
        c = Inf
      ),

      control = nls.control(
        maxiter = 500,
        warnOnly = TRUE
      )
    ),

    error = function(e) {
      NULL
    }
  )

  if (is.null(fit)) {
    return(NULL)
  }

  x_sequence <- exp(
    seq(
      log(
        min(
          data_subset$abs_slope,
          na.rm = TRUE
        )
      ),

      log(
        max(
          data_subset$abs_slope,
          na.rm = TRUE
        )
      ),

      length.out = 300
    )
  )

  predicted_values <- predict(
    fit,
    newdata = data.frame(
      abs_slope = x_sequence
    )
  )

  data.frame(
    abs_slope = x_sequence,
    rel_width = predicted_values,
    variable = as.character(
      unique(
        data_subset$variable
      )
    )
  )
}


mc_fit_list <- lapply(
  flux_levels,
  function(current_flux) {

    current_data <- mc_plot_df %>%
      filter(
        variable == current_flux
      )

    fit_mc_curve(
      current_data
    )
  }
)


mc_fit_list <- mc_fit_list[
  !vapply(
    mc_fit_list,
    is.null,
    logical(1)
  )
]


if (length(mc_fit_list) > 0) {

  mc_fit_df <- bind_rows(
    mc_fit_list
  ) %>%
    mutate(
      variable = factor(
        variable,
        levels = flux_levels
      )
    )

} else {

  mc_fit_df <- data.frame(
    abs_slope = numeric(0),
    rel_width = numeric(0),
    variable = factor(
      character(0),
      levels = flux_levels
    )
  )
}


# 10. Panel B

panel_b <- ggplot(
  mc_plot_df,
  aes(
    x = abs_slope,
    y = rel_width,
    colour = variable,
    shape = group
  )
) +
  geom_point(
    size = 1.65,
    alpha = 0.68,
    stroke = 0.4
  ) +
  geom_line(
    data = mc_fit_df,
    aes(
      x = abs_slope,
      y = rel_width,
      colour = variable
    ),
    inherit.aes = FALSE,
    linewidth = 0.90
  ) +
  scale_x_log10(
    breaks = c(
      0.5,
      1,
      5,
      10,
      50,
      100
    )
  ) +
  scale_colour_manual(
    name = "Flux",
    values = flux_colors
  ) +
  scale_shape_manual(
    name = "Record-length group",
    values = group_shapes,
    labels = c(
      "A" = "A (≥25 yr)",
      "B" = "B (20–24 yr)",
      "C" = "C (15–19 yr)"
    )
  ) +
  labs(
    x = expression(
      "Absolute trend magnitude (g C " *
        m^{-2} *
        " " *
        yr^{-2} *
        ")"
    ),

    y = "Relative Monte Carlo uncertainty\n(p95 − p05) / original ToE"
  ) +
  base_theme +
  theme(
    legend.position = "right",

    legend.box = "vertical",

    legend.key.height = grid::unit(
      0.40,
      "cm"
    ),

    legend.spacing.y = grid::unit(
      0.06,
      "cm"
    ),

    plot.margin = margin(
      t = 7,
      r = 7,
      b = 7,
      l = 24
    )
  )


# PANEL C
# Standardized regression coefficients


# 11. Read validated regression results

regression_raw <- read_csv(
  regression_file,
  show_col_types = FALSE
)


required_regression_columns <- c(
  "variable",
  "predictor",
  "standardized_beta",
  "confidence_interval_low",
  "confidence_interval_high",
  "p_value"
)

missing_regression_columns <- setdiff(
  required_regression_columns,
  names(regression_raw)
)

if (length(missing_regression_columns) > 0) {

  stop(
    paste0(
      "Missing regression columns: ",
      paste(
        missing_regression_columns,
        collapse = ", "
      )
    )
  )
}


regression_plot_df <- regression_raw %>%
  filter(
    variable %in% c(
      "ALL",
      "NEE",
      "GPP",
      "RECO"
    ),

    predictor %in% c(
      "Trend magnitude",
      "Record length"
    )
  ) %>%
  mutate(
    variable = factor(
      variable,
      levels = c(
        "ALL",
        "NEE",
        "GPP",
        "RECO"
      )
    ),

    predictor = factor(
      predictor,
      levels = c(
        "Trend magnitude",
        "Record length"
      )
    )
  )


write_csv(
  regression_plot_df,
  file.path(
    data_output_dir,
    "31_Figure6_regression_summary_REVISED.csv"
  )
)


# 12. Panel C

panel_c <- ggplot(
  regression_plot_df,
  aes(
    x = standardized_beta,
    y = variable,
    shape = predictor
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.55,
    colour = "gray30"
  ) +
  geom_errorbar(
    aes(
      xmin = confidence_interval_low,
      xmax = confidence_interval_high
    ),
    orientation = "y",
    width = 0.14,
    linewidth = 0.62,
    position = position_dodge(
      width = 0.48
    )
  ) +
  geom_point(
    size = 2.90,
    position = position_dodge(
      width = 0.48
    )
  ) +
  scale_shape_manual(
    values = c(
      "Trend magnitude" = 16,
      "Record length" = 17
    )
  ) +
  scale_y_discrete(
    limits = rev(
      levels(
        regression_plot_df$variable
      )
    )
  ) +
  labs(
    x = "Standardized regression coefficient",
    y = NULL,
    shape = NULL
  ) +
  base_theme +
  theme(
    legend.position = "top",

    legend.justification = "center",

    axis.text.y = element_text(
      size = 10
    ),

    plot.margin = margin(
      t = 8,
      r = 10,
      b = 7,
      l = 7
    )
  )


# COMBINE PANELS


# 13. Revised layout
#
# The spacer prevents Panels A and B from visually colliding.
#
# Top row:
#   Panel A | spacer | Panel B
#
# Bottom row:
#   Panel C across the full width

top_row <- panel_a +
  plot_spacer() +
  panel_b +
  plot_layout(
    widths = c(
      1.22,
      0.055,
      0.78
    )
  )


figure_6 <- top_row / panel_c +
  plot_layout(
    heights = c(
      1.10,
      0.72
    )
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    plot.tag = element_text(
      size = 14,
      face = "bold",
      colour = "black"
    ),

    plot.tag.position = c(
      0.01,
      0.99
    )
  )


# 14. Save final revised figure

figure_png <- file.path(
  main_figure_dir,
  "Figure6_robustness_summary_REVISED.png"
)

figure_pdf <- file.path(
  main_figure_dir,
  "Figure6_robustness_summary_REVISED.pdf"
)


ggsave(
  filename = figure_png,
  plot = figure_6,
  width = 14.0,
  height = 10.2,
  dpi = 500,
  bg = "white"
)


ggsave(
  filename = figure_pdf,
  plot = figure_6,
  width = 14.0,
  height = 10.2,
  device = cairo_pdf,
  bg = "white"
)


# 15. Console output

cat("\n============================================================\n")
cat("REVISED FIGURE 6 CREATED SUCCESSFULLY\n")
cat("============================================================\n\n")

cat("PNG saved to:\n")
cat(figure_png, "\n\n")

cat("PDF saved to:\n")
cat(figure_pdf, "\n\n")

cat("Panel A contains Groups A-D.\n")
cat("Panels B and C represent the primary Groups A-C dataset.\n")
cat("Panel B curves are nonlinear power-law fits.\n\n")

cat("Supporting tables saved to DATA_OUTPUT:\n")

cat(
  file.path(
    data_output_dir,
    "31_Figure6_LOYO_summary_REVISED.csv"
  ),
  "\n"
)

cat(
  file.path(
    data_output_dir,
    "31_Figure6_MC_summary_REVISED.csv"
  ),
  "\n"
)

cat(
  file.path(
    data_output_dir,
    "31_Figure6_regression_summary_REVISED.csv"
  ),
  "\n\n"
)

print(
  figure_6
)
