# Plot site-level moving-average effects.

rm(list = ls())

required_packages <- c(
  "dplyr",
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

library(dplyr)
library(ggplot2)
library(patchwork)
library(scales)


# 2. USER SETTINGS

root <- getwd()

toe_limit <- 150

flux_levels <- c(
  "NEE",
  "GPP",
  "RECO"
)

window_levels <- c(
  "MA-5",
  "MA-8"
)


# 3. FILE PATHS

input_file <- file.path(
  root,
  "DATA_OUTPUT",
  "27_MA_signal_noise_site_level.csv"
)

table_dir <- file.path(
  root,
  "TABLES"
)

figure_dir <- file.path(
  root,
  "FIGURES",
  "supplementary"
)

results_dir <- file.path(
  root,
  "DATA_OUTPUT"
)

dir.create(
  table_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

dir.create(
  results_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_file)) {
  stop(
    "Required input file was not found:\n",
    input_file,
    "\nRun the existing diagnostic analysis first."
  )
}


# 4. READ AND CHECK INPUT

diagnostics <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "site_id",
  "flux",
  "group",
  "window",
  "window_label",
  "noise_adj_matched",
  "noise_ma",
  "noise_smoothing_percent",
  "slope_adj_matched",
  "slope_ma",
  "slope_smoothing_percent",
  "toe_adj_matched",
  "toe_ma",
  "toe_smoothing_percent"
)

missing_columns <- setdiff(
  required_columns,
  names(diagnostics)
)

if (length(missing_columns) > 0) {
  stop(
    "The input file is missing required columns:\n",
    paste(missing_columns, collapse = ", ")
  )
}

diagnostics <- diagnostics %>%
  mutate(
    site_id = as.character(site_id),
    flux = factor(
      flux,
      levels = flux_levels
    ),
    window_label = factor(
      window_label,
      levels = window_levels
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
    !is.na(flux),
    !is.na(window_label),
    !is.na(group)
  )

if (nrow(diagnostics) == 0) {
  stop(
    "No valid Group A-C diagnostic rows were found."
  )
}


# 5. DEFINE VALID COMPARISON FLAGS

diagnostics <- diagnostics %>%
  mutate(
    valid_noise_pair = (
      is.finite(noise_adj_matched) &
        is.finite(noise_ma) &
        noise_adj_matched > 0 &
        noise_ma >= 0
    ),

    valid_slope_pair = (
      is.finite(slope_adj_matched) &
        is.finite(slope_ma) &
        slope_adj_matched > 0 &
        slope_ma >= 0
    ),

    valid_toe_pair_matched = (
      is.finite(toe_adj_matched) &
        is.finite(toe_ma) &
        toe_adj_matched >= 0 &
        toe_ma >= 0 &
        toe_adj_matched <= toe_limit &
        toe_ma <= toe_limit
    )
  )


# 6. HELPER FUNCTIONS

median_safe <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  median(
    x,
    na.rm = TRUE
  )
}


q25_safe <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = 0.25,
      na.rm = TRUE,
      names = FALSE
    )
  )
}


q75_safe <- function(x) {

  x <- x[
    is.finite(x)
  ]

  if (length(x) == 0) {
    return(NA_real_)
  }

  as.numeric(
    quantile(
      x,
      probs = 0.75,
      na.rm = TRUE,
      names = FALSE
    )
  )
}


format_median_iqr <- function(
    median_value,
    q25_value,
    q75_value,
    digits = 1
) {

  if (
    is.na(median_value) ||
    is.na(q25_value) ||
    is.na(q75_value)
  ) {
    return(NA_character_)
  }

  paste0(
    formatC(
      median_value,
      format = "f",
      digits = digits
    ),
    " (",
    formatC(
      q25_value,
      format = "f",
      digits = digits
    ),
    ", ",
    formatC(
      q75_value,
      format = "f",
      digits = digits
    ),
    ")"
  )
}


# 7. SUPPLEMENTARY TABLE S1
# Noise and slope use all valid matched-span pairs.
# ToE uses valid matched-span pairs with both estimates <=150 years.

table_numeric <- diagnostics %>%
  group_by(
    flux,
    window_label
  ) %>%
  summarise(
    n_noise = sum(
      valid_noise_pair,
      na.rm = TRUE
    ),

    noise_median = median_safe(
      noise_smoothing_percent[
        valid_noise_pair
      ]
    ),

    noise_q25 = q25_safe(
      noise_smoothing_percent[
        valid_noise_pair
      ]
    ),

    noise_q75 = q75_safe(
      noise_smoothing_percent[
        valid_noise_pair
      ]
    ),

    n_slope = sum(
      valid_slope_pair,
      na.rm = TRUE
    ),

    slope_median = median_safe(
      slope_smoothing_percent[
        valid_slope_pair
      ]
    ),

    slope_q25 = q25_safe(
      slope_smoothing_percent[
        valid_slope_pair
      ]
    ),

    slope_q75 = q75_safe(
      slope_smoothing_percent[
        valid_slope_pair
      ]
    ),

    n_toe = sum(
      valid_toe_pair_matched,
      na.rm = TRUE
    ),

    toe_median = median_safe(
      toe_smoothing_percent[
        valid_toe_pair_matched
      ]
    ),

    toe_q25 = q25_safe(
      toe_smoothing_percent[
        valid_toe_pair_matched
      ]
    ),

    toe_q75 = q75_safe(
      toe_smoothing_percent[
        valid_toe_pair_matched
      ]
    ),

    .groups = "drop"
  ) %>%
  arrange(
    flux,
    window_label
  )

table_s1 <- table_numeric %>%
  mutate(
    Flux = as.character(flux),
    Window = as.character(window_label),

    `ΔNoise, median (IQR), %` = mapply(
      format_median_iqr,
      noise_median,
      noise_q25,
      noise_q75,
      MoreArgs = list(
        digits = 1
      )
    ),

    `Δ|Slope|, median (IQR), %` = mapply(
      format_median_iqr,
      slope_median,
      slope_q25,
      slope_q75,
      MoreArgs = list(
        digits = 1
      )
    ),

    `ΔToE, median (IQR), %` = mapply(
      format_median_iqr,
      toe_median,
      toe_q25,
      toe_q75,
      MoreArgs = list(
        digits = 1
      )
    )
  ) %>%
  select(
    Flux,
    Window,
    n_noise,
    `ΔNoise, median (IQR), %`,
    n_slope,
    `Δ|Slope|, median (IQR), %`,
    n_toe,
    `ΔToE, median (IQR), %`
  )

table_s1_file <- file.path(
  table_dir,
  "Supplementary_Table_S1_MA_effects.csv"
)

table_s1_numeric_file <- file.path(
  results_dir,
  "28_Supplementary_Table_S1_numeric.csv"
)

write.csv(
  table_s1,
  table_s1_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  table_numeric,
  table_s1_numeric_file,
  row.names = FALSE,
  na = ""
)


# 8. PREPARE FIGURE DATA

noise_plot_data <- diagnostics %>%
  filter(
    valid_noise_pair
  ) %>%
  transmute(
    site_id,
    flux,
    group,
    window_label,
    adjusted_value = noise_adj_matched,
    ma_value = noise_ma
  )

slope_plot_data <- diagnostics %>%
  filter(
    valid_slope_pair
  ) %>%
  transmute(
    site_id,
    flux,
    group,
    window_label,
    adjusted_value = slope_adj_matched,
    ma_value = slope_ma
  )

plot_data_file <- file.path(
  results_dir,
  "28_MA_signal_noise_plot_data.csv"
)

plot_data_output <- bind_rows(
  noise_plot_data %>%
    mutate(
      metric = "Baseline variability"
    ),

  slope_plot_data %>%
    mutate(
      metric = "Trend magnitude"
    )
)

write.csv(
  plot_data_output,
  plot_data_file,
  row.names = FALSE
)


# 9. FIGURE STYLE

window_colors <- c(
  "MA-5" = "#0072B2",
  "MA-8" = "#D55E00"
)

window_shapes <- c(
  "MA-5" = 16,
  "MA-8" = 17
)

supplementary_theme <- theme_classic(
  base_size = 11
) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 11,
      margin = margin(b = 5)
    ),

    strip.text = element_text(
      face = "bold",
      size = 10
    ),

    axis.title = element_text(
      size = 10
    ),

    axis.text = element_text(
      size = 9
    ),

    legend.position = "bottom",

    legend.title = element_blank(),

    legend.text = element_text(
      size = 9
    ),

    panel.spacing = unit(
      1.0,
      "lines"
    ),

    plot.margin = margin(
      7,
      8,
      7,
      8
    )
  )


# NOTE:
#   coord_equal() is intentionally not used. ggplot2 does not allow a fixed
#   coordinate ratio together with faceting that uses free scales. The 1:1
#   line remains valid because x and y are plotted in the same units within
#   each facet.

# 10. PANEL A — ADJUSTED NOISE VS MA NOISE

panel_a <- ggplot(
  noise_plot_data,
  aes(
    x = adjusted_value,
    y = ma_value,
    color = window_label,
    shape = window_label
  )
) +

  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.65,
    color = "grey35"
  ) +

  geom_point(
    alpha = 0.72,
    size = 2.15
  ) +

  facet_wrap(
    ~flux,
    scales = "free"
  ) +

  scale_color_manual(
    values = window_colors,
    drop = FALSE
  ) +

  scale_shape_manual(
    values = window_shapes,
    drop = FALSE
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.04,
        0.08
      )
    )
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.04,
        0.08
      )
    )
  ) +

  labs(
    title = "A  Baseline variability",
    x = expression(
      N[adjusted*", matched span"]
    ),
    y = expression(
      N[MA]
    )
  ) +

  supplementary_theme


# 11. PANEL B — ADJUSTED |SLOPE| VS MA |SLOPE|

panel_b <- ggplot(
  slope_plot_data,
  aes(
    x = adjusted_value,
    y = ma_value,
    color = window_label,
    shape = window_label
  )
) +

  geom_abline(
    intercept = 0,
    slope = 1,
    linetype = "dashed",
    linewidth = 0.65,
    color = "grey35"
  ) +

  geom_point(
    alpha = 0.72,
    size = 2.15
  ) +

  facet_wrap(
    ~flux,
    scales = "free"
  ) +

  scale_color_manual(
    values = window_colors,
    drop = FALSE
  ) +

  scale_shape_manual(
    values = window_shapes,
    drop = FALSE
  ) +

  scale_x_continuous(
    expand = expansion(
      mult = c(
        0.04,
        0.08
      )
    )
  ) +

  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.04,
        0.08
      )
    )
  ) +

  labs(
    title = "B  Trend magnitude",
    x = expression(
      "|"*S[adjusted*", matched span"]*"|"
    ),
    y = expression(
      "|"*S[MA]*"|"
    )
  ) +

  supplementary_theme


# 12. COMBINE AND SAVE SUPPLEMENTARY FIGURE S1

caption_text <- paste0(
  ""
)

figure_s1 <- (
  panel_a /
    panel_b
) +

  plot_layout(
    guides = "collect"
  ) +

  plot_annotation(
    title = paste0(
      "Effects of moving-average analysis on baseline variability ",
      "and trend magnitude"
    ),
    caption = caption_text,
    theme = theme(
      plot.title = element_text(
        face = "bold",
        size = 14,
        hjust = 0.5,
        margin = margin(
          b = 8
        )
      ),

      plot.caption = element_text(
        size = 8.5,
        hjust = 0,
        lineheight = 1.05,
        margin = margin(
          t = 8
        )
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
    legend.position = "bottom",
    text = element_text(
      family = "sans"
    )
  )

print(
  figure_s1
)

figure_png_file <- file.path(
  figure_dir,
  "Supplementary_Figure_S1_MA_effects.png"
)

figure_pdf_file <- file.path(
  figure_dir,
  "Supplementary_Figure_S1_MA_effects.pdf"
)

ggsave(
  filename = figure_png_file,
  plot = figure_s1,
  width = 10.5,
  height = 10.0,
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
  filename = figure_pdf_file,
  plot = figure_s1,
  width = 10.5,
  height = 10.0,
  units = "in",
  device = pdf_device,
  bg = "white"
)


# 13. SAVE SESSION INFORMATION

session_info_file <- file.path(
  results_dir,
  "28_MA_signal_noise_sessionInfo.txt"
)

capture.output(
  sessionInfo(),
  file = session_info_file
)


# 14. PRINT FINAL SUMMARY

cat("\n")
cat("============================================================\n")
cat("SUPPLEMENTARY TABLE S1\n")
cat("============================================================\n")

print(
  table_s1,
  row.names = FALSE
)

cat("\n")
cat("============================================================\n")
cat("SCRIPT COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")

cat("\nInput\n")
cat("-----\n")
cat(input_file, "\n")

cat("\nTable outputs\n")
cat("-------------\n")
cat(table_s1_file, "\n")
cat(table_s1_numeric_file, "\n")

cat("\nFigure outputs\n")
cat("--------------\n")
cat(figure_png_file, "\n")
cat(figure_pdf_file, "\n")

cat("\nAdditional outputs\n")
cat("------------------\n")
cat(plot_data_file, "\n")
cat(session_info_file, "\n")

cat("\nRows used\n")
cat("---------\n")
cat(
  "Noise pairs: ",
  nrow(noise_plot_data),
  "\n",
  sep = ""
)
cat(
  "Slope pairs: ",
  nrow(slope_plot_data),
  "\n",
  sep = ""
)
cat(
  "Matched-span ToE pairs <= ",
  toe_limit,
  " years: ",
  sum(diagnostics$valid_toe_pair_matched),
  "\n",
  sep = ""
)

cat("\nDone.\n")
