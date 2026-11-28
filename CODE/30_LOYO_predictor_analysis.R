# Analyze predictors of LOYO stability.

rm(list = ls())
graphics.off()
options(stringsAsFactors = FALSE)
options(scipen = 999)


# 1. Required packages

required_packages <- c(
  "tidyverse",
  "broom"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  stop("Missing packages: ", paste(missing_packages, collapse = ", "))
}

suppressPackageStartupMessages({
  library(tidyverse)
  library(broom)
})


# 2. Project paths

project_dir <- getwd()

data_output_dir <- file.path(
  project_dir,
  "DATA_OUTPUT"
)

main_figure_dir <- file.path(
  project_dir,
  "FIGURES",
  "main"
)

supp_figure_dir <- file.path(
  project_dir,
  "FIGURES",
  "supplementary"
)

input_file <- file.path(
  data_output_dir,
  "12_LOYO_results_ABCD.csv"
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

dir.create(
  supp_figure_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

if (!file.exists(input_file)) {
  stop(
    paste0(
      "\nINPUT FILE NOT FOUND:\n",
      input_file,
      "\n\nCheck that 12_LOYO_results_ABCD.csv is located in DATA_OUTPUT."
    )
  )
}


# 3. Read input

loyo_raw <- readr::read_csv(
  input_file,
  show_col_types = FALSE
)

cat("\n============================================================\n")
cat("INPUT FILE LOADED\n")
cat("============================================================\n")
cat("File: ", input_file, "\n", sep = "")
cat("Rows: ", nrow(loyo_raw), "\n", sep = "")
cat("Columns: ", ncol(loyo_raw), "\n\n", sep = "")


# 4. Verify required columns

required_columns <- c(
  "site_id",
  "variable",
  "group",
  "n_valid",
  "original_slope",
  "loyo_cv_percent"
)

missing_columns <- setdiff(
  required_columns,
  names(loyo_raw)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "\nRequired columns are missing:\n",
      paste(missing_columns, collapse = ", ")
    )
  )
}

cat("All required columns are present.\n\n")


# 5. Prepare analysis dataset

loyo <- loyo_raw %>%
  transmute(
    site_id = as.character(site_id),

    variable = factor(
      variable,
      levels = c("NEE", "GPP", "RECO")
    ),

    group = factor(
      group,
      levels = c("A", "B", "C", "D")
    ),

    record_length = as.numeric(n_valid),

    original_slope = as.numeric(original_slope),

    abs_slope = abs(as.numeric(original_slope)),

    loyo_cv = as.numeric(loyo_cv_percent)
  ) %>%
  filter(
    !is.na(site_id),
    !is.na(variable),
    !is.na(group),
    !is.na(record_length),
    !is.na(abs_slope),
    !is.na(loyo_cv),
    record_length > 0,
    abs_slope > 0,
    loyo_cv > 0
  ) %>%
  mutate(
    log_abs_slope = log10(abs_slope),
    log_loyo_cv = log10(loyo_cv)
  )


# 6. Data audit

data_audit <- tibble(
  input_rows = nrow(loyo_raw),

  retained_rows = nrow(loyo),

  excluded_rows = nrow(loyo_raw) - nrow(loyo),

  unique_sites = n_distinct(loyo$site_id),

  minimum_record_length = min(
    loyo$record_length,
    na.rm = TRUE
  ),

  maximum_record_length = max(
    loyo$record_length,
    na.rm = TRUE
  ),

  minimum_abs_slope = min(
    loyo$abs_slope,
    na.rm = TRUE
  ),

  maximum_abs_slope = max(
    loyo$abs_slope,
    na.rm = TRUE
  ),

  minimum_loyo_cv = min(
    loyo$loyo_cv,
    na.rm = TRUE
  ),

  maximum_loyo_cv = max(
    loyo$loyo_cv,
    na.rm = TRUE
  )
)

count_by_flux_group <- loyo %>%
  count(
    variable,
    group,
    name = "n"
  ) %>%
  arrange(
    variable,
    group
  )

write_csv(
  data_audit,
  file.path(
    data_output_dir,
    "30_LOYO_data_audit.csv"
  )
)

write_csv(
  count_by_flux_group,
  file.path(
    data_output_dir,
    "30_LOYO_count_by_flux_group.csv"
  )
)

cat("============================================================\n")
cat("DATA AUDIT\n")
cat("============================================================\n")
print(data_audit)

cat("\nCounts by flux and record-length group:\n")
print(count_by_flux_group)


# 7. Descriptive LOYO statistics by group

group_summary <- loyo %>%
  group_by(
    variable,
    group
  ) %>%
  summarise(
    n = n(),

    median_loyo_cv = median(
      loyo_cv,
      na.rm = TRUE
    ),

    mean_loyo_cv = mean(
      loyo_cv,
      na.rm = TRUE
    ),

    sd_loyo_cv = sd(
      loyo_cv,
      na.rm = TRUE
    ),

    q25_loyo_cv = quantile(
      loyo_cv,
      probs = 0.25,
      na.rm = TRUE
    ),

    q75_loyo_cv = quantile(
      loyo_cv,
      probs = 0.75,
      na.rm = TRUE
    ),

    median_abs_slope = median(
      abs_slope,
      na.rm = TRUE
    ),

    median_record_length = median(
      record_length,
      na.rm = TRUE
    ),

    .groups = "drop"
  )

write_csv(
  group_summary,
  file.path(
    data_output_dir,
    "30_LOYO_group_summary.csv"
  )
)


# 8. Predictor correlations
#
# Main question:
# Are record length and trend magnitude strongly correlated?

safe_cor <- function(x, y, method_name) {

  if (
    length(x) < 3 ||
    sd(x, na.rm = TRUE) == 0 ||
    sd(y, na.rm = TRUE) == 0
  ) {
    return(NA_real_)
  }

  cor(
    x,
    y,
    use = "complete.obs",
    method = method_name
  )
}


correlation_overall <- loyo %>%
  summarise(
    variable = "ALL",

    n = n(),

    pearson_length_vs_abs_slope = safe_cor(
      record_length,
      abs_slope,
      "pearson"
    ),

    spearman_length_vs_abs_slope = safe_cor(
      record_length,
      abs_slope,
      "spearman"
    ),

    pearson_length_vs_log_abs_slope = safe_cor(
      record_length,
      log_abs_slope,
      "pearson"
    ),

    spearman_length_vs_log_abs_slope = safe_cor(
      record_length,
      log_abs_slope,
      "spearman"
    )
  )


correlation_by_flux <- loyo %>%
  group_by(variable) %>%
  summarise(
    n = n(),

    pearson_length_vs_abs_slope = safe_cor(
      record_length,
      abs_slope,
      "pearson"
    ),

    spearman_length_vs_abs_slope = safe_cor(
      record_length,
      abs_slope,
      "spearman"
    ),

    pearson_length_vs_log_abs_slope = safe_cor(
      record_length,
      log_abs_slope,
      "pearson"
    ),

    spearman_length_vs_log_abs_slope = safe_cor(
      record_length,
      log_abs_slope,
      "spearman"
    ),

    .groups = "drop"
  ) %>%
  mutate(
    variable = as.character(variable)
  )


predictor_correlations <- bind_rows(
  correlation_overall,
  correlation_by_flux
)

write_csv(
  predictor_correlations,
  file.path(
    data_output_dir,
    "30_LOYO_predictor_correlations.csv"
  )
)

cat("\n============================================================\n")
cat("PREDICTOR CORRELATIONS\n")
cat("============================================================\n")
print(predictor_correlations)


# 9. Utility functions

z_score <- function(x) {

  x_sd <- sd(
    x,
    na.rm = TRUE
  )

  if (
    is.na(x_sd) ||
    x_sd == 0
  ) {
    stop("Cannot standardize a variable with zero variance.")
  }

  as.numeric(
    (
      x - mean(
        x,
        na.rm = TRUE
      )
    ) / x_sd
  )
}


manual_two_predictor_vif <- function(x1, x2) {

  predictor_r <- cor(
    x1,
    x2,
    use = "complete.obs",
    method = "pearson"
  )

  vif_value <- 1 / (
    1 - predictor_r^2
  )

  tibble(
    predictor_correlation = predictor_r,
    vif_predictor_1 = vif_value,
    vif_predictor_2 = vif_value
  )
}


extract_model_results <- function(
    model,
    analysis_scale,
    flux_name,
    n_observations
) {

  broom::tidy(
    model,
    conf.int = TRUE,
    conf.level = 0.95
  ) %>%
    mutate(
      analysis_scale = analysis_scale,
      variable = flux_name,
      n = n_observations,
      r_squared = summary(model)$r.squared,
      adjusted_r_squared = summary(model)$adj.r.squared
    ) %>%
    select(
      analysis_scale,
      variable,
      term,
      estimate,
      std.error,
      statistic,
      p.value,
      conf.low,
      conf.high,
      n,
      r_squared,
      adjusted_r_squared
    )
}


extract_model_summary <- function(
    model,
    analysis_scale,
    flux_name,
    n_observations
) {

  broom::glance(model) %>%
    mutate(
      analysis_scale = analysis_scale,
      variable = flux_name,
      n = n_observations
    ) %>%
    select(
      analysis_scale,
      variable,
      n,
      r.squared,
      adj.r.squared,
      sigma,
      statistic,
      p.value,
      AIC,
      BIC,
      logLik,
      deviance,
      df.residual
    )
}


calculate_delta_r2 <- function(
    full_model,
    no_slope_model,
    no_length_model,
    analysis_scale,
    flux_name
) {

  full_r2 <- summary(
    full_model
  )$r.squared

  no_slope_r2 <- summary(
    no_slope_model
  )$r.squared

  no_length_r2 <- summary(
    no_length_model
  )$r.squared

  tibble(
    analysis_scale = analysis_scale,
    variable = flux_name,

    full_model_r_squared = full_r2,

    delta_r2_trend_magnitude =
      full_r2 - no_slope_r2,

    delta_r2_record_length =
      full_r2 - no_length_r2
  )
}


# 10. Flux-specific model function

run_flux_models <- function(
    data,
    flux_name
) {

  model_data <- data %>%
    filter(
      variable == flux_name
    ) %>%
    mutate(
      z_log_loyo_cv = z_score(
        log_loyo_cv
      ),

      z_log_abs_slope = z_score(
        log_abs_slope
      ),

      z_record_length = z_score(
        record_length
      ),

      z_raw_loyo_cv = z_score(
        loyo_cv
      ),

      z_raw_abs_slope = z_score(
        abs_slope
      )
    )

  # Primary log-transformed standardized model

  primary_full <- lm(
    z_log_loyo_cv ~
      z_log_abs_slope +
      z_record_length,
    data = model_data
  )

  primary_no_slope <- lm(
    z_log_loyo_cv ~
      z_record_length,
    data = model_data
  )

  primary_no_length <- lm(
    z_log_loyo_cv ~
      z_log_abs_slope,
    data = model_data
  )


  # Raw-scale standardized sensitivity model

  raw_full <- lm(
    z_raw_loyo_cv ~
      z_raw_abs_slope +
      z_record_length,
    data = model_data
  )

  raw_no_slope <- lm(
    z_raw_loyo_cv ~
      z_record_length,
    data = model_data
  )

  raw_no_length <- lm(
    z_raw_loyo_cv ~
      z_raw_abs_slope,
    data = model_data
  )


  # Coefficients

  coefficient_results <- bind_rows(
    extract_model_results(
      primary_full,
      "Primary log-transformed",
      flux_name,
      nrow(model_data)
    ),

    extract_model_results(
      raw_full,
      "Raw-scale sensitivity",
      flux_name,
      nrow(model_data)
    )
  )


  # Model summaries

  model_summaries <- bind_rows(
    extract_model_summary(
      primary_full,
      "Primary log-transformed",
      flux_name,
      nrow(model_data)
    ),

    extract_model_summary(
      raw_full,
      "Raw-scale sensitivity",
      flux_name,
      nrow(model_data)
    )
  )


  # Unique additional explanatory contribution

  delta_r2_results <- bind_rows(
    calculate_delta_r2(
      primary_full,
      primary_no_slope,
      primary_no_length,
      "Primary log-transformed",
      flux_name
    ),

    calculate_delta_r2(
      raw_full,
      raw_no_slope,
      raw_no_length,
      "Raw-scale sensitivity",
      flux_name
    )
  )


  # VIF

  primary_vif <- manual_two_predictor_vif(
    model_data$z_log_abs_slope,
    model_data$z_record_length
  ) %>%
    mutate(
      analysis_scale = "Primary log-transformed",
      variable = flux_name
    )

  raw_vif <- manual_two_predictor_vif(
    model_data$z_raw_abs_slope,
    model_data$z_record_length
  ) %>%
    mutate(
      analysis_scale = "Raw-scale sensitivity",
      variable = flux_name
    )

  vif_results <- bind_rows(
    primary_vif,
    raw_vif
  ) %>%
    select(
      analysis_scale,
      variable,
      everything()
    )


  list(
    data = model_data,

    primary_model = primary_full,

    raw_model = raw_full,

    coefficients = coefficient_results,

    model_summaries = model_summaries,

    delta_r2 = delta_r2_results,

    vif = vif_results
  )
}


# 11. Run NEE, GPP, and RECO models

nee_results <- run_flux_models(
  loyo,
  "NEE"
)

gpp_results <- run_flux_models(
  loyo,
  "GPP"
)

reco_results <- run_flux_models(
  loyo,
  "RECO"
)


# 12. Pooled model
#
# Flux identity is included as a control factor.
# Because some sites occur for multiple fluxes, the pooled model
# should be interpreted as a network-level descriptive synthesis.
# Flux-specific models are the primary inferential results.

pooled_data <- loyo %>%
  mutate(
    z_log_loyo_cv = z_score(
      log_loyo_cv
    ),

    z_log_abs_slope = z_score(
      log_abs_slope
    ),

    z_record_length = z_score(
      record_length
    ),

    z_raw_loyo_cv = z_score(
      loyo_cv
    ),

    z_raw_abs_slope = z_score(
      abs_slope
    )
  )


pooled_primary_full <- lm(
  z_log_loyo_cv ~
    z_log_abs_slope +
    z_record_length +
    variable,
  data = pooled_data
)

pooled_primary_no_slope <- lm(
  z_log_loyo_cv ~
    z_record_length +
    variable,
  data = pooled_data
)

pooled_primary_no_length <- lm(
  z_log_loyo_cv ~
    z_log_abs_slope +
    variable,
  data = pooled_data
)


pooled_raw_full <- lm(
  z_raw_loyo_cv ~
    z_raw_abs_slope +
    z_record_length +
    variable,
  data = pooled_data
)

pooled_raw_no_slope <- lm(
  z_raw_loyo_cv ~
    z_record_length +
    variable,
  data = pooled_data
)

pooled_raw_no_length <- lm(
  z_raw_loyo_cv ~
    z_raw_abs_slope +
    variable,
  data = pooled_data
)


pooled_coefficients <- bind_rows(
  extract_model_results(
    pooled_primary_full,
    "Primary log-transformed",
    "ALL",
    nrow(pooled_data)
  ),

  extract_model_results(
    pooled_raw_full,
    "Raw-scale sensitivity",
    "ALL",
    nrow(pooled_data)
  )
)


pooled_model_summaries <- bind_rows(
  extract_model_summary(
    pooled_primary_full,
    "Primary log-transformed",
    "ALL",
    nrow(pooled_data)
  ),

  extract_model_summary(
    pooled_raw_full,
    "Raw-scale sensitivity",
    "ALL",
    nrow(pooled_data)
  )
)


pooled_delta_r2 <- bind_rows(
  calculate_delta_r2(
    pooled_primary_full,
    pooled_primary_no_slope,
    pooled_primary_no_length,
    "Primary log-transformed",
    "ALL"
  ),

  calculate_delta_r2(
    pooled_raw_full,
    pooled_raw_no_slope,
    pooled_raw_no_length,
    "Raw-scale sensitivity",
    "ALL"
  )
)


pooled_primary_vif <- manual_two_predictor_vif(
  pooled_data$z_log_abs_slope,
  pooled_data$z_record_length
) %>%
  mutate(
    analysis_scale = "Primary log-transformed",
    variable = "ALL"
  )


pooled_raw_vif <- manual_two_predictor_vif(
  pooled_data$z_raw_abs_slope,
  pooled_data$z_record_length
) %>%
  mutate(
    analysis_scale = "Raw-scale sensitivity",
    variable = "ALL"
  )


pooled_vif <- bind_rows(
  pooled_primary_vif,
  pooled_raw_vif
) %>%
  select(
    analysis_scale,
    variable,
    everything()
  )


# 13. Combine all model outputs

all_coefficients <- bind_rows(
  pooled_coefficients,
  nee_results$coefficients,
  gpp_results$coefficients,
  reco_results$coefficients
)


all_model_summaries <- bind_rows(
  pooled_model_summaries,
  nee_results$model_summaries,
  gpp_results$model_summaries,
  reco_results$model_summaries
)


all_delta_r2 <- bind_rows(
  pooled_delta_r2,
  nee_results$delta_r2,
  gpp_results$delta_r2,
  reco_results$delta_r2
)


all_vif <- bind_rows(
  pooled_vif,
  nee_results$vif,
  gpp_results$vif,
  reco_results$vif
)


# 14. Create publication-oriented predictor table

predictor_coefficients <- all_coefficients %>%
  filter(
    term %in% c(
      "z_log_abs_slope",
      "z_raw_abs_slope",
      "z_record_length"
    )
  ) %>%
  mutate(
    predictor = case_when(
      term %in% c(
        "z_log_abs_slope",
        "z_raw_abs_slope"
      ) ~ "Trend magnitude",

      term == "z_record_length" ~ "Record length",

      TRUE ~ term
    ),

    variable = factor(
      variable,
      levels = c(
        "ALL",
        "NEE",
        "GPP",
        "RECO"
      )
    )
  ) %>%
  arrange(
    analysis_scale,
    variable,
    predictor
  ) %>%
  select(
    analysis_scale,
    variable,
    predictor,
    standardized_beta = estimate,
    standard_error = std.error,
    confidence_interval_low = conf.low,
    confidence_interval_high = conf.high,
    t_statistic = statistic,
    p_value = p.value,
    n,
    r_squared,
    adjusted_r_squared
  )


# 15. Merge primary coefficients with ΔR²

primary_predictor_table <- predictor_coefficients %>%
  filter(
    analysis_scale == "Primary log-transformed"
  ) %>%
  left_join(
    all_delta_r2 %>%
      filter(
        analysis_scale == "Primary log-transformed"
      ) %>%
      pivot_longer(
        cols = c(
          delta_r2_trend_magnitude,
          delta_r2_record_length
        ),
        names_to = "delta_r2_term",
        values_to = "unique_delta_r2"
      ) %>%
      mutate(
        predictor = case_when(
          delta_r2_term ==
            "delta_r2_trend_magnitude" ~
            "Trend magnitude",

          delta_r2_term ==
            "delta_r2_record_length" ~
            "Record length",

          TRUE ~ NA_character_
        )
      ) %>%
      select(
        variable,
        predictor,
        unique_delta_r2
      ),
    by = c(
      "variable",
      "predictor"
    )
  )


# 16. Save tabular outputs to DATA_OUTPUT

write_csv(
  all_coefficients,
  file.path(
    data_output_dir,
    "30_LOYO_regression_all_coefficients.csv"
  )
)


write_csv(
  predictor_coefficients,
  file.path(
    data_output_dir,
    "30_LOYO_regression_predictor_coefficients.csv"
  )
)


write_csv(
  primary_predictor_table,
  file.path(
    data_output_dir,
    "30_LOYO_primary_regression_table.csv"
  )
)


write_csv(
  all_model_summaries,
  file.path(
    data_output_dir,
    "30_LOYO_regression_model_summaries.csv"
  )
)


write_csv(
  all_delta_r2,
  file.path(
    data_output_dir,
    "30_LOYO_unique_delta_R2.csv"
  )
)


write_csv(
  all_vif,
  file.path(
    data_output_dir,
    "30_LOYO_predictor_VIF.csv"
  )
)


# 17. Candidate Figure A:
# LOYO instability by record-length group
#
# Saved as supplementary candidate until final Figure 6 design
# is approved.

group_plot <- ggplot(
  loyo,
  aes(
    x = group,
    y = loyo_cv
  )
) +
  geom_violin(
    trim = FALSE,
    alpha = 0.35
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA
  ) +
  geom_jitter(
    width = 0.10,
    height = 0,
    alpha = 0.50,
    size = 1.2
  ) +
  facet_wrap(
    ~ variable,
    scales = "free_y",
    nrow = 1
  ) +
  labs(
    x = "Record-length group",
    y = "LOYO coefficient of variation (%)"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    ),
    legend.position = "none"
  )


ggsave(
  filename = file.path(
    supp_figure_dir,
    "30_candidate_LOYO_by_record_length_group.png"
  ),
  plot = group_plot,
  width = 9,
  height = 4,
  dpi = 400
)


ggsave(
  filename = file.path(
    supp_figure_dir,
    "30_candidate_LOYO_by_record_length_group.pdf"
  ),
  plot = group_plot,
  width = 9,
  height = 4,
  device = cairo_pdf
)


# 18. Candidate Figure B:
# LOYO instability versus trend magnitude

trend_plot <- ggplot(
  loyo,
  aes(
    x = abs_slope,
    y = loyo_cv
  )
) +
  geom_point(
    alpha = 0.55,
    size = 1.5
  ) +
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    linewidth = 0.8
  ) +
  scale_x_log10() +
  scale_y_log10() +
  facet_wrap(
    ~ variable,
    nrow = 1
  ) +
  labs(
    x = "Absolute trend magnitude",
    y = "LOYO coefficient of variation (%)"
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(
      face = "bold"
    )
  )


ggsave(
  filename = file.path(
    supp_figure_dir,
    "30_candidate_LOYO_vs_trend_magnitude.png"
  ),
  plot = trend_plot,
  width = 9,
  height = 4,
  dpi = 400
)


ggsave(
  filename = file.path(
    supp_figure_dir,
    "30_candidate_LOYO_vs_trend_magnitude.pdf"
  ),
  plot = trend_plot,
  width = 9,
  height = 4,
  device = cairo_pdf
)


# 19. Standardized coefficient plot

coefficient_plot_data <- primary_predictor_table %>%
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


coefficient_plot <- ggplot(
  coefficient_plot_data,
  aes(
    x = standardized_beta,
    y = variable,
    shape = predictor
  )
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    linewidth = 0.6
  ) +
  geom_errorbar(
    aes(
      xmin = confidence_interval_low,
      xmax = confidence_interval_high
    ),
    orientation = "y",
    width = 0.14,
    position = position_dodge(
      width = 0.5
    )
  ) +
  geom_point(
    size = 2.8,
    position = position_dodge(
      width = 0.5
    )
  ) +
  labs(
    x = "Standardized regression coefficient",
    y = NULL,
    shape = NULL
  ) +
  theme_classic(
    base_size = 12
  ) +
  theme(
    legend.position = "top"
  )


ggsave(
  filename = file.path(
    supp_figure_dir,
    "30_LOYO_standardized_coefficient_plot.png"
  ),
  plot = coefficient_plot,
  width = 7,
  height = 4.5,
  dpi = 400
)


ggsave(
  filename = file.path(
    supp_figure_dir,
    "30_LOYO_standardized_coefficient_plot.pdf"
  ),
  plot = coefficient_plot,
  width = 7,
  height = 4.5,
  device = cairo_pdf
)


# 20. Diagnostic plots

save_diagnostic_plot <- function(
    model,
    filename
) {

  png(
    filename = filename,
    width = 2200,
    height = 2200,
    res = 250
  )

  old_par <- par(
    mfrow = c(2, 2)
  )

  plot(model)

  par(old_par)

  dev.off()
}


save_diagnostic_plot(
  pooled_primary_full,
  file.path(
    supp_figure_dir,
    "30_diagnostic_pooled_primary_model.png"
  )
)


save_diagnostic_plot(
  nee_results$primary_model,
  file.path(
    supp_figure_dir,
    "30_diagnostic_NEE_primary_model.png"
  )
)


save_diagnostic_plot(
  gpp_results$primary_model,
  file.path(
    supp_figure_dir,
    "30_diagnostic_GPP_primary_model.png"
  )
)


save_diagnostic_plot(
  reco_results$primary_model,
  file.path(
    supp_figure_dir,
    "30_diagnostic_RECO_primary_model.png"
  )
)


# 21. Save console-readable model summaries

summary_output_file <- file.path(
  data_output_dir,
  "30_LOYO_model_summary_console.txt"
)

sink(summary_output_file)

cat("============================================================\n")
cat("LOYO PREDICTOR ANALYSIS\n")
cat("============================================================\n\n")

cat("Primary model:\n")
cat(
  "z[log10(LOYO CV)] ~ ",
  "z[log10(|slope|)] + z[record length]\n\n",
  sep = ""
)

cat("Flux-specific models are the primary inferential models.\n")
cat(
  "The pooled model controls for flux identity and is treated ",
  "as a network-level synthesis.\n\n",
  sep = ""
)

cat("============================================================\n")
cat("POOLED PRIMARY MODEL\n")
cat("============================================================\n")
print(summary(pooled_primary_full))

cat("\n============================================================\n")
cat("NEE PRIMARY MODEL\n")
cat("============================================================\n")
print(summary(nee_results$primary_model))

cat("\n============================================================\n")
cat("GPP PRIMARY MODEL\n")
cat("============================================================\n")
print(summary(gpp_results$primary_model))

cat("\n============================================================\n")
cat("RECO PRIMARY MODEL\n")
cat("============================================================\n")
print(summary(reco_results$primary_model))

cat("\n============================================================\n")
cat("PRIMARY STANDARDIZED COEFFICIENT TABLE\n")
cat("============================================================\n")
print(primary_predictor_table)

cat("\n============================================================\n")
cat("PREDICTOR CORRELATIONS\n")
cat("============================================================\n")
print(predictor_correlations)

cat("\n============================================================\n")
cat("VIF RESULTS\n")
cat("============================================================\n")
print(all_vif)

sink()


# 22. Final console output

cat("\n\n============================================================\n")
cat("ANALYSIS COMPLETED SUCCESSFULLY\n")
cat("============================================================\n")

cat("\nPrimary regression results:\n")
print(primary_predictor_table)

cat("\nModel summaries:\n")
print(
  all_model_summaries %>%
    filter(
      analysis_scale == "Primary log-transformed"
    )
)

cat("\nUnique additional R-squared contributions:\n")
print(
  all_delta_r2 %>%
    filter(
      analysis_scale == "Primary log-transformed"
    )
)

cat("\nPredictor VIF values:\n")
print(
  all_vif %>%
    filter(
      analysis_scale == "Primary log-transformed"
    )
)

cat("\nTabular outputs saved to:\n")
cat(data_output_dir, "\n")

cat("\nDiagnostic and candidate figures saved to:\n")
cat(supp_figure_dir, "\n")

cat(
  "\nNo figure has yet been saved as the final main-text ",
  "Figure 6.\n",
  sep = ""
)

cat(
  "The final combined figure will be saved to:\n",
  main_figure_dir,
  "\n",
  sep = ""
)
