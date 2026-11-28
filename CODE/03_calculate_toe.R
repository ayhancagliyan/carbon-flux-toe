# Calculate raw and adjusted ToE using capped Method A.
# Apply MA-5 and MA-8 to adjusted fluxes only.
# Require at least 12 valid smoothed values. Do not apply the 150-year filter here.

rm(list = ls())

library(zoo)

root <- getwd()

adjusted_dir <- file.path(root, "DATA_INTERMEDIATE", "adjusted_series")
toe_function <- file.path(root, "CODE", "calculate_toe_function.R")
inventory_file <- file.path(root, "DATA_OUTPUT", "01_inventory_summary.csv")
adjustment_summary_file <- file.path(root, "DATA_OUTPUT", "02_adjustment_summary.csv")

out_file <- file.path(root, "DATA_OUTPUT", "03_toe_results_unfiltered.csv")

source(toe_function)

inventory <- read.csv(inventory_file, stringsAsFactors = FALSE)
adjustment_summary <- read.csv(adjustment_summary_file, stringsAsFactors = FALSE)

get_toe_A <- function(y) {
  calculate_toe(y)$ToE_A
}

get_slope_A <- function(y) {
  calculate_toe(y)$slope_A
}

get_baseline_years <- function(y) {
  calculate_toe(y)$baseline_years
}

calculate_ma_toe <- function(y, window, min_smoothed_years = 12) {

  if (all(is.na(y))) return(NA_real_)

  y_ma <- rollmean(
    y,
    k = window,
    fill = NA,
    align = "center"
  )

  valid <- !is.na(y_ma)

  if (sum(valid) < min_smoothed_years) {
    return(NA_real_)
  }

  get_toe_A(y_ma[valid])
}

site_files <- list.files(
  adjusted_dir,
  pattern = "_adjusted_series\\.csv$",
  full.names = TRUE
)

results <- data.frame()

for (f in site_files) {

  site_id <- sub("_adjusted_series\\.csv$", "", basename(f))

  dat <- read.csv(f, stringsAsFactors = FALSE)

  inv_row <- inventory[inventory$site_id == site_id, ]
  adj_row <- adjustment_summary[adjustment_summary$site_id == site_id, ]

  if (nrow(inv_row) == 0 || nrow(adj_row) == 0) next

  get_col <- function(df, col) {
    if (!col %in% names(df)) return(rep(NA_real_, nrow(df)))
    df[[col]]
  }

  NEE_raw <- get_col(dat, "NEE_raw")
  NEE_adj <- get_col(dat, "NEE_adj")

  GPP_raw <- get_col(dat, "GPP_raw")
  GPP_adj <- get_col(dat, "GPP_adj")

  RECO_raw <- get_col(dat, "RECO_raw")
  RECO_adj <- get_col(dat, "RECO_adj")

  results <- rbind(
    results,
    data.frame(
      site_id = site_id,

      valid_NEE = inv_row$valid_NEE,
      valid_GPP = inv_row$valid_GPP,
      valid_RECO = inv_row$valid_RECO,

      group_NEE = inv_row$group_NEE,
      group_GPP = inv_row$group_GPP,
      group_RECO = inv_row$group_RECO,

      status_NEE = adj_row$NEE_status,
      status_GPP = adj_row$GPP_status,
      status_RECO = adj_row$RECO_status,

      R2_NEE = adj_row$R2_NEE,
      R2_GPP = adj_row$R2_GPP,
      R2_RECO = adj_row$R2_RECO,

      NEE_raw_toe = get_toe_A(NEE_raw),
      NEE_adj_toe = get_toe_A(NEE_adj),
      NEE_ma5_toe = calculate_ma_toe(NEE_adj, 5),
      NEE_ma8_toe = calculate_ma_toe(NEE_adj, 8),
      NEE_raw_slope = get_slope_A(NEE_raw),
      NEE_adj_slope = get_slope_A(NEE_adj),
      NEE_baseline_years = get_baseline_years(NEE_raw),

      GPP_raw_toe = get_toe_A(GPP_raw),
      GPP_adj_toe = get_toe_A(GPP_adj),
      GPP_ma5_toe = calculate_ma_toe(GPP_adj, 5),
      GPP_ma8_toe = calculate_ma_toe(GPP_adj, 8),
      GPP_raw_slope = get_slope_A(GPP_raw),
      GPP_adj_slope = get_slope_A(GPP_adj),
      GPP_baseline_years = get_baseline_years(GPP_raw),

      RECO_raw_toe = get_toe_A(RECO_raw),
      RECO_adj_toe = get_toe_A(RECO_adj),
      RECO_ma5_toe = calculate_ma_toe(RECO_adj, 5),
      RECO_ma8_toe = calculate_ma_toe(RECO_adj, 8),
      RECO_raw_slope = get_slope_A(RECO_raw),
      RECO_adj_slope = get_slope_A(RECO_adj),
      RECO_baseline_years = get_baseline_years(RECO_raw),

      stringsAsFactors = FALSE
    )
  )

  cat("Completed:", site_id, "\n")
}

write.csv(results, out_file, row.names = FALSE)

cat("\nDONE.\n")
cat("ToE results saved to:\n")
cat(out_file, "\n")
cat("Sites processed:", nrow(results), "\n")
