# Compare record-length groups.

rm(list = ls())

options(
  stringsAsFactors = FALSE,
  scipen = 999
)

cat("\n")
cat("============================================================\n")
cat("SCRIPT 33\n")
cat("Record-length sensitivity analyses\n")
cat("Generating Supplementary Tables S10 and S11\n")
cat("============================================================\n\n")


# 1. File paths

root <- getwd()

data_output_dir <- file.path(
  root,
  "DATA_OUTPUT"
)

input_file <- file.path(
  data_output_dir,
  "04_toe_results_filtered.csv"
)

table_s10_file <- file.path(
  data_output_dir,
  "33_Table_S10_record_length_robustness.csv"
)

table_s11_file <- file.path(
  data_output_dir,
  "33_Table_S11_Group_D_sensitivity.csv"
)

validation_file <- file.path(
  data_output_dir,
  "33_record_length_sensitivity_validation.csv"
)


# 2. Check input and output locations

if (!dir.exists(data_output_dir)) {
  stop(
    paste0(
      "DATA_OUTPUT directory does not exist:\n",
      data_output_dir
    )
  )
}

if (!file.exists(input_file)) {
  stop(
    paste0(
      "Required input file was not found:\n",
      input_file
    )
  )
}

cat("Input file:\n")
cat(input_file, "\n\n")


# 3. Read final filtered ToE data

toe <- read.csv(
  input_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

cat("Rows read:", nrow(toe), "\n")
cat("Columns read:", ncol(toe), "\n\n")


# 4. Validate required columns

fluxes <- c(
  "NEE",
  "GPP",
  "RECO"
)

required_columns <- c(
  "site_id",
  unlist(
    lapply(
      fluxes,
      function(flux) {
        c(
          paste0("group_", flux),
          paste0("status_", flux),
          paste0(flux, "_raw_toe"),
          paste0(flux, "_adj_toe"),
          paste0(flux, "_ma5_toe"),
          paste0(flux, "_ma8_toe")
        )
      }
    )
  )
)

missing_columns <- setdiff(
  required_columns,
  names(toe)
)

if (length(missing_columns) > 0) {
  stop(
    paste0(
      "The input file is missing required columns:\n",
      paste(missing_columns, collapse = "\n")
    )
  )
}

if (anyDuplicated(toe$site_id) > 0) {
  duplicate_sites <- unique(
    toe$site_id[duplicated(toe$site_id)]
  )

  stop(
    paste0(
      "Duplicate site_id values were found:\n",
      paste(duplicate_sites, collapse = ", ")
    )
  )
}

cat("Required-column check: PASSED\n")
cat("Duplicate-site check: PASSED\n\n")


# 5. Standardize group and status labels

for (flux in fluxes) {

  group_col <- paste0("group_", flux)
  status_col <- paste0("status_", flux)

  toe[[group_col]] <- toupper(
    trimws(
      as.character(toe[[group_col]])
    )
  )

  toe[[status_col]] <- tolower(
    trimws(
      as.character(toe[[status_col]])
    )
  )

  toe[[group_col]][toe[[group_col]] == ""] <- NA_character_
  toe[[status_col]][toe[[status_col]] == ""] <- NA_character_
}


# 6. Helper functions

safe_median <- function(x) {

  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  median(x)
}


safe_mean <- function(x) {

  x <- x[is.finite(x)]

  if (length(x) == 0) {
    return(NA_real_)
  }

  mean(x)
}


safe_binomial_p <- function(decrease_n, increase_n) {

  directional_n <- decrease_n + increase_n

  if (directional_n == 0) {
    return(NA_real_)
  }

  binom.test(
    x = decrease_n,
    n = directional_n,
    p = 0.5,
    alternative = "two.sided"
  )$p.value
}


# Numerical tolerance used only to classify direction.
#
# In practice, no-circulation sites have identical raw and adjusted values,
# but they are already excluded from Table S10 by status == "adjusted".
# The tolerance prevents extremely small floating-point differences from being
# classified as real increases or decreases.

direction_tolerance <- 1e-10


classify_delta <- function(delta, tolerance = direction_tolerance) {

  ifelse(
    delta < -tolerance,
    "Decreased",
    ifelse(
      delta > tolerance,
      "Increased",
      "No change"
    )
  )
}


# 7. Validate final paired filtering
#
# Under the final paired-filtering rule, raw and adjusted annual ToE values
# should have identical missingness for each flux.

validation_results <- data.frame()

for (flux in fluxes) {

  raw_col <- paste0(flux, "_raw_toe")
  adj_col <- paste0(flux, "_adj_toe")
  ma5_col <- paste0(flux, "_ma5_toe")
  ma8_col <- paste0(flux, "_ma8_toe")
  group_col <- paste0("group_", flux)
  status_col <- paste0("status_", flux)

  raw_valid <- !is.na(toe[[raw_col]])
  adj_valid <- !is.na(toe[[adj_col]])

  mismatch <- xor(
    raw_valid,
    adj_valid
  )

  validation_results <- rbind(
    validation_results,
    data.frame(
      Flux = flux,
      Total_rows = nrow(toe),
      Raw_valid_n = sum(raw_valid),
      Adjusted_valid_n = sum(adj_valid),
      Paired_valid_n = sum(raw_valid & adj_valid),
      Raw_adjusted_missingness_mismatch_n = sum(mismatch),
      MA5_valid_n = sum(!is.na(toe[[ma5_col]])),
      MA8_valid_n = sum(!is.na(toe[[ma8_col]])),
      Adjusted_status_n = sum(
        toe[[status_col]] == "adjusted",
        na.rm = TRUE
      ),
      No_circulation_signal_status_n = sum(
        toe[[status_col]] == "no_circulation_signal",
        na.rm = TRUE
      ),
      Group_A_n = sum(
        toe[[group_col]] == "A",
        na.rm = TRUE
      ),
      Group_B_n = sum(
        toe[[group_col]] == "B",
        na.rm = TRUE
      ),
      Group_C_n = sum(
        toe[[group_col]] == "C",
        na.rm = TRUE
      ),
      Group_D_n = sum(
        toe[[group_col]] == "D",
        na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  )

  if (sum(mismatch) > 0) {

    mismatch_sites <- toe$site_id[mismatch]

    stop(
      paste0(
        "Paired-filtering validation failed for ",
        flux,
        ". Raw and adjusted ToE missingness differs for ",
        sum(mismatch),
        " site(s):\n",
        paste(mismatch_sites, collapse = ", ")
      )
    )
  }
}

write.csv(
  validation_results,
  validation_file,
  row.names = FALSE,
  na = ""
)

cat("Final paired-filtering validation: PASSED\n")
cat("Validation summary saved to:\n")
cat(validation_file, "\n\n")


# PART A: TABLE S10
# Record-length robustness of dynamical-adjustment effects


# 8. Define progressively broader record-length subsets

record_subsets <- list(
  "A" = c("A"),
  "A+B" = c("A", "B"),
  "A+B+C" = c("A", "B", "C")
)


# 9. Function for one Table S10 row

calculate_s10_row <- function(
    data,
    flux,
    record_set_name,
    included_groups
) {

  group_col <- paste0("group_", flux)
  status_col <- paste0("status_", flux)
  raw_col <- paste0(flux, "_raw_toe")
  adj_col <- paste0(flux, "_adj_toe")

  keep <- (
    !is.na(data[[group_col]]) &
      data[[group_col]] %in% included_groups &
      !is.na(data[[status_col]]) &
      data[[status_col]] == "adjusted" &
      is.finite(data[[raw_col]]) &
      is.finite(data[[adj_col]])
  )

  dat <- data[keep, , drop = FALSE]

  if (nrow(dat) == 0) {

    return(
      data.frame(
        Record_set = record_set_name,
        Flux = flux,
        Adjusted_sites_n = 0L,
        Median_delta_ToE_years = NA_real_,
        Mean_delta_ToE_years = NA_real_,
        Decreased_n = 0L,
        Increased_n = 0L,
        No_change_n = 0L,
        Earlier_ToE_percent = NA_real_,
        Directional_sites_n = 0L,
        Exact_binomial_p_value = NA_real_,
        stringsAsFactors = FALSE
      )
    )
  }

  delta <- dat[[adj_col]] - dat[[raw_col]]

  direction <- classify_delta(delta)

  decrease_n <- sum(direction == "Decreased")
  increase_n <- sum(direction == "Increased")
  no_change_n <- sum(direction == "No change")

  adjusted_n <- length(delta)

  earlier_percent <- 100 * decrease_n / adjusted_n

  binomial_p <- safe_binomial_p(
    decrease_n = decrease_n,
    increase_n = increase_n
  )

  data.frame(
    Record_set = record_set_name,
    Flux = flux,
    Adjusted_sites_n = adjusted_n,
    Median_delta_ToE_years = safe_median(delta),
    Mean_delta_ToE_years = safe_mean(delta),
    Decreased_n = decrease_n,
    Increased_n = increase_n,
    No_change_n = no_change_n,
    Earlier_ToE_percent = earlier_percent,
    Directional_sites_n = decrease_n + increase_n,
    Exact_binomial_p_value = binomial_p,
    stringsAsFactors = FALSE
  )
}


# 10. Generate Table S10

table_s10 <- data.frame()

for (record_set_name in names(record_subsets)) {

  included_groups <- record_subsets[[record_set_name]]

  for (flux in fluxes) {

    row_result <- calculate_s10_row(
      data = toe,
      flux = flux,
      record_set_name = record_set_name,
      included_groups = included_groups
    )

    table_s10 <- rbind(
      table_s10,
      row_result
    )
  }
}


# 11. Check Table S10 internal consistency

s10_count_check <- (
  table_s10$Adjusted_sites_n ==
    table_s10$Decreased_n +
    table_s10$Increased_n +
    table_s10$No_change_n
)

if (!all(s10_count_check)) {

  bad_rows <- which(!s10_count_check)

  stop(
    paste0(
      "Table S10 count validation failed for row(s): ",
      paste(bad_rows, collapse = ", ")
    )
  )
}

cat("Table S10 count validation: PASSED\n")


# 12. Round Table S10 display values
#
# The source calculations above retain full precision.
# Values are rounded only in the exported publication table.

table_s10_export <- table_s10

table_s10_export$Median_delta_ToE_years <- round(
  table_s10_export$Median_delta_ToE_years,
  3
)

table_s10_export$Mean_delta_ToE_years <- round(
  table_s10_export$Mean_delta_ToE_years,
  3
)

table_s10_export$Earlier_ToE_percent <- round(
  table_s10_export$Earlier_ToE_percent,
  1
)

table_s10_export$Exact_binomial_p_value <- signif(
  table_s10_export$Exact_binomial_p_value,
  4
)


# 13. Export Table S10

write.csv(
  table_s10_export,
  table_s10_file,
  row.names = FALSE,
  na = ""
)

cat("Table S10 saved to:\n")
cat(table_s10_file, "\n\n")


# PART B: TABLE S11
# Sensitivity to inclusion of Group D sites


# 14. Define datasets and ToE methods

group_selections <- list(
  "Groups A-C" = c("A", "B", "C"),
  "Groups A-D" = c("A", "B", "C", "D")
)

toe_methods <- c(
  "Raw" = "raw_toe",
  "Adjusted" = "adj_toe",
  "MA-5" = "ma5_toe",
  "MA-8" = "ma8_toe"
)


# 15. Function to summarize one flux, method, and group selection

summarize_toe_distribution <- function(
    data,
    flux,
    method_suffix,
    included_groups
) {

  group_col <- paste0("group_", flux)
  toe_col <- paste0(flux, "_", method_suffix)

  keep <- (
    !is.na(data[[group_col]]) &
      data[[group_col]] %in% included_groups &
      is.finite(data[[toe_col]])
  )

  values <- data[[toe_col]][keep]

  data.frame(
    n = length(values),
    median = safe_median(values),
    stringsAsFactors = FALSE
  )
}


# 16. Generate Table S11

table_s11 <- data.frame()

for (flux in fluxes) {

  for (method_name in names(toe_methods)) {

    method_suffix <- toe_methods[[method_name]]

    abc_summary <- summarize_toe_distribution(
      data = toe,
      flux = flux,
      method_suffix = method_suffix,
      included_groups = group_selections[["Groups A-C"]]
    )

    abcd_summary <- summarize_toe_distribution(
      data = toe,
      flux = flux,
      method_suffix = method_suffix,
      included_groups = group_selections[["Groups A-D"]]
    )

    difference <- (
      abcd_summary$median -
        abc_summary$median
    )

    table_s11 <- rbind(
      table_s11,
      data.frame(
        Flux = flux,
        Analysis = method_name,
        Groups_A_C_n = abc_summary$n,
        Groups_A_C_median_ToE_years = abc_summary$median,
        Groups_A_D_n = abcd_summary$n,
        Groups_A_D_median_ToE_years = abcd_summary$median,
        Median_difference_A_D_minus_A_C_years = difference,
        stringsAsFactors = FALSE
      )
    )
  }
}


# 17. Validate Table S11 sample sizes

if (any(table_s11$Groups_A_D_n < table_s11$Groups_A_C_n)) {

  bad_rows <- which(
    table_s11$Groups_A_D_n <
      table_s11$Groups_A_C_n
  )

  stop(
    paste0(
      "Table S11 validation failed. Groups A-D n is smaller than ",
      "Groups A-C n for row(s): ",
      paste(bad_rows, collapse = ", ")
    )
  )
}

cat("Table S11 sample-size validation: PASSED\n")


# Check that raw and adjusted n are paired within each flux.

for (flux in fluxes) {

  flux_rows <- table_s11[
    table_s11$Flux == flux,
    ,
    drop = FALSE
  ]

  raw_row <- flux_rows[
    flux_rows$Analysis == "Raw",
    ,
    drop = FALSE
  ]

  adj_row <- flux_rows[
    flux_rows$Analysis == "Adjusted",
    ,
    drop = FALSE
  ]

  if (
    raw_row$Groups_A_C_n != adj_row$Groups_A_C_n ||
    raw_row$Groups_A_D_n != adj_row$Groups_A_D_n
  ) {

    stop(
      paste0(
        "Table S11 raw/adjusted sample-size pairing failed for ",
        flux,
        "."
      )
    )
  }
}

cat("Table S11 raw/adjusted pairing validation: PASSED\n")


# 18. Round Table S11 display values

table_s11_export <- table_s11

table_s11_export$Groups_A_C_median_ToE_years <- round(
  table_s11_export$Groups_A_C_median_ToE_years,
  2
)

table_s11_export$Groups_A_D_median_ToE_years <- round(
  table_s11_export$Groups_A_D_median_ToE_years,
  2
)

table_s11_export$Median_difference_A_D_minus_A_C_years <- round(
  table_s11_export$Median_difference_A_D_minus_A_C_years,
  2
)


# 19. Export Table S11

write.csv(
  table_s11_export,
  table_s11_file,
  row.names = FALSE,
  na = ""
)

cat("Table S11 saved to:\n")
cat(table_s11_file, "\n\n")


# 20. Print final tables to console

cat("============================================================\n")
cat("TABLE S10\n")
cat("============================================================\n\n")

print(
  table_s10_export,
  row.names = FALSE
)

cat("\n")
cat("============================================================\n")
cat("TABLE S11\n")
cat("============================================================\n\n")

print(
  table_s11_export,
  row.names = FALSE
)


# 21. Final summary

cat("\n")
cat("============================================================\n")
cat("SCRIPT 33 COMPLETED SUCCESSFULLY\n")
cat("============================================================\n\n")

cat("Files created:\n")
cat("1. ", table_s10_file, "\n", sep = "")
cat("2. ", table_s11_file, "\n", sep = "")
cat("3. ", validation_file, "\n", sep = "")

cat("\n")
cat("Important interpretation:\n")
cat("- Table S10 n = sites with status == 'adjusted' and valid paired ToE.\n")
cat("- Table S11 n = all sites with a valid ToE for the relevant method.\n")
cat("- Negative Delta ToE means earlier emergence after adjustment.\n")
cat("- No sample size was hard-coded.\n")
cat("\n")
