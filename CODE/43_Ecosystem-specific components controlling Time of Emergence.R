# Summarize ToE components by ecosystem.

rm(list = ls())

options(stringsAsFactors = FALSE)
options(scipen = 999)

# 0. PATHS

root <- getwd()

output_dir <- file.path(root, "DATA_OUTPUT")
metadata_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")

decomposition_candidates <- c(
  file.path(output_dir, "34_noise_signal_decomposition_site_level.csv"),
  file.path(output_dir, "34_noise_signal_decomposition_site_level(1).csv"),
  file.path(output_dir, "34_noise_signal_decomposition_site_level(2).csv")
)

existing_decomposition_files <- decomposition_candidates[
  file.exists(decomposition_candidates)
]

if (length(existing_decomposition_files) == 0L) {
  stop(
    paste0(
      "Script 34 decomposition file was not found.\nExpected one of:\n",
      paste(decomposition_candidates, collapse = "\n")
    )
  )
}

decomposition_file <- existing_decomposition_files[1]

if (!file.exists(metadata_file)) {
  stop("Metadata file was not found: ", metadata_file)
}

if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

site_output_file <- file.path(
  output_dir,
  "43_ecosystem_toe_components_site_level.csv"
)

all_methods_output_file <- file.path(
  output_dir,
  "43_ecosystem_toe_components_all_methods.csv"
)

table_s17_output_file <- file.path(
  output_dir,
  "43_table_S17_ecosystem_toe_components_raw.csv"
)

validation_output_file <- file.path(
  output_dir,
  "43_ecosystem_toe_components_validation.csv"
)

# 1. HELPERS

clean_character <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  x
}

to_logical <- function(x) {
  if (is.logical(x)) return(x)
  tolower(trimws(as.character(x))) %in% c(
    "true", "t", "1", "yes", "y"
  )
}

classify_ecosystem <- function(igbp) {
  igbp <- toupper(clean_character(igbp))

  out <- rep("Other/Unclassified", length(igbp))

  out[igbp %in% c("ENF", "DBF", "EBF", "DNF", "MF")] <- "Forest"
  out[igbp %in% c("GRA")] <- "Grassland"
  out[igbp %in% c("CRO")] <- "Cropland"
  out[igbp %in% c("WET")] <- "Wetland"
  out[igbp %in% c("OSH", "CSH", "SAV", "WSA")] <-
    "Shrubland/Savanna"

  out
}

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

safe_quantile <- function(x, probability) {
  x <- x[is.finite(x)]
  if (length(x) == 0L) return(NA_real_)
  as.numeric(
    quantile(
      x,
      probs = probability,
      names = FALSE,
      type = 7
    )
  )
}

round_numeric_columns <- function(data, digits = 3L) {
  numeric_columns <- vapply(data, is.numeric, logical(1))

  data[numeric_columns] <- lapply(
    data[numeric_columns],
    round,
    digits = digits
  )

  data
}

ecosystem_order <- c(
  "Cropland",
  "Forest",
  "Grassland",
  "Shrubland/Savanna",
  "Wetland",
  "Other/Unclassified"
)

variable_order <- c("NEE", "GPP", "RECO")
analysis_order <- c("Raw annual", "Adjusted annual")

# 2. READ INPUTS

cat("Reading decomposition file:\n", decomposition_file, "\n\n", sep = "")
cat("Reading metadata file:\n", metadata_file, "\n\n", sep = "")

decomposition <- read.csv(
  decomposition_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

metadata <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_decomposition_columns <- c(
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

missing_decomposition_columns <- setdiff(
  required_decomposition_columns,
  names(decomposition)
)

if (length(missing_decomposition_columns) > 0L) {
  stop(
    "Missing columns in decomposition file: ",
    paste(missing_decomposition_columns, collapse = ", ")
  )
}

required_metadata_columns <- c("site_id", "igbp")

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  names(metadata)
)

if (length(missing_metadata_columns) > 0L) {
  stop(
    "Missing columns in metadata file: ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

decomposition$site_id <- clean_character(decomposition$site_id)
decomposition$variable <- toupper(clean_character(decomposition$variable))
decomposition$group <- toupper(clean_character(decomposition$group))
decomposition$analysis_pool <- clean_character(
  decomposition$analysis_pool
)
decomposition$paired_after_final_filter <- to_logical(
  decomposition$paired_after_final_filter
)

metadata$site_id <- clean_character(metadata$site_id)
metadata$igbp <- toupper(clean_character(metadata$igbp))
metadata$ecosystem <- classify_ecosystem(metadata$igbp)

if (anyDuplicated(metadata$site_id)) {
  duplicated_sites <- unique(
    metadata$site_id[duplicated(metadata$site_id)]
  )

  stop(
    "Duplicated site_id values in metadata: ",
    paste(duplicated_sites, collapse = ", ")
  )
}

# 3. SELECT PRIMARY A-C FINAL-PAIRED RECORDS

primary_data <- decomposition[
  decomposition$variable %in% variable_order &
    decomposition$group %in% c("A", "B", "C") &
    decomposition$analysis_pool == "Primary_A-C" &
    decomposition$paired_after_final_filter,
  ,
  drop = FALSE
]

if (nrow(primary_data) == 0L) {
  stop("No Primary A-C final-paired rows were found.")
}

if (anyDuplicated(primary_data[, c("site_id", "variable")])) {
  stop("Duplicated site-variable records were found in Primary A-C data.")
}

# 4. JOIN ECOSYSTEM METADATA

site_data <- merge(
  primary_data,
  metadata[, c("site_id", "igbp", "ecosystem")],
  by = "site_id",
  all.x = TRUE,
  sort = FALSE
)

missing_metadata_n <- sum(is.na(site_data$ecosystem))

if (missing_metadata_n > 0L) {
  warning(
    missing_metadata_n,
    " site-variable rows have no ecosystem metadata."
  )
}

# Keep a clear diagnostic flag instead of silently dropping unknown classes.
site_data$ecosystem[is.na(site_data$ecosystem)] <-
  "Other/Unclassified"

# 5. BUILD RAW AND ADJUSTED LONG-FORM COMPONENT DATA

raw_data <- data.frame(
  site_id = site_data$site_id,
  variable = site_data$variable,
  group = site_data$group,
  igbp = site_data$igbp,
  ecosystem = site_data$ecosystem,
  analysis = "Raw annual",
  trend_magnitude = site_data$raw_slope_magnitude,
  background_variability = site_data$raw_noise,
  toe_years = site_data$filtered_raw_toe,
  stringsAsFactors = FALSE
)

adjusted_data <- data.frame(
  site_id = site_data$site_id,
  variable = site_data$variable,
  group = site_data$group,
  igbp = site_data$igbp,
  ecosystem = site_data$ecosystem,
  analysis = "Adjusted annual",
  trend_magnitude = site_data$adjusted_slope_magnitude,
  background_variability = site_data$adjusted_noise,
  toe_years = site_data$filtered_adjusted_toe,
  stringsAsFactors = FALSE
)

component_data <- rbind(raw_data, adjusted_data)

component_data$valid_component_row <- (
  is.finite(component_data$trend_magnitude) &
    component_data$trend_magnitude > 0 &
    is.finite(component_data$background_variability) &
    component_data$background_variability >= 0 &
    is.finite(component_data$toe_years) &
    component_data$toe_years > 0 &
    component_data$toe_years <= 150
)

component_data <- component_data[
  component_data$valid_component_row,
  ,
  drop = FALSE
]

component_data$toe_identity_residual <- (
  component_data$toe_years -
    (
      2 * component_data$background_variability /
        component_data$trend_magnitude
    )
)

# 6. SUMMARIZE COMPONENTS BY ECOSYSTEM, FLUX, AND ANALYSIS

summary_rows <- list()
summary_counter <- 1L

for (analysis_name in analysis_order) {
  for (ecosystem_name in ecosystem_order) {
    for (flux_name in variable_order) {

      current <- component_data[
        component_data$analysis == analysis_name &
          component_data$ecosystem == ecosystem_name &
          component_data$variable == flux_name,
        ,
        drop = FALSE
      ]

      if (nrow(current) == 0L) next

      summary_rows[[summary_counter]] <- data.frame(
        analysis = analysis_name,
        ecosystem = ecosystem_name,
        flux = flux_name,
        n = nrow(current),

        median_trend_magnitude = safe_median(
          current$trend_magnitude
        ),
        trend_Q25 = safe_quantile(
          current$trend_magnitude,
          0.25
        ),
        trend_Q75 = safe_quantile(
          current$trend_magnitude,
          0.75
        ),

        median_background_variability = safe_median(
          current$background_variability
        ),
        variability_Q25 = safe_quantile(
          current$background_variability,
          0.25
        ),
        variability_Q75 = safe_quantile(
          current$background_variability,
          0.75
        ),

        median_toe_years = safe_median(
          current$toe_years
        ),
        toe_Q25_years = safe_quantile(
          current$toe_years,
          0.25
        ),
        toe_Q75_years = safe_quantile(
          current$toe_years,
          0.75
        ),

        mean_trend_magnitude = safe_mean(
          current$trend_magnitude
        ),
        mean_background_variability = safe_mean(
          current$background_variability
        ),
        mean_toe_years = safe_mean(
          current$toe_years
        ),

        stringsAsFactors = FALSE
      )

      summary_counter <- summary_counter + 1L
    }
  }
}

summary_results <- do.call(rbind, summary_rows)

if (is.null(summary_results) || nrow(summary_results) == 0L) {
  stop("No ecosystem-component summaries were produced.")
}

# Rank background variability within each flux and analysis.
summary_results$variability_rank_within_flux <- NA_integer_
summary_results$highest_variability_within_flux <- FALSE

for (analysis_name in analysis_order) {
  for (flux_name in variable_order) {

    row_ids <- which(
      summary_results$analysis == analysis_name &
        summary_results$flux == flux_name &
        summary_results$ecosystem != "Other/Unclassified"
    )

    if (length(row_ids) == 0L) next

    values <- summary_results$median_background_variability[row_ids]

    ranks <- rank(
      -values,
      ties.method = "min",
      na.last = "keep"
    )

    summary_results$variability_rank_within_flux[row_ids] <-
      as.integer(ranks)

    summary_results$highest_variability_within_flux[row_ids] <-
      ranks == 1
  }
}

# 7. PAPER-READY TABLE S17: RAW ANNUAL COMPONENTS

table_s17 <- summary_results[
  summary_results$analysis == "Raw annual" &
    summary_results$ecosystem != "Other/Unclassified",
  c(
    "ecosystem",
    "flux",
    "n",
    "median_trend_magnitude",
    "median_background_variability",
    "median_toe_years",
    "variability_rank_within_flux",
    "highest_variability_within_flux"
  ),
  drop = FALSE
]

table_s17$ecosystem <- factor(
  table_s17$ecosystem,
  levels = ecosystem_order
)

table_s17$flux <- factor(
  table_s17$flux,
  levels = variable_order
)

table_s17 <- table_s17[
  order(table_s17$ecosystem, table_s17$flux),
  ,
  drop = FALSE
]

table_s17$ecosystem <- as.character(table_s17$ecosystem)
table_s17$flux <- as.character(table_s17$flux)

# 8. VALIDATION

validation_rows <- list()
validation_counter <- 1L

for (analysis_name in analysis_order) {
  for (flux_name in variable_order) {

    current <- component_data[
      component_data$analysis == analysis_name &
        component_data$variable == flux_name,
      ,
      drop = FALSE
    ]

    summarized_n <- sum(
      summary_results$n[
        summary_results$analysis == analysis_name &
          summary_results$flux == flux_name
      ],
      na.rm = TRUE
    )

    validation_rows[[validation_counter]] <- data.frame(
      analysis = analysis_name,
      flux = flux_name,
      site_variable_n = nrow(current),
      summarized_n = summarized_n,
      count_status = ifelse(
        nrow(current) == summarized_n,
        "PASS",
        "FAIL"
      ),
      missing_ecosystem_n = sum(
        current$ecosystem == "Other/Unclassified"
      ),
      maximum_abs_site_level_toe_identity_residual = ifelse(
        nrow(current) == 0L,
        NA_real_,
        max(
          abs(current$toe_identity_residual),
          na.rm = TRUE
        )
      ),
      stringsAsFactors = FALSE
    )

    validation_counter <- validation_counter + 1L
  }
}

validation_results <- do.call(rbind, validation_rows)

if (any(validation_results$count_status != "PASS")) {
  stop("At least one ecosystem summary count validation failed.")
}

# 9. ROUND AND WRITE OUTPUTS

component_data_to_write <- round_numeric_columns(
  component_data,
  digits = 6L
)

summary_results_to_write <- round_numeric_columns(
  summary_results,
  digits = 3L
)

table_s17_to_write <- round_numeric_columns(
  table_s17,
  digits = 3L
)

validation_results_to_write <- round_numeric_columns(
  validation_results,
  digits = 8L
)

write.csv(
  component_data_to_write,
  site_output_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  summary_results_to_write,
  all_methods_output_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  table_s17_to_write,
  table_s17_output_file,
  row.names = FALSE,
  na = ""
)

write.csv(
  validation_results_to_write,
  validation_output_file,
  row.names = FALSE,
  na = ""
)

# 10. CONSOLE OUTPUT

cat("\n============================================================\n")
cat("SCRIPT 43 COMPLETED SUCCESSFULLY\n")
cat("============================================================\n\n")

cat("Primary A-C final-paired rows joined to metadata:\n")
print(
  aggregate(
    site_id ~ analysis + variable,
    data = component_data,
    FUN = length
  ),
  row.names = FALSE
)

cat("\nTABLE S17 — RAW ANNUAL ECOSYSTEM COMPONENTS:\n\n")
print(table_s17_to_write, row.names = FALSE)

cat("\nGPP BACKGROUND-VARIABILITY RANKING:\n\n")
print(
  table_s17_to_write[
    table_s17_to_write$flux == "GPP",
    c(
      "ecosystem",
      "n",
      "median_trend_magnitude",
      "median_background_variability",
      "median_toe_years",
      "variability_rank_within_flux",
      "highest_variability_within_flux"
    ),
    drop = FALSE
  ],
  row.names = FALSE
)

cat("\nValidation checks:\n\n")
print(validation_results_to_write, row.names = FALSE)

cat("\nOutputs saved to:\n")
cat(" - ", site_output_file, "\n", sep = "")
cat(" - ", all_methods_output_file, "\n", sep = "")
cat(" - ", table_s17_output_file, "\n", sep = "")
cat(" - ", validation_output_file, "\n", sep = "")

cat("\nImportant interpretation note:\n")
cat(
  "Table S17 uses exactly the Primary A-C site-variable records that passed ",
  "the final paired ToE filter. Therefore, its ecosystem medians may differ ",
  "from the broader trend-only Table S13, which was calculated independently ",
  "of ToE filtering.\n",
  sep = ""
)
