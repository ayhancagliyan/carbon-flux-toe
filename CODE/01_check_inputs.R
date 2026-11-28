# Check annual flux files and site metadata.
# Count valid years and assign groups for each flux.
# Save the inventory and input flags.

rm(list = ls())

root <- getwd()

flux_dir <- file.path(root, "DATA_INPUT", "flux_sites")
metadata_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")
out_dir <- file.path(root, "DATA_OUTPUT")
log_dir <- file.path(root, "LOGS")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

assign_group <- function(n_valid) {
  if (is.na(n_valid)) return(NA_character_)
  if (n_valid >= 25) return("A")
  if (n_valid >= 20) return("B")
  if (n_valid >= 15) return("C")
  if (n_valid >= 12) return("D")
  return("Below")
}

standardize_year_col <- function(dat) {
  names(dat) <- trimws(names(dat))
  year_candidates <- c("YEAR", "Year", "year")
  year_col <- intersect(year_candidates, names(dat))
  if (length(year_col) == 0) return(dat)
  names(dat)[names(dat) == year_col[1]] <- "YEAR"
  dat
}

metadata <- read.csv(metadata_file, stringsAsFactors = FALSE)
flux_files <- list.files(flux_dir, pattern = "\\.csv$", full.names = TRUE)

inventory <- data.frame()
flags <- data.frame()

add_flag <- function(site_id, flag_type, message) {
  data.frame(
    site_id = site_id,
    flag_type = flag_type,
    message = message,
    stringsAsFactors = FALSE
  )
}

for (f in flux_files) {

  site_id <- tools::file_path_sans_ext(basename(f))

  dat <- tryCatch(
    read.csv(f, stringsAsFactors = FALSE),
    error = function(e) NULL
  )

  if (is.null(dat)) {
    flags <- rbind(flags, add_flag(site_id, "READ_ERROR", "CSV could not be read."))
    next
  }

  dat <- standardize_year_col(dat)

  required_cols <- c("YEAR", "NEE", "GPP", "RECO")
  missing_cols <- setdiff(required_cols, names(dat))

  if (length(missing_cols) > 0) {
    flags <- rbind(flags, add_flag(
      site_id,
      "MISSING_COLUMNS",
      paste("Missing columns:", paste(missing_cols, collapse = ", "))
    ))
  }

  if (!"YEAR" %in% names(dat)) {
    inventory <- rbind(inventory, data.frame(
      site_id = site_id,
      file_name = basename(f),
      n_rows = nrow(dat),
      first_year = NA,
      last_year = NA,
      calendar_span = NA,
      duplicate_years = NA,
      missing_years = NA,
      valid_NEE = if ("NEE" %in% names(dat)) sum(!is.na(dat$NEE)) else NA,
      valid_GPP = if ("GPP" %in% names(dat)) sum(!is.na(dat$GPP)) else NA,
      valid_RECO = if ("RECO" %in% names(dat)) sum(!is.na(dat$RECO)) else NA,
      group_NEE = NA,
      group_GPP = NA,
      group_RECO = NA,
      stringsAsFactors = FALSE
    ))
    next
  }

  dat$YEAR <- as.integer(dat$YEAR)
  dat <- dat[order(dat$YEAR), ]

  duplicate_years <- any(duplicated(dat$YEAR))
  if (duplicate_years) {
    flags <- rbind(flags, add_flag(site_id, "DUPLICATE_YEAR", "Duplicate years detected."))
  }

  full_year_seq <- seq(min(dat$YEAR, na.rm = TRUE), max(dat$YEAR, na.rm = TRUE))
  missing_year_values <- setdiff(full_year_seq, dat$YEAR)
  missing_years <- length(missing_year_values)

  if (missing_years > 0) {
    flags <- rbind(flags, add_flag(
      site_id,
      "MISSING_YEARS",
      paste("Missing years:", paste(missing_year_values, collapse = ", "))
    ))
  }

  valid_NEE <- if ("NEE" %in% names(dat)) sum(!is.na(dat$NEE)) else NA
  valid_GPP <- if ("GPP" %in% names(dat)) sum(!is.na(dat$GPP)) else NA
  valid_RECO <- if ("RECO" %in% names(dat)) sum(!is.na(dat$RECO)) else NA

  inventory <- rbind(inventory, data.frame(
    site_id = site_id,
    file_name = basename(f),
    n_rows = nrow(dat),
    first_year = min(dat$YEAR, na.rm = TRUE),
    last_year = max(dat$YEAR, na.rm = TRUE),
    calendar_span = max(dat$YEAR, na.rm = TRUE) - min(dat$YEAR, na.rm = TRUE) + 1,
    duplicate_years = duplicate_years,
    missing_years = missing_years,
    valid_NEE = valid_NEE,
    valid_GPP = valid_GPP,
    valid_RECO = valid_RECO,
    group_NEE = assign_group(valid_NEE),
    group_GPP = assign_group(valid_GPP),
    group_RECO = assign_group(valid_RECO),
    stringsAsFactors = FALSE
  ))
}

metadata_site_col <- intersect(c("site_id", "SITE_ID", "site", "SITE"), names(metadata))[1]

if (!is.na(metadata_site_col)) {
  metadata_sites <- metadata[[metadata_site_col]]
  flux_sites <- inventory$site_id

  missing_in_metadata <- setdiff(flux_sites, metadata_sites)
  missing_in_flux <- setdiff(metadata_sites, flux_sites)

  if (length(missing_in_metadata) > 0) {
    for (s in missing_in_metadata) {
      flags <- rbind(flags, add_flag(s, "MISSING_IN_METADATA", "Flux file exists but site is not in metadata."))
    }
  }

  if (length(missing_in_flux) > 0) {
    for (s in missing_in_flux) {
      flags <- rbind(flags, add_flag(s, "MISSING_FLUX_FILE", "Metadata site exists but flux CSV is missing."))
    }
  }
} else {
  flags <- rbind(flags, add_flag("ALL", "METADATA_SITE_COLUMN_NOT_FOUND",
                                 "Could not identify site_id column in site_metadata.csv."))
}

write.csv(inventory,
          file.path(out_dir, "01_inventory_summary.csv"),
          row.names = FALSE)

write.csv(flags,
          file.path(out_dir, "01_input_check_flags.csv"),
          row.names = FALSE)

log_text <- c(
  "01_check_inputs.R completed",
  paste("Date:", Sys.time()),
  paste("Flux files found:", length(flux_files)),
  paste("Flux files processed:", nrow(inventory)),
  paste("Total flags:", nrow(flags)),
  "",
  "Group counts by variable:",
  "",
  "NEE:",
  capture.output(print(table(inventory$group_NEE, useNA = "ifany"))),
  "",
  "GPP:",
  capture.output(print(table(inventory$group_GPP, useNA = "ifany"))),
  "",
  "RECO:",
  capture.output(print(table(inventory$group_RECO, useNA = "ifany")))
)

writeLines(log_text, file.path(log_dir, "01_check_inputs_log.txt"))

cat("\n01_check_inputs.R completed.\n")
cat("Flux files found:", length(flux_files), "\n")
cat("Flux files processed:", nrow(inventory), "\n")
cat("Flags:", nrow(flags), "\n")
cat("\nOutputs saved:\n")
cat(file.path(out_dir, "01_inventory_summary.csv"), "\n")
cat(file.path(out_dir, "01_input_check_flags.csv"), "\n")
cat(file.path(log_dir, "01_check_inputs_log.txt"), "\n")
