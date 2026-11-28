# Count records with no detectable circulation signal.

rm(list = ls())

root <- getwd()

meta_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")
toe_file  <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
out_dir   <- file.path(root, "DATA_OUTPUT")

meta <- read.csv(meta_file, stringsAsFactors = FALSE)
toe  <- read.csv(toe_file, stringsAsFactors = FALSE)

# Helpers

is_ABC <- function(x) {
  x %in% c("A", "B", "C", "A (>=25 yr)", "B (20-24 yr)", "C (15-19 yr)")
}

classify_ecosystem <- function(igbp) {
  ifelse(
    igbp %in% c("ENF", "DBF", "EBF", "DNF", "MF"),
    "Forest",
    ifelse(
      igbp == "GRA",
      "Grassland",
      ifelse(
        igbp == "CRO",
        "Cropland",
        ifelse(
          igbp == "WET",
          "Wetland",
          ifelse(
            igbp %in% c("OSH", "CSH", "SAV", "WSA"),
            "Shrubland/Savanna",
            "Other"
          )
        )
      )
    )
  )
}

meta$ecosystem <- classify_ecosystem(meta$igbp)

toe_meta <- merge(
  toe,
  meta[, c("site_id", "igbp", "ecosystem")],
  by = "site_id",
  all.x = TRUE
)

# Long table

long_rows <- data.frame()

for (eco in sort(unique(toe_meta$ecosystem))) {

  if (is.na(eco) || eco == "Other") next

  n_sites_ecosystem <- length(unique(toe_meta$site_id[toe_meta$ecosystem == eco]))

  for (var in c("NEE", "GPP", "RECO")) {

    group_col  <- paste0("group_", var)
    status_col <- paste0("status_", var)
    raw_col    <- paste0(var, "_raw_toe")
    adj_col    <- paste0(var, "_adj_toe")

    dat <- toe_meta[
      toe_meta$ecosystem == eco &
        is_ABC(toe_meta[[group_col]]),
    ]

    # Denominator: sites with valid filtered raw and adjusted ToE estimates
    # among adjusted + no_circulation_signal statuses.
    valid_dat <- dat[
      dat[[status_col]] %in% c("adjusted", "no_circulation_signal") &
        !is.na(dat[[raw_col]]) &
        !is.na(dat[[adj_col]]),
    ]

    no_signal_n <- sum(
      valid_dat[[status_col]] == "no_circulation_signal",
      na.rm = TRUE
    )

    denom <- nrow(valid_dat)

    percent <- ifelse(
      denom > 0,
      round(100 * no_signal_n / denom),
      NA
    )

    display <- ifelse(
      denom > 0,
      paste0(percent, "% (", no_signal_n, "/", denom, ")"),
      NA
    )

    long_rows <- rbind(
      long_rows,
      data.frame(
        ecosystem = eco,
        n_sites_total_ecosystem = n_sites_ecosystem,
        variable = var,
        no_signal_n = no_signal_n,
        denominator_valid_toe = denom,
        no_signal_percent = percent,
        display = display,
        stringsAsFactors = FALSE
      )
    )
  }
}

# Wide manuscript-style table

ecosystem_order <- c(
  "Forest",
  "Grassland",
  "Cropland",
  "Shrubland/Savanna",
  "Wetland"
)

wide_rows <- data.frame()

for (eco in ecosystem_order) {

  eco_dat <- long_rows[long_rows$ecosystem == eco, ]

  if (nrow(eco_dat) == 0) next

  n_sites <- unique(eco_dat$n_sites_total_ecosystem)[1]

  get_display <- function(v) {
    x <- eco_dat$display[eco_dat$variable == v]
    if (length(x) == 0) return(NA)
    x
  }

  wide_rows <- rbind(
    wide_rows,
    data.frame(
      Ecosystem = eco,
      n_sites = n_sites,
      NEE = get_display("NEE"),
      GPP = get_display("GPP"),
      RECO = get_display("RECO"),
      stringsAsFactors = FALSE
    )
  )
}

# Save

write.csv(
  long_rows,
  file.path(out_dir, "16_no_signal_ecosystem_long.csv"),
  row.names = FALSE
)

write.csv(
  wide_rows,
  file.path(out_dir, "16_no_signal_ecosystem_table.csv"),
  row.names = FALSE
)

cat("\nDONE.\n\n")

cat("Long table saved:\n")
cat(file.path(out_dir, "16_no_signal_ecosystem_long.csv"), "\n\n")

cat("Manuscript-style table saved:\n")
cat(file.path(out_dir, "16_no_signal_ecosystem_table.csv"), "\n\n")

cat("Manuscript-style table:\n")
print(wide_rows)
