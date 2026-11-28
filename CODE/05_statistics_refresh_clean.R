# Summarize Groups A-C.
# Network summaries use valid pairs from adjusted and no-signal sites.
# Delta ToE uses adjusted sites with valid pairs only.
# Keep unchanged sites in the decrease percentage, but not in the binomial test.

rm(list = ls())

root <- getwd()

toe_file <- file.path(
  root,
  "DATA_OUTPUT",
  "04_toe_results_filtered.csv"
)

out_dir <- file.path(root, "DATA_OUTPUT")

toe <- read.csv(toe_file, stringsAsFactors = FALSE)

is_ABC <- function(x) {
  x %in% c(
    "A", "B", "C",
    "A (>=25 yr)",
    "B (20-24 yr)",
    "C (15-19 yr)"
  )
}

# Primary statistics

primary <- data.frame()
network_medians <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  group_col  <- paste0("group_", var)
  status_col <- paste0("status_", var)
  raw_col    <- paste0(var, "_raw_toe")
  adj_col    <- paste0(var, "_adj_toe")

  dat <- toe[
    is_ABC(toe[[group_col]]),
  ]

  # Include adjusted and no-signal sites with valid pairs.
  network_dat <- dat[
    dat[[status_col]] %in% c("adjusted", "no_circulation_signal") &
      !is.na(dat[[raw_col]]) &
      !is.na(dat[[adj_col]]),
  ]

  # Use adjusted sites with valid pairs only.
  adjusted_dat <- dat[
    dat[[status_col]] == "adjusted" &
      !is.na(dat[[raw_col]]) &
      !is.na(dat[[adj_col]]),
  ]

  delta <- adjusted_dat[[adj_col]] - adjusted_dat[[raw_col]]

  adjusted_n <- length(delta)

  decrease_n <- sum(delta < 0, na.rm = TRUE)
  increase_n <- sum(delta > 0, na.rm = TRUE)
  no_change_n <- sum(delta == 0, na.rm = TRUE)

  decrease_fraction <- ifelse(
    adjusted_n > 0,
    decrease_n / adjusted_n,
    NA_real_
  )

  binom_p <- NA_real_

  if ((decrease_n + increase_n) > 0) {
    binom_p <- binom.test(
      x = decrease_n,
      n = decrease_n + increase_n,
      p = 0.5,
      alternative = "two.sided"
    )$p.value
  }

  primary <- rbind(
    primary,
    data.frame(
      variable = var,
      groups_included = "A+B+C",
      network_n = nrow(network_dat),
      network_raw_median = round(median(network_dat[[raw_col]], na.rm = TRUE), 3),
      network_raw_mean = round(mean(network_dat[[raw_col]], na.rm = TRUE), 6),
      network_adj_median = round(median(network_dat[[adj_col]], na.rm = TRUE), 3),
      network_adj_mean = round(mean(network_dat[[adj_col]], na.rm = TRUE), 6),
      adjusted_n = adjusted_n,
      delta_median = ifelse(adjusted_n > 0, round(median(delta, na.rm = TRUE), 3), NA),
      delta_mean = ifelse(adjusted_n > 0, round(mean(delta, na.rm = TRUE), 6), NA),
      delta_iqr = ifelse(adjusted_n > 0, round(IQR(delta, na.rm = TRUE), 3), NA),
      decrease_n = decrease_n,
      increase_n = increase_n,
      no_change_n = no_change_n,
      decrease_fraction = round(decrease_fraction, 6),
      decrease_percent = round(100 * decrease_fraction, 1),
      binomial_p = binom_p,
      stringsAsFactors = FALSE
    )
  )

  network_medians <- rbind(
    network_medians,
    data.frame(
      variable = var,
      groups_included = "A+B+C",
      network_n = nrow(network_dat),
      network_raw_median = round(median(network_dat[[raw_col]], na.rm = TRUE), 3),
      network_raw_mean = round(mean(network_dat[[raw_col]], na.rm = TRUE), 6),
      network_adj_median = round(median(network_dat[[adj_col]], na.rm = TRUE), 3),
      network_adj_mean = round(mean(network_dat[[adj_col]], na.rm = TRUE), 6),
      stringsAsFactors = FALSE
    )
  )
}

# Save refreshed outputs

write.csv(
  primary,
  file.path(out_dir, "05_statistics_primary_REFRESH.csv"),
  row.names = FALSE
)

write.csv(
  network_medians,
  file.path(out_dir, "05_statistics_network_medians_REFRESH.csv"),
  row.names = FALSE
)

cat("\nDONE.\n\n")

cat("Primary refreshed statistics:\n")
print(primary)

cat("\nNetwork medians refreshed:\n")
print(network_medians)

cat("\nSaved:\n")
cat(file.path(out_dir, "05_statistics_primary_REFRESH.csv"), "\n")
cat(file.path(out_dir, "05_statistics_network_medians_REFRESH.csv"), "\n")
