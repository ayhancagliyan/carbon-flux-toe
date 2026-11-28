# Test alternative upper ToE thresholds.

rm(list = ls())

root <- getwd()

raw_file <- file.path(
  root,
  "DATA_OUTPUT",
  "03_toe_results_unfiltered.csv"
)

meta_file <- file.path(
  root,
  "DATA_INPUT",
  "site_metadata.csv"
)

out_file <- file.path(
  root,
  "DATA_OUTPUT",
  "19_threshold_sensitivity_summary.csv"
)

results_raw <- read.csv(
  raw_file,
  stringsAsFactors = FALSE
)

meta <- read.csv(
  meta_file,
  stringsAsFactors = FALSE
)

is_ABC <- function(x) {
  x %in% c(
    "A", "B", "C",
    "A (>=25 yr)",
    "B (20-24 yr)",
    "C (15-19 yr)"
  )
}

# Merge metadata if group columns are not already complete

needed_meta_cols <- c(
  "site_id",
  "group_NEE",
  "group_GPP",
  "group_RECO"
)

meta_small <- meta[, needed_meta_cols]

for (col in c("group_NEE", "group_GPP", "group_RECO")) {
  if (col %in% names(results_raw)) {
    results_raw[[paste0(col, "_results")]] <- results_raw[[col]]
    results_raw[[col]] <- NULL
  }
}

results_raw <- merge(
  results_raw,
  meta_small,
  by = "site_id",
  all.x = TRUE
)

# Helper: apply threshold filtering

apply_threshold <- function(df, threshold) {

  out <- df

  if (!is.finite(threshold)) {
    return(out)
  }

  for (var in c("NEE", "GPP", "RECO")) {

    raw_col <- paste0(var, "_raw_toe")
    adj_col <- paste0(var, "_adj_toe")

    bad_pair <- (
      (!is.na(out[[raw_col]]) & out[[raw_col]] > threshold) |
        (!is.na(out[[adj_col]]) & out[[adj_col]] > threshold)
    )

    out[[raw_col]][bad_pair] <- NA
    out[[adj_col]][bad_pair] <- NA
  }

  out
}

# Helper: summarize threshold results

summarize_threshold <- function(df, threshold_label) {

  out <- data.frame()

  for (var in c("NEE", "GPP", "RECO")) {

    group_col  <- paste0("group_", var)
    status_col <- paste0("status_", var)
    raw_col    <- paste0(var, "_raw_toe")
    adj_col    <- paste0(var, "_adj_toe")

    dat <- df[
      is_ABC(df[[group_col]]),
    ]

    network_dat <- dat[
      dat[[status_col]] %in% c("adjusted", "no_circulation_signal") &
        !is.na(dat[[raw_col]]) &
        !is.na(dat[[adj_col]]),
    ]

    adjusted_dat <- dat[
      dat[[status_col]] == "adjusted" &
        !is.na(dat[[raw_col]]) &
        !is.na(dat[[adj_col]]),
    ]

    delta <- adjusted_dat[[adj_col]] - adjusted_dat[[raw_col]]

    decrease_n <- sum(delta < 0, na.rm = TRUE)
    increase_n <- sum(delta > 0, na.rm = TRUE)
    no_change_n <- sum(delta == 0, na.rm = TRUE)

    binom_p <- NA_real_

    if ((decrease_n + increase_n) > 0) {
      binom_p <- binom.test(
        x = decrease_n,
        n = decrease_n + increase_n,
        p = 0.5,
        alternative = "two.sided"
      )$p.value
    }

    out <- rbind(
      out,
      data.frame(
        threshold = threshold_label,
        variable = var,
        network_n = nrow(network_dat),
        adjusted_n = nrow(adjusted_dat),
        no_signal_n = sum(
          dat[[status_col]] == "no_circulation_signal",
          na.rm = TRUE
        ),
        raw_median = round(median(network_dat[[raw_col]], na.rm = TRUE), 3),
        adjusted_median = round(median(network_dat[[adj_col]], na.rm = TRUE), 3),
        delta_median = ifelse(
          length(delta) > 0,
          round(median(delta, na.rm = TRUE), 3),
          NA
        ),
        delta_mean = ifelse(
          length(delta) > 0,
          round(mean(delta, na.rm = TRUE), 3),
          NA
        ),
        decrease_n = decrease_n,
        increase_n = increase_n,
        no_change_n = no_change_n,
        decrease_percent = ifelse(
          length(delta) > 0,
          round(100 * decrease_n / length(delta), 1),
          NA
        ),
        binomial_p = binom_p,
        stringsAsFactors = FALSE
      )
    )
  }

  out
}

# Run thresholds

thresholds <- list(
  "75 yr" = 75,
  "100 yr" = 100,
  "150 yr" = 150,
  "No cap" = Inf
)

summary_all <- data.frame()

for (lab in names(thresholds)) {

  thr <- thresholds[[lab]]

  filtered <- apply_threshold(
    df = results_raw,
    threshold = thr
  )

  tmp_summary <- summarize_threshold(
    df = filtered,
    threshold_label = lab
  )

  summary_all <- rbind(
    summary_all,
    tmp_summary
  )
}

# Save

write.csv(
  summary_all,
  out_file,
  row.names = FALSE
)

cat("\nDONE.\n\n")
cat("Threshold sensitivity summary saved:\n")
cat(out_file, "\n\n")

print(summary_all)



