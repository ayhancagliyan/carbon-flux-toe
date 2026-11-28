# If raw or adjusted ToE is above 150 years, remove all four ToE values.
# Also remove MA-5 or MA-8 ToE if its own value is above 150 years.

rm(list = ls())

root <- getwd()

in_file <- file.path(root, "DATA_OUTPUT", "03_toe_results_unfiltered.csv")
out_file <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
summary_file <- file.path(root, "DATA_OUTPUT", "04_filtering_summary.csv")

toe <- read.csv(in_file, stringsAsFactors = FALSE)

threshold <- 150
filter_summary <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  raw_col <- paste0(var, "_raw_toe")
  adj_col <- paste0(var, "_adj_toe")
  ma5_col <- paste0(var, "_ma5_toe")
  ma8_col <- paste0(var, "_ma8_toe")

  raw_before <- toe[[raw_col]]
  adj_before <- toe[[adj_col]]
  ma5_before <- toe[[ma5_col]]
  ma8_before <- toe[[ma8_col]]

  pair_invalid <- (
    (!is.na(raw_before) & raw_before > threshold) |
      (!is.na(adj_before) & adj_before > threshold)
  )

  toe[[raw_col]][pair_invalid] <- NA
  toe[[adj_col]][pair_invalid] <- NA
  toe[[ma5_col]][pair_invalid] <- NA
  toe[[ma8_col]][pair_invalid] <- NA

  ma5_invalid <- !is.na(toe[[ma5_col]]) & toe[[ma5_col]] > threshold
  ma8_invalid <- !is.na(toe[[ma8_col]]) & toe[[ma8_col]] > threshold

  toe[[ma5_col]][ma5_invalid] <- NA
  toe[[ma8_col]][ma8_invalid] <- NA

  filter_summary <- rbind(
    filter_summary,
    data.frame(
      variable = var,

      raw_valid_before = sum(!is.na(raw_before)),
      adj_valid_before = sum(!is.na(adj_before)),
      paired_valid_before = sum(!is.na(raw_before) & !is.na(adj_before)),

      raw_gt150_before = sum(!is.na(raw_before) & raw_before > threshold),
      adj_gt150_before = sum(!is.na(adj_before) & adj_before > threshold),
      paired_removed = sum(pair_invalid),

      raw_valid_after = sum(!is.na(toe[[raw_col]])),
      adj_valid_after = sum(!is.na(toe[[adj_col]])),
      paired_valid_after = sum(!is.na(toe[[raw_col]]) & !is.na(toe[[adj_col]])),

      ma5_valid_before = sum(!is.na(ma5_before)),
      ma5_gt150_before = sum(!is.na(ma5_before) & ma5_before > threshold),
      ma5_valid_after = sum(!is.na(toe[[ma5_col]])),

      ma8_valid_before = sum(!is.na(ma8_before)),
      ma8_gt150_before = sum(!is.na(ma8_before) & ma8_before > threshold),
      ma8_valid_after = sum(!is.na(toe[[ma8_col]])),

      stringsAsFactors = FALSE
    )
  )
}

write.csv(toe, out_file, row.names = FALSE)
write.csv(filter_summary, summary_file, row.names = FALSE)

cat("\nDONE.\n")
print(filter_summary)
