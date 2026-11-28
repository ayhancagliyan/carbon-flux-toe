# Recalculate Main Table 2 with both continuity correction settings.
d <- read.csv(file.path("DATA_OUTPUT", "04_toe_results_filtered.csv"))
keep <- rep(TRUE, nrow(d))
for (v in c("NEE", "GPP", "RECO")) {
  keep <- keep & d[[paste0("group_", v)]] %in% c("A", "B", "C") &
    is.finite(d[[paste0(v, "_raw_toe")]])
}
d <- d[keep, , drop = FALSE]
stopifnot(nrow(d) == 60)
pairs <- list(c("RECO", "NEE"), c("RECO", "GPP"), c("GPP", "NEE"))
rows <- lapply(pairs, function(pair) {
  x <- d[[paste0(pair[1], "_raw_toe")]]
  y <- d[[paste0(pair[2], "_raw_toe")]]
  a <- wilcox.test(x, y, paired = TRUE, alternative = "two.sided", exact = FALSE, correct = FALSE)
  b <- wilcox.test(x, y, paired = TRUE, alternative = "two.sided", exact = FALSE, correct = TRUE)
  data.frame(comparison = paste(pair, collapse = " vs "), n = length(x),
    median_first = median(x), median_second = median(y), n_first_earlier = sum(x < y),
    median_difference = median(y-x), W = unname(a$statistic),
    p_uncorrected = a$p.value, p_corrected = b$p.value)
})
result <- do.call(rbind, rows)
write.csv(result, "DATA_OUTPUT/57_main_table2_full_precision.csv", row.names = FALSE)
# Candidate display only: half-up rounding of the positive medians.
# The signed paired differences use the existing R rounding convention.
round_half_up <- function(x, digits=1) floor(x * 10^digits + 0.5 + 1e-10) / 10^digits
candidate <- transform(result, median_first = round_half_up(median_first),
  median_second = round_half_up(median_second), median_difference = round(median_difference, 2),
  p = round(p_uncorrected, 3))
candidate <- candidate[, c("comparison", "n", "median_first", "median_second", "n_first_earlier", "median_difference", "W", "p")]
write.csv(candidate, "DATA_OUTPUT/57_main_table2_candidate.csv", row.names = FALSE)
print(result, row.names=FALSE)
