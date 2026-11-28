# Table S6: compare full-record and second-half trends.
# Reconstructed from the TEST 1 Monte Carlo code in A4037C54-contents.
# This experiment predates the capped baseline used for the main analysis.
# The recovery test matched all 8 published-draft summary cells.
# This is not the original final script. No tower data are used.
local({
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  seed <- 42L
  reps <- 500L
  true_toe <- 10
  lengths <- c(15L, 20L, 25L, 30L, 40L)
  # Keep the original noise definition and significance filter.
  calc <- function(y, baseline, start = 1L) {
    idx <- seq.int(start, length(y))
    fit <- lm(y[idx] ~ idx)
    slope <- unname(coef(fit)[2])
    p <- summary(fit)$coefficients[2, 4]
    c(toe = 2 * sd(y[seq_len(baseline)]) / abs(slope), p = p)
  }
  summarize <- function(x) {
    ok <- x[, "p"] < 0.05 & is.finite(x[, "toe"])
    z <- x[ok, "toe"]
    c(mean = mean(z), bias = mean(z) - true_toe,
      sd = sd(z), nonsig = 100 * mean(x[, "p"] > 0.05),
      n_significant = sum(ok))
  }
  new_series <- function(n) 10 * seq_len(n) + rnorm(n, 0, 50)
  # S6: historical uncapped baseline, same series for A and B.
  # The current capped main-analysis function is not used here.
  set.seed(seed)
  draws <- replicate(reps, {
    y <- new_series(30L)
    c(calc(y, 15L, 1L), calc(y, 15L, 16L))
  })
  a <- t(draws[1:2, , drop = FALSE]); b <- t(draws[3:4, , drop = FALSE])
  colnames(a) <- colnames(b) <- c('toe','p')
  s6 <- data.frame(method = c('A_full_record','B_second_half'),
                   rbind(summarize(a), summarize(b)), row.names = NULL)
  # Keep full precision, including the number of significant trends.
  dir.create("DATA_OUTPUT", showWarnings = FALSE)
  dir.create("TABLES", showWarnings = FALSE)
  write.csv(s6, "DATA_OUTPUT/59_S6_synthetic_diagnostics.csv", row.names = FALSE)
  tab <- s6[, c("method", "mean", "bias", "sd", "nonsig")]
  tab[c("mean", "bias", "sd")] <- lapply(tab[c("mean", "bias", "sd")], round, digits = 2)
  tab$nonsig <- round(tab$nonsig, 1)
  write.csv(tab, "TABLES/59_Table_S6_synthetic_methods.csv", row.names = FALSE)
  print(tab, row.names = FALSE)
})
