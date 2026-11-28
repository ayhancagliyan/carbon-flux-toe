# Table S4: compare variable and capped baselines in synthetic records.
# Reconstructed from 06_test5.R and the capped rule in 10_sensitivity_2d_capped10.R.
# The recovery test matched all 20 published-draft mean and bias cells.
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
  # S4: preserve the loop order of 06_test5.R, with separate draws
  # for the two baseline definitions. Use min(floor(n/2), 10)
  # for the capped rule. For identical baseline definitions, report
  # the same variable-baseline estimate in the historical-style table.
  # Also retain the independent capped estimate; it is NOT identical
  # because it uses a different Monte Carlo sample.
  set.seed(seed)
  s4 <- do.call(rbind, lapply(lengths, function(n) {
    bl <- n %/% 2L
    cap <- min(bl, 10L)
    a <- t(replicate(reps, calc(new_series(n), bl)))
    b <- t(replicate(reps, calc(new_series(n), cap)))
    sa <- summarize(a); sb <- summarize(b)
    data.frame(n = n, variable_baseline_years = bl,
      capped_baseline_years = cap,
      variable_mean = unname(sa['mean']),
      variable_bias = unname(sa['bias']),
      capped_independent_mean = unname(sb['mean']),
      capped_independent_bias = unname(sb['bias']),
      capped_reported_mean = unname(if (bl == cap) sa['mean'] else sb['mean']),
      capped_reported_bias = unname(if (bl == cap) sa['bias'] else sb['bias']),
      variable_n_significant = unname(sa['n_significant']),
      capped_n_significant = unname(sb['n_significant']))
  }))
  # Keep full precision and both Monte Carlo samples for transparency.
  dir.create("DATA_OUTPUT", showWarnings = FALSE)
  dir.create("TABLES", showWarnings = FALSE)
  write.csv(s4, "DATA_OUTPUT/58_S4_synthetic_diagnostics.csv", row.names = FALSE)
  tab <- s4[, c("n", "variable_mean", "variable_bias",
                "capped_reported_mean", "capped_reported_bias")]
  names(tab) <- c("n", "variable_mean", "variable_bias", "capped_mean", "capped_bias")
  tab[-1] <- lapply(tab[-1], round, digits = 2)
  write.csv(tab, "TABLES/58_Table_S4_synthetic_baseline.csv", row.names = FALSE)
  print(tab, row.names = FALSE)
})
