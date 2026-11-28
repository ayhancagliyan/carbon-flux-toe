# Test uncertainty using Monte Carlo simulations.

rm(list = ls())

set.seed(123)

root <- getwd()

flux_dir <- file.path(root, "DATA_INPUT", "flux_sites")

inventory_file <- file.path(
  root,
  "DATA_OUTPUT",
  "01_inventory_summary.csv"
)

toe_function <- file.path(
  root,
  "CODE",
  "calculate_toe_function.R"
)

out_results <- file.path(
  root,
  "DATA_OUTPUT",
  "13_MC_uncertainty_results.csv"
)

out_summary <- file.path(
  root,
  "DATA_OUTPUT",
  "13_MC_uncertainty_summary.csv"
)

source(toe_function)

inventory <- read.csv(
  inventory_file,
  stringsAsFactors = FALSE
)

n_iter <- 1000
threshold <- 150

safe_toe <- function(y) {
  res <- calculate_toe(y)
  res$ToE_A
}

safe_slope <- function(y) {
  res <- calculate_toe(y)
  res$slope_A
}

safe_quantile <- function(x, p) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  as.numeric(quantile(x, p, na.rm = TRUE))
}

mc_results <- data.frame()

for (site_id in inventory$site_id) {

  flux_file <- file.path(
    flux_dir,
    paste0(site_id, ".csv")
  )

  if (!file.exists(flux_file)) next

  flux <- read.csv(
    flux_file,
    stringsAsFactors = FALSE
  )

  for (var in c("NEE", "GPP", "RECO")) {

    group_col <- paste0("group_", var)

    site_group <- inventory[
      inventory$site_id == site_id,
      group_col
    ][1]

    if (!site_group %in% c("A", "B", "C")) {
      next
    }

    if (!var %in% names(flux)) {
      next
    }

    y_all <- flux[[var]]
    y <- y_all[!is.na(y_all)]

    if (length(y) < 12) {
      next
    }

    orig_toe <- safe_toe(y)
    orig_slope <- safe_slope(y)

    if (is.na(orig_toe) || orig_toe > threshold) {
      next
    }

    toe_mc <- rep(NA_real_, n_iter)

    for (i in seq_len(n_iter)) {

      if (var == "NEE") {

        sigma <- 0.05 * mean(abs(y), na.rm = TRUE)
        y_pert <- y + rnorm(length(y), mean = 0, sd = sigma)

      } else {

        site_bias <- rnorm(1, mean = 0, sd = 0.10)
        yearly_noise <- rnorm(length(y), mean = 0, sd = 0.03)

        y_pert <- y * (1 + site_bias + yearly_noise)
        y_pert <- pmax(y_pert, 0)
      }

      toe_i <- safe_toe(y_pert)

      if (!is.na(toe_i)) {
        toe_mc[i] <- toe_i
      }
    }

    mc_p05 <- safe_quantile(toe_mc, 0.05)
    mc_p50 <- safe_quantile(toe_mc, 0.50)
    mc_p95 <- safe_quantile(toe_mc, 0.95)

    rel_width <- ifelse(
      !is.na(orig_toe) && orig_toe != 0,
      (mc_p95 - mc_p05) / orig_toe,
      NA_real_
    )

    pct_above_150 <- mean(
      toe_mc > threshold,
      na.rm = TRUE
    ) * 100

    mc_results <- rbind(
      mc_results,
      data.frame(
        site_id = site_id,
        variable = var,
        group = site_group,
        n_valid = length(y),
        original_toe = round(orig_toe, 3),
        original_slope = round(orig_slope, 6),
        mc_median = round(mc_p50, 3),
        mc_p05 = round(mc_p05, 3),
        mc_p95 = round(mc_p95, 3),
        rel_width = round(rel_width, 4),
        pct_above_150 = round(pct_above_150, 2),
        n_iter = n_iter,
        n_valid_mc = sum(!is.na(toe_mc)),
        stringsAsFactors = FALSE
      )
    )
  }

  cat("Completed:", site_id, "\n")
}

summary_df <- aggregate(
  cbind(
    rel_width,
    pct_above_150
  ) ~ variable + group,
  data = mc_results,
  FUN = function(x) {
    c(
      n = length(x),
      median = median(x, na.rm = TRUE),
      mean = mean(x, na.rm = TRUE),
      q25 = quantile(x, 0.25, na.rm = TRUE),
      q75 = quantile(x, 0.75, na.rm = TRUE)
    )
  }
)

summary_df <- do.call(
  data.frame,
  summary_df
)

names(summary_df) <- gsub("\\.", "_", names(summary_df))

write.csv(
  mc_results,
  out_results,
  row.names = FALSE
)

write.csv(
  summary_df,
  out_summary,
  row.names = FALSE
)

cat("\nDONE.\n")
cat("MC site-level results saved to:\n")
cat(out_results, "\n\n")

cat("MC summary saved to:\n")
cat(out_summary, "\n\n")

cat("Site-variable combinations analyzed:", nrow(mc_results), "\n\n")

print(summary_df)
