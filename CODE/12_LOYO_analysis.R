# Test sensitivity to leaving out one year.

rm(list = ls())

# Paths

root <- getwd()

flux_dir <- file.path(
  root,
  "DATA_INPUT",
  "flux_sites"
)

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
  "12_LOYO_results_ABCD.csv"
)

out_summary <- file.path(
  root,
  "DATA_OUTPUT",
  "12_LOYO_summary_ABCD.csv"
)

# Load data

source(toe_function)

inventory <- read.csv(
  inventory_file,
  stringsAsFactors = FALSE
)

# Helper functions

safe_toe <- function(y) {
  res <- calculate_toe(y)
  res$ToE_A
}

safe_slope <- function(y) {
  res <- calculate_toe(y)
  res$slope_A
}

toe_category <- function(x) {
  ifelse(
    is.na(x),
    NA_character_,
    ifelse(
      x < 10,
      "<10 yr",
      ifelse(
        x < 25,
        "10-25 yr",
        ">25 yr"
      )
    )
  )
}

safe_cv <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 3) return(NA_real_)
  med <- median(x, na.rm = TRUE)
  if (is.na(med) || med == 0) return(NA_real_)
  sd(x, na.rm = TRUE) / abs(med) * 100
}

safe_median <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  median(x, na.rm = TRUE)
}

safe_mean <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_real_)
  IQR(x, na.rm = TRUE)
}

# Main LOYO loop

loyo_results <- data.frame()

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
    valid_col <- paste0("valid_", var)

    site_group <- inventory[
      inventory$site_id == site_id,
      group_col
    ][1]

    n_valid_meta <- inventory[
      inventory$site_id == site_id,
      valid_col
    ][1]

    if (!site_group %in% c("A", "B", "C", "D")) {
      next
    }

    if (!var %in% names(flux)) {
      next
    }

    y_all <- flux[[var]]
    valid_idx <- which(!is.na(y_all))
    y_valid <- y_all[valid_idx]
    years_valid <- flux$YEAR[valid_idx]

    n_valid <- length(y_valid)

    if (n_valid < 12) {
      next
    }

    orig_toe <- safe_toe(y_valid)
    orig_slope <- safe_slope(y_valid)

    if (is.na(orig_toe) || orig_toe > 150) {
      next
    }

    loyo_toes <- rep(NA_real_, n_valid)
    loyo_slopes <- rep(NA_real_, n_valid)
    omitted_years <- years_valid

    for (i in seq_len(n_valid)) {

      y_loo <- y_valid[-i]

      if (length(y_loo) < 12) {
        next
      }

      toe_i <- safe_toe(y_loo)
      slope_i <- safe_slope(y_loo)

      if (!is.na(toe_i) && toe_i <= 150) {
        loyo_toes[i] <- toe_i
        loyo_slopes[i] <- slope_i
      }
    }

    valid_loyo <- !is.na(loyo_toes)

    if (sum(valid_loyo) < 3) {
      next
    }

    loyo_valid_toes <- loyo_toes[valid_loyo]
    loyo_valid_slopes <- loyo_slopes[valid_loyo]

    orig_cat <- toe_category(orig_toe)
    loyo_cats <- toe_category(loyo_valid_toes)

    sign_flip_rate <- mean(
      sign(loyo_valid_slopes) != sign(orig_slope),
      na.rm = TRUE
    ) * 100

    cat_instab_pct <- mean(
      loyo_cats != orig_cat,
      na.rm = TRUE
    ) * 100

    loyo_results <- rbind(
      loyo_results,
      data.frame(
        site_id = site_id,
        variable = var,
        group = site_group,
        n_valid = n_valid,
        n_valid_metadata = n_valid_meta,
        n_loyo_total = n_valid,
        n_loyo_valid = sum(valid_loyo),
        n_loyo_removed_gt150_or_na = sum(!valid_loyo),
        original_toe = round(orig_toe, 3),
        original_slope = round(orig_slope, 6),
        loyo_median = round(safe_median(loyo_valid_toes), 3),
        loyo_mean = round(safe_mean(loyo_valid_toes), 3),
        loyo_sd = round(sd(loyo_valid_toes, na.rm = TRUE), 3),
        loyo_iqr = round(safe_iqr(loyo_valid_toes), 3),
        loyo_cv_percent = round(safe_cv(loyo_valid_toes), 2),
        max_abs_change = round(max(abs(loyo_valid_toes - orig_toe), na.rm = TRUE), 3),
        sign_flip_rate = round(sign_flip_rate, 2),
        category_instability_percent = round(cat_instab_pct, 2),
        stringsAsFactors = FALSE
      )
    )
  }

  cat("Completed:", site_id, "\n")
}

# Summary

summary_df <- aggregate(
  cbind(
    loyo_cv_percent,
    max_abs_change,
    sign_flip_rate,
    category_instability_percent
  ) ~ variable + group,
  data = loyo_results,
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

# Clean column names
names(summary_df) <- gsub("\\.", "_", names(summary_df))

# Save outputs

write.csv(
  loyo_results,
  out_results,
  row.names = FALSE
)

write.csv(
  summary_df,
  out_summary,
  row.names = FALSE
)

cat("\nDONE.\n")
cat("LOYO site-level results saved to:\n")
cat(out_results, "\n\n")

cat("LOYO summary saved to:\n")
cat(out_summary, "\n\n")

cat("Site-variable combinations analyzed:", nrow(loyo_results), "\n\n")

print(summary_df)
