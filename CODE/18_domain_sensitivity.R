# Test the size of the SLP domain.

rm(list = ls())

library(ncdf4)
library(glmnet)

root <- getwd()

flux_dir <- file.path(root, "DATA_INPUT", "flux_sites")
meta_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")
toe20_file <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
toe_function <- file.path(root, "CODE", "calculate_toe_function.R")
slp_file <- file.path(
  root,
  "DATA_INPUT",
  "slp",
  "era5_djf_slp_global_1989_2025.nc"
)
out_dir <- file.path(root, "DATA_OUTPUT")

source(toe_function)

threshold <- 150

is_ABC <- function(x) {
  x %in% c("A", "B", "C", "A (>=25 yr)", "B (20-24 yr)", "C (15-19 yr)")
}

# Load metadata

meta <- read.csv(meta_file, stringsAsFactors = FALSE)

# Load ERA5 DJF SLP

nc <- nc_open(slp_file)

lon  <- ncvar_get(nc, "longitude")
lat  <- ncvar_get(nc, "latitude")
time <- ncvar_get(nc, "valid_time")
msl  <- ncvar_get(nc, "msl")

nc_close(nc)

dates <- as.Date(time / 86400, origin = "1970-01-01")
months <- as.integer(format(dates, "%m"))
years <- as.integer(format(dates, "%Y"))
year_djf <- ifelse(months == 12, years + 1, years)

djf_mask <- months %in% c(12, 1, 2)
slp_years <- 1989:2025

slp_djf <- array(
  NA,
  dim = c(length(lon), length(lat), length(slp_years))
)

for (i in seq_along(slp_years)) {
  mask <- djf_mask & year_djf == slp_years[i]
  if (sum(mask) == 3) {
    slp_djf[, , i] <- apply(msl[, , mask], c(1, 2), mean)
  }
}

# Adjustment function

run_adjustment_domain <- function(flux_vals, flux_yrs, pcs_all, slp_yrs) {

  common <- intersect(flux_yrs[!is.na(flux_vals)], slp_yrs)

  if (length(common) < 12) {
    return(list(
      toe_raw = NA_real_,
      toe_adj = NA_real_,
      r2 = NA_real_,
      status = "insufficient_data"
    ))
  }

  f_idx <- which(flux_yrs %in% common)
  s_idx <- which(slp_yrs %in% common)

  Y_raw <- flux_vals[f_idx]
  X_raw <- pcs_all[s_idx, ]

  anom <- residuals(lm(Y_raw ~ I(seq_along(Y_raw))))
  y_sd <- sd(anom, na.rm = TRUE)

  if (is.na(y_sd) || y_sd == 0) {
    return(list(
      toe_raw = calculate_toe(Y_raw)$ToE_A,
      toe_adj = calculate_toe(Y_raw)$ToE_A,
      r2 = 0,
      status = "no_circulation_signal"
    ))
  }

  y_sc <- as.numeric(scale(anom))
  X_sc <- scale(X_raw)

  set.seed(42)

  cv_fit <- cv.glmnet(
    X_sc,
    y_sc,
    alpha = 0,
    nfolds = length(y_sc),
    standardize = FALSE,
    intercept = TRUE,
    type.measure = "mse"
  )

  pred_std <- as.numeric(
    predict(cv_fit, newx = X_sc, s = "lambda.min")
  )

  pred_flux <- pred_std * y_sd

  if (sd(pred_std, na.rm = TRUE) < 1e-6) {
    return(list(
      toe_raw = calculate_toe(Y_raw)$ToE_A,
      toe_adj = calculate_toe(Y_raw)$ToE_A,
      r2 = 0,
      status = "no_circulation_signal"
    ))
  }

  Y_adj <- Y_raw - pred_flux

  r2 <- round(cor(anom, pred_flux, use = "complete.obs")^2, 3)

  list(
    toe_raw = calculate_toe(Y_raw)$ToE_A,
    toe_adj = calculate_toe(Y_adj)$ToE_A,
    r2 = r2,
    status = "adjusted"
  )
}

# Paired filtering function

filter_paired_toe <- function(df) {

  out <- df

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

# Run one domain

run_domain <- function(domain) {

  cat("\n========== DOMAIN:", domain, "degrees ==========\n\n")

  results <- data.frame()

  for (i in seq_len(nrow(meta))) {

    site_id <- meta$site_id[i]
    flux_file <- file.path(flux_dir, paste0(site_id, ".csv"))

    if (!file.exists(flux_file)) next

    flux <- read.csv(flux_file, stringsAsFactors = FALSE)

    site_lat <- meta$lat[i]
    site_lon360 <- ifelse(meta$lon[i] < 0, meta$lon[i] + 360, meta$lon[i])

    lat_idx <- which(lat >= site_lat - domain & lat <= site_lat + domain)
    lon_idx <- which(lon >= site_lon360 - domain & lon <= site_lon360 + domain)

    if (length(lat_idx) < 5 || length(lon_idx) < 5) {
      cat("WARNING - SLP domain too small:", site_id, "\n")
      next
    }

    slp_domain <- slp_djf[lon_idx, lat_idx, ]

    slp_matrix <- matrix(
      NA,
      nrow = length(slp_years),
      ncol = length(lon_idx) * length(lat_idx)
    )

    for (j in seq_along(slp_years)) {
      slp_matrix[j, ] <- as.vector(slp_domain[, , j])
    }

    pca <- prcomp(
      slp_matrix,
      center = TRUE,
      scale. = TRUE
    )

    pcs <- pca$x[, 1:5]

    row <- data.frame(
      site_id = site_id,
      group_NEE = meta$group_NEE[i],
      group_GPP = meta$group_GPP[i],
      group_RECO = meta$group_RECO[i],
      stringsAsFactors = FALSE
    )

    for (var in c("NEE", "GPP", "RECO")) {

      group_col <- paste0("group_", var)

      if (!is_ABC(meta[[group_col]][i])) {
        row[[paste0(var, "_raw_toe")]] <- NA_real_
        row[[paste0(var, "_adj_toe")]] <- NA_real_
        row[[paste0("R2_", var)]] <- NA_real_
        row[[paste0("status_", var)]] <- "not_ABC"
        next
      }

      if (!var %in% names(flux)) {
        row[[paste0(var, "_raw_toe")]] <- NA_real_
        row[[paste0(var, "_adj_toe")]] <- NA_real_
        row[[paste0("R2_", var)]] <- NA_real_
        row[[paste0("status_", var)]] <- "missing_flux_column"
        next
      }

      res <- run_adjustment_domain(
        flux_vals = flux[[var]],
        flux_yrs = flux$YEAR,
        pcs_all = pcs,
        slp_yrs = slp_years
      )

      row[[paste0(var, "_raw_toe")]] <- res$toe_raw
      row[[paste0(var, "_adj_toe")]] <- res$toe_adj
      row[[paste0("R2_", var)]] <- res$r2
      row[[paste0("status_", var)]] <- res$status
    }

    results <- rbind(results, row)

    cat("OK:", site_id, "\n")
  }

  results
}

# Summary function

summarize_domain <- function(df, domain_label) {

  out <- data.frame()

  for (var in c("NEE", "GPP", "RECO")) {

    group_col <- paste0("group_", var)
    status_col <- paste0("status_", var)
    raw_col <- paste0(var, "_raw_toe")
    adj_col <- paste0(var, "_adj_toe")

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
        domain = domain_label,
        variable = var,
        network_n = nrow(network_dat),
        adjusted_n = nrow(adjusted_dat),
        no_signal_n = sum(
          dat[[status_col]] == "no_circulation_signal",
          na.rm = TRUE
        ),
        raw_median = round(median(network_dat[[raw_col]], na.rm = TRUE), 3),
        adjusted_median = round(median(network_dat[[adj_col]], na.rm = TRUE), 3),
        delta_median = ifelse(length(delta) > 0, round(median(delta, na.rm = TRUE), 3), NA),
        delta_mean = ifelse(length(delta) > 0, round(mean(delta, na.rm = TRUE), 3), NA),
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

# Run ±15 and ±30

results15_unfiltered <- run_domain(15)
results30_unfiltered <- run_domain(30)

results15_filtered <- filter_paired_toe(results15_unfiltered)
results30_filtered <- filter_paired_toe(results30_unfiltered)

write.csv(
  results15_unfiltered,
  file.path(out_dir, "18_domain15_results_unfiltered.csv"),
  row.names = FALSE
)

write.csv(
  results15_filtered,
  file.path(out_dir, "18_domain15_results_filtered.csv"),
  row.names = FALSE
)

write.csv(
  results30_unfiltered,
  file.path(out_dir, "18_domain30_results_unfiltered.csv"),
  row.names = FALSE
)

write.csv(
  results30_filtered,
  file.path(out_dir, "18_domain30_results_filtered.csv"),
  row.names = FALSE
)

# Read default ±20 clean results

results20_filtered <- read.csv(toe20_file, stringsAsFactors = FALSE)

summary15 <- summarize_domain(results15_filtered, "±15°")
summary20 <- summarize_domain(results20_filtered, "±20°")
summary30 <- summarize_domain(results30_filtered, "±30°")

summary_all <- rbind(
  summary15,
  summary20,
  summary30
)

write.csv(
  summary_all,
  file.path(out_dir, "18_domain_sensitivity_summary.csv"),
  row.names = FALSE
)

cat("\nDONE.\n\n")
cat("Domain sensitivity summary saved:\n")
cat(file.path(out_dir, "18_domain_sensitivity_summary.csv"), "\n\n")

print(summary_all)


