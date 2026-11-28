# Calculate cross-validated R-squared.

rm(list = ls())

library(ncdf4)
library(glmnet)

root <- getwd()

meta_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")
flux_dir  <- file.path(root, "DATA_INPUT", "flux_sites")
toe_file  <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
slp_file  <- file.path(root, "DATA_INPUT", "slp", "era5_djf_slp_global_1989_2025.nc")
out_dir   <- file.path(root, "DATA_OUTPUT")

meta <- read.csv(meta_file, stringsAsFactors = FALSE)
toe  <- read.csv(toe_file, stringsAsFactors = FALSE)

is_ABC <- function(x) {
  x %in% c(
    "A", "B", "C",
    "A (>=25 yr)",
    "B (20-24 yr)",
    "C (15-19 yr)"
  )
}

safe_mean <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  mean(x, na.rm = TRUE)
}

safe_median <- function(x) {
  if (length(x) == 0 || all(is.na(x))) return(NA_real_)
  median(x, na.rm = TRUE)
}

# Merge metadata group columns if needed

meta_groups <- meta[, c("site_id", "lat", "lon", "group_NEE", "group_GPP", "group_RECO")]

for (col in c("group_NEE", "group_GPP", "group_RECO")) {
  if (col %in% names(toe)) {
    toe[[paste0(col, "_toe")]] <- toe[[col]]
    toe[[col]] <- NULL
  }
}

toe <- merge(
  toe,
  meta_groups,
  by = "site_id",
  all.x = TRUE
)

# Load ERA5 DJF SLP

nc <- nc_open(slp_file)

lon <- ncvar_get(nc, "longitude")
lat <- ncvar_get(nc, "latitude")

# valid_time is stored as dimension, not variable
time <- nc$dim$valid_time$vals
msl  <- ncvar_get(nc, "msl")

nc_close(nc)

dates <- as.Date(time / 86400, origin = "1970-01-01")
months <- as.integer(format(dates, "%m"))
years  <- as.integer(format(dates, "%Y"))
year_djf <- ifelse(months == 12, years + 1, years)

djf_mask <- months %in% c(12, 1, 2)
slp_years <- 1989:2025

slp_djf <- array(
  NA_real_,
  dim = c(length(lon), length(lat), length(slp_years))
)

for (i in seq_along(slp_years)) {
  mask <- djf_mask & year_djf == slp_years[i]
  if (sum(mask) == 3) {
    slp_djf[, , i] <- apply(msl[, , mask], c(1, 2), mean)
  }
}

# Function: extract site-specific PCs for default ±20° domain

get_site_pcs <- function(site_lat, site_lon, domain = 20) {

  site_lon360 <- ifelse(site_lon < 0, site_lon + 360, site_lon)

  lat_idx <- which(lat >= site_lat - domain & lat <= site_lat + domain)

  lon_diff <- abs(((lon - site_lon360 + 180) %% 360) - 180)
  lon_idx <- which(lon_diff <= domain)

  if (length(lat_idx) < 5 || length(lon_idx) < 5) {
    return(NULL)
  }

  slp_domain <- slp_djf[lon_idx, lat_idx, ]

  slp_matrix <- matrix(
    NA_real_,
    nrow = length(slp_years),
    ncol = length(lon_idx) * length(lat_idx)
  )

  for (j in seq_along(slp_years)) {
    slp_matrix[j, ] <- as.vector(slp_domain[, , j])
  }

  keep_cols <- apply(slp_matrix, 2, function(x) all(!is.na(x)) && sd(x) > 0)
  slp_matrix <- slp_matrix[, keep_cols, drop = FALSE]

  if (ncol(slp_matrix) < 5) {
    return(NULL)
  }

  pca <- prcomp(
    slp_matrix,
    center = TRUE,
    scale. = TRUE
  )

  pca$x[, 1:5, drop = FALSE]
}

# Function: honest LOYO CV-R2 for ridge model

compute_cvr2 <- function(flux_vals, flux_yrs, pcs_all, slp_yrs) {

  common <- intersect(flux_yrs[!is.na(flux_vals)], slp_yrs)

  if (length(common) < 12) {
    return(list(R2_CV = NA_real_, n_cv = length(common), status = "insufficient_common_years"))
  }

  f_idx <- which(flux_yrs %in% common)
  s_idx <- which(slp_yrs %in% common)

  Y_raw <- flux_vals[f_idx]
  X_raw <- pcs_all[s_idx, , drop = FALSE]

  # Match main adjustment logic: regress on detrended flux anomalies.
  anom <- residuals(lm(Y_raw ~ I(seq_along(Y_raw))))

  n <- length(anom)
  pred_cv <- rep(NA_real_, n)

  for (holdout in seq_len(n)) {

    train_idx <- setdiff(seq_len(n), holdout)

    X_train_raw <- X_raw[train_idx, , drop = FALSE]
    X_test_raw  <- X_raw[holdout, , drop = FALSE]

    y_train_raw <- anom[train_idx]

    x_center <- apply(X_train_raw, 2, mean, na.rm = TRUE)
    x_scale  <- apply(X_train_raw, 2, sd, na.rm = TRUE)
    x_scale[x_scale == 0 | is.na(x_scale)] <- 1

    X_train <- scale(X_train_raw, center = x_center, scale = x_scale)
    X_test  <- scale(X_test_raw,  center = x_center, scale = x_scale)

    y_center <- mean(y_train_raw, na.rm = TRUE)
    y_scale  <- sd(y_train_raw, na.rm = TRUE)

    if (is.na(y_scale) || y_scale == 0) {
      pred_cv[holdout] <- y_center
      next
    }

    y_train <- as.numeric((y_train_raw - y_center) / y_scale)

    set.seed(42)

    inner_fit <- tryCatch(
      cv.glmnet(
        X_train,
        y_train,
        alpha = 0,
        nfolds = length(y_train),
        standardize = FALSE,
        intercept = TRUE,
        type.measure = "mse"
      ),
      error = function(e) NULL
    )

    if (is.null(inner_fit)) {
      pred_cv[holdout] <- y_center
      next
    }

    pred_std <- as.numeric(
      predict(
        inner_fit,
        newx = X_test,
        s = "lambda.min"
      )
    )

    pred_cv[holdout] <- pred_std * y_scale + y_center
  }

  ss_res <- sum((anom - pred_cv)^2, na.rm = TRUE)
  ss_tot <- sum((anom - mean(anom, na.rm = TRUE))^2, na.rm = TRUE)

  if (is.na(ss_tot) || ss_tot == 0) {
    return(list(R2_CV = NA_real_, n_cv = n, status = "zero_variance"))
  }

  R2_CV <- 1 - ss_res / ss_tot

  list(
    R2_CV = round(R2_CV, 3),
    n_cv = n,
    status = "ok"
  )
}

# Main loop

cv_rows <- data.frame()

sites <- unique(toe$site_id)

for (site_id in sites) {

  site_meta <- meta[meta$site_id == site_id, ]
  site_toe  <- toe[toe$site_id == site_id, ]

  if (nrow(site_meta) == 0 || nrow(site_toe) == 0) next

  flux_file <- file.path(flux_dir, paste0(site_id, ".csv"))

  if (!file.exists(flux_file)) next

  flux <- read.csv(flux_file, stringsAsFactors = FALSE)

  pcs <- get_site_pcs(
    site_lat = site_meta$lat[1],
    site_lon = site_meta$lon[1],
    domain = 20
  )

  if (is.null(pcs)) {
    cat("Skipping site, no valid SLP PCs:", site_id, "\n")
    next
  }

  for (var in c("NEE", "GPP", "RECO")) {

    group_col  <- paste0("group_", var)
    status_col <- paste0("status_", var)
    r2_col     <- paste0("R2_", var)

    if (!is_ABC(site_toe[[group_col]][1])) next
    if (site_toe[[status_col]][1] != "adjusted") next
    if (!var %in% names(flux)) next

    cv <- compute_cvr2(
      flux_vals = flux[[var]],
      flux_yrs = flux$YEAR,
      pcs_all = pcs,
      slp_yrs = slp_years
    )

    cv_rows <- rbind(
      cv_rows,
      data.frame(
        site_id = site_id,
        variable = var,
        group = site_toe[[group_col]][1],
        status = site_toe[[status_col]][1],
        R2_in_sample = ifelse(r2_col %in% names(site_toe), site_toe[[r2_col]][1], NA_real_),
        R2_CV = cv$R2_CV,
        n_cv = cv$n_cv,
        cv_status = cv$status,
        stringsAsFactors = FALSE
      )
    )

    cat("OK:", site_id, var, "CV-R2 =", cv$R2_CV, "\n")
  }
}

# Wide table

wide <- unique(cv_rows["site_id"])

for (var in c("NEE", "GPP", "RECO")) {

  tmp <- cv_rows[cv_rows$variable == var, c("site_id", "R2_CV")]
  names(tmp)[2] <- paste0("R2_CV_", var)

  wide <- merge(
    wide,
    tmp,
    by = "site_id",
    all.x = TRUE
  )
}

# Summary

summary_df <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  dat <- cv_rows[
    cv_rows$variable == var &
      cv_rows$cv_status == "ok" &
      !is.na(cv_rows$R2_CV),
  ]

  summary_df <- rbind(
    summary_df,
    data.frame(
      variable = var,
      n = nrow(dat),
      R2_in_sample_mean = round(mean(dat$R2_in_sample, na.rm = TRUE), 3),
      R2_in_sample_median = round(median(dat$R2_in_sample, na.rm = TRUE), 3),
      R2_CV_mean = round(mean(dat$R2_CV, na.rm = TRUE), 3),
      R2_CV_median = round(median(dat$R2_CV, na.rm = TRUE), 3),
      R2_CV_negative_n = sum(dat$R2_CV < 0, na.rm = TRUE),
      R2_CV_negative_percent = round(100 * mean(dat$R2_CV < 0, na.rm = TRUE), 1),
      stringsAsFactors = FALSE
    )
  )
}

# Save outputs

write.csv(
  cv_rows,
  file.path(out_dir, "23_CVR2_site_level_long.csv"),
  row.names = FALSE
)

write.csv(
  wide,
  file.path(out_dir, "23_CVR2_site_level_wide.csv"),
  row.names = FALSE
)

write.csv(
  summary_df,
  file.path(out_dir, "23_CVR2_summary.csv"),
  row.names = FALSE
)

cat("\nDONE.\n\n")
cat("Saved:\n")
cat(file.path(out_dir, "23_CVR2_site_level_long.csv"), "\n")
cat(file.path(out_dir, "23_CVR2_site_level_wide.csv"), "\n")
cat(file.path(out_dir, "23_CVR2_summary.csv"), "\n\n")

cat("CV-R2 summary:\n")
print(summary_df)
