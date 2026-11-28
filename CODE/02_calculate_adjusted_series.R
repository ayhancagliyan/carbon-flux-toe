library(ncdf4)
library(glmnet)
library(zoo)

sessionInfo()
# Use ERA5 DJF SLP, PCA and ridge regression to adjust annual fluxes.
# Use LOOCV to select lambda. Save the annual series and adjustment summary.
# This step does not calculate ToE or apply filters.

rm(list = ls())

# Libraries

library(ncdf4)
library(glmnet)

# Paths

root <- getwd()

flux_dir <- file.path(
  root,
  "DATA_INPUT",
  "flux_sites"
)

coords_file <- file.path(
  root,
  "METADATA",
  "site_coords.csv"
)

slp_file <- file.path(
  root,
  "DATA_INPUT",
  "slp",
  "era5_djf_slp_global_1989_2025.nc"
)

out_dir <- file.path(
  root,
  "DATA_INTERMEDIATE",
  "adjusted_series"
)

dir.create(
  out_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

summary_out <- file.path(
  root,
  "DATA_OUTPUT",
  "02_adjustment_summary.csv"
)

# Load coordinates

coords <- read.csv(
  coords_file,
  stringsAsFactors = FALSE
)

# Load ERA5 SLP

cat("Loading ERA5 DJF SLP...\n")

nc <- nc_open(slp_file)

lon  <- ncvar_get(nc, "longitude")
lat  <- ncvar_get(nc, "latitude")
time <- ncvar_get(nc, "valid_time")
msl  <- ncvar_get(nc, "msl")

nc_close(nc)

dates <- as.Date(
  time / 86400,
  origin = "1970-01-01"
)

months <- as.integer(format(dates, "%m"))
years  <- as.integer(format(dates, "%Y"))

year_djf <- ifelse(
  months == 12,
  years + 1,
  years
)

djf_mask <- months %in% c(12, 1, 2)

slp_years <- 1989:2025

slp_djf <- array(
  NA,
  dim = c(
    length(lon),
    length(lat),
    length(slp_years)
  )
)

for (i in seq_along(slp_years)) {

  mask <- djf_mask &
    year_djf == slp_years[i]

  if (sum(mask) == 3) {

    slp_djf[ , , i] <-
      apply(
        msl[ , , mask],
        c(1, 2),
        mean
      )
  }
}

cat("ERA5 SLP loaded.\n\n")

# Dynamical adjustment function

adjust_flux <- function(
    flux_vals,
    flux_years,
    pcs_all,
    slp_years
) {

  valid_flux_years <- flux_years[
    !is.na(flux_vals)
  ]

  common_years <- intersect(
    valid_flux_years,
    slp_years
  )

  if (length(common_years) < 12) {

    return(list(
      status = "insufficient_data",
      years  = numeric(0),
      raw    = numeric(0),
      adj    = numeric(0),
      circ   = numeric(0),
      r2     = NA
    ))
  }

  flux_idx <- which(
    flux_years %in% common_years
  )

  slp_idx <- which(
    slp_years %in% common_years
  )

  Y_raw <- flux_vals[flux_idx]
  X_raw <- pcs_all[slp_idx, ]

  # Use detrended fluxes to fit the model only.
  anom <- residuals(
    lm(Y_raw ~ seq_along(Y_raw))
  )

  y_sd <- sd(anom)

  if (is.na(y_sd) || y_sd == 0) {

    return(list(
      status = "no_circulation_signal",
      years  = common_years,
      raw    = Y_raw,
      adj    = Y_raw,
      circ   = rep(0, length(Y_raw)),
      r2     = 0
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
    predict(
      cv_fit,
      newx = X_sc,
      s = "lambda.min"
    )
  )

  if (sd(pred_std) < 1e-6) {

    return(list(
      status = "no_circulation_signal",
      years  = common_years,
      raw    = Y_raw,
      adj    = Y_raw,
      circ   = rep(0, length(Y_raw)),
      r2     = 0
    ))
  }

  pred_flux <- pred_std * y_sd

  Y_adj <- Y_raw - pred_flux

  r2 <- round(
    cor(anom, pred_flux)^2,
    3
  )

  return(list(
    status = "adjusted",
    years  = common_years,
    raw    = Y_raw,
    adj    = Y_adj,
    circ   = pred_flux,
    r2     = r2
  ))
}

# Merge helper

merge_var <- function(
    df,
    years,
    raw,
    adj,
    circ,
    prefix,
    status
) {

  if (length(years) == 0 ||
      length(raw) == 0) {

    df[[paste0(prefix, "_status")]] <- status

    return(df)
  }

  tmp <- data.frame(
    YEAR = years,
    raw  = raw,
    adj  = adj,
    circ = circ
  )

  names(tmp)[2:4] <- c(
    paste0(prefix, "_raw"),
    paste0(prefix, "_adj"),
    paste0(prefix, "_circ")
  )

  df <- merge(
    df,
    tmp,
    by = "YEAR",
    all = TRUE
  )

  df[[paste0(prefix, "_status")]] <- status

  return(df)
}

# Main loop

site_files <- list.files(
  flux_dir,
  pattern = "\\.csv$",
  full.names = TRUE
)

summary_df <- data.frame()

cat("Processing sites...\n\n")

for (f in site_files) {

  site_id <- tools::file_path_sans_ext(
    basename(f)
  )

  cat("Site:", site_id, "\n")

  flux <- read.csv(
    f,
    stringsAsFactors = FALSE
  )

  site_row <- coords[
    coords$site_id == site_id,
  ]

  if (nrow(site_row) == 0) {

    cat("  -> missing coordinates\n\n")
    next
  }

  site_lat <- site_row$lat

  site_lon <- ifelse(
    site_row$lon < 0,
    site_row$lon + 360,
    site_row$lon
  )

  # Select the SLP domain within 20 degrees of the site.
  lat_idx <- which(
    lat >= site_lat - 20 &
      lat <= site_lat + 20
  )

  lon_idx <- which(
    lon >= site_lon - 20 &
      lon <= site_lon + 20
  )

  if (length(lat_idx) < 5 ||
      length(lon_idx) < 5) {

    cat("  -> insufficient SLP domain\n\n")
    next
  }

  slp_domain <- slp_djf[
    lon_idx,
    lat_idx,
  ]

  slp_matrix <- matrix(
    NA,
    nrow = length(slp_years),
    ncol = length(lon_idx) *
      length(lat_idx)
  )

  for (i in seq_along(slp_years)) {

    slp_matrix[i, ] <-
      as.vector(
        slp_domain[ , , i]
      )
  }

  pca <- prcomp(
    slp_matrix,
    center = TRUE,
    scale. = TRUE
  )

  pcs <- pca$x[ , 1:5]

  # Run adjustment

  nee <- adjust_flux(
    flux$NEE,
    flux$YEAR,
    pcs,
    slp_years
  )

  gpp <- adjust_flux(
    flux$GPP,
    flux$YEAR,
    pcs,
    slp_years
  )

  reco <- adjust_flux(
    flux$RECO,
    flux$YEAR,
    pcs,
    slp_years
  )

  years_all <- sort(unique(c(
    nee$years,
    gpp$years,
    reco$years
  )))

  if (length(years_all) == 0) {

    cat("  -> no valid years\n\n")
    next
  }

  out_df <- data.frame(
    YEAR = years_all
  )

  out_df <- merge_var(
    out_df,
    nee$years,
    nee$raw,
    nee$adj,
    nee$circ,
    "NEE",
    nee$status
  )

  out_df <- merge_var(
    out_df,
    gpp$years,
    gpp$raw,
    gpp$adj,
    gpp$circ,
    "GPP",
    gpp$status
  )

  out_df <- merge_var(
    out_df,
    reco$years,
    reco$raw,
    reco$adj,
    reco$circ,
    "RECO",
    reco$status
  )

  write.csv(
    out_df,
    file.path(
      out_dir,
      paste0(
        site_id,
        "_adjusted_series.csv"
      )
    ),
    row.names = FALSE
  )

  summary_df <- rbind(
    summary_df,
    data.frame(
      site_id = site_id,

      NEE_status = nee$status,
      GPP_status = gpp$status,
      RECO_status = reco$status,

      R2_NEE = nee$r2,
      R2_GPP = gpp$r2,
      R2_RECO = reco$r2,

      stringsAsFactors = FALSE
    )
  )

  cat("  -> completed\n\n")
}

# Save summary

write.csv(
  summary_df,
  summary_out,
  row.names = FALSE
)

cat("\nDONE.\n")

cat("\nAdjusted series directory:\n")
cat(out_dir, "\n")

cat("\nSummary output:\n")
cat(summary_out, "\n")
