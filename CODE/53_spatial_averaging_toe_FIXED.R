# Compare individual towers with regional averages.

rm(list = ls())
options(stringsAsFactors = FALSE)

# ---- 1. Paths and reproducibility -------------------------------------------
root <- getwd()
code_file <- file.path(root, "CODE", "calculate_toe_function.R")
series_dir <- file.path(root, "DATA_INTERMEDIATE", "adjusted_series")
metadata_candidates <- c(
  file.path(root, "METADATA", "site_metadata.csv"),
  file.path(root, "site_metadata.csv"),
  file.path(root, "DATA_INPUT", "site_metadata.csv")
)
metadata_existing <- metadata_candidates[file.exists(metadata_candidates)]
if (length(metadata_existing) == 0L) {
  stop("Missing site_metadata.csv. Put it in: ",
       file.path(root, "METADATA", "site_metadata.csv"))
}
metadata_file <- metadata_existing[1]
if (!file.exists(code_file)) stop("Missing existing ToE function: ", code_file)
if (!dir.exists(series_dir)) stop("Missing adjusted_series directory: ", series_dir)

out_dir <- file.path(root, "DATA_OUTPUT")
fig_dir <- file.path(root, "FIGURES")
tab_dir <- file.path(root, "TABLES")
log_dir <- file.path(root, "LOGS")
for (d in c(out_dir, fig_dir, tab_dir, log_dir)) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

source(code_file)  # MUST reuse original, unchanged calculate_toe()
if (!exists("calculate_toe", mode = "function")) stop("calculate_toe() not found")
prefix <- "53_spatial_averaging"
vars <- c("NEE", "GPP", "RECO")
modes <- c("raw", "adj")
required_cols <- c("YEAR", as.vector(outer(vars, modes, paste, sep = "_")))
forest_types <- c("ENF", "DBF", "EBF", "MF")

save_csv <- function(x, name, directory = out_dir) {
  path <- file.path(directory, paste0(name, ".csv"))
  write.csv(x, path, row.names = FALSE, na = "")
  message("Saved: ", path)
}

# ---- 2. Read metadata and adjusted annual series ----------------------------
meta <- read.csv(metadata_file, stringsAsFactors = FALSE)
needed_meta <- c("site_id", "lat", "lon", "igbp")
if (!all(needed_meta %in% names(meta))) {
  stop("site_metadata.csv missing: ",
       paste(setdiff(needed_meta, names(meta)), collapse = ", "))
}
if (anyDuplicated(meta$site_id)) stop("Duplicate site IDs in metadata")
meta$lat <- as.numeric(meta$lat)
meta$lon <- as.numeric(meta$lon)
meta$igbp <- toupper(trimws(as.character(meta$igbp)))

# Use explicit country prefixes AND coordinates, not longitude alone.
europe_prefixes <- c("AT", "BE", "CH", "CZ", "DE", "DK", "ES", "FI",
                     "FR", "GB", "IE", "IT", "NL", "NO", "PL", "PT",
                     "RU", "SE")
cc <- substr(meta$site_id, 1, 2)
meta$continent <- ifelse(
  cc %in% c("US", "CA"), "NA",
  ifelse(cc %in% europe_prefixes & meta$lat >= 35 & meta$lat <= 73 &
           meta$lon >= -12 & meta$lon <= 35, "EU", "OTHER")
)

files <- list.files(series_dir, pattern = "_adjusted_series\\.csv$", full.names = TRUE)
if (!length(files)) stop("No *_adjusted_series.csv files in ", series_dir)
site_ids_from_files <- sub("_adjusted_series\\.csv$", "", basename(files))
if (anyDuplicated(site_ids_from_files)) stop("Duplicate per-site CSV filenames")
file_by_site <- setNames(files, site_ids_from_files)

read_site <- function(site_id) {
  f <- file_by_site[[site_id]]
  if (is.null(f) || !file.exists(f)) return(NULL)
  d <- read.csv(f, stringsAsFactors = FALSE)
  if (!("YEAR" %in% names(d))) stop("Missing YEAR in ", f)
  d$YEAR <- as.integer(d$YEAR)
  if (anyNA(d$YEAR) || anyDuplicated(d$YEAR)) {
    stop("Invalid or duplicated YEAR in: ", f)
  }
  d <- d[order(d$YEAR), , drop = FALSE]
  for (v in setdiff(required_cols, names(d))) d[[v]] <- NA_real_
  for (v in setdiff(required_cols, "YEAR")) {
    d[[v]] <- suppressWarnings(as.numeric(d[[v]]))
    d[[v]][!is.finite(d[[v]]) | d[[v]] <= -9990] <- NA_real_
  }
  d
}
forest_meta <- meta[meta$continent %in% c("EU", "NA") &
                      meta$igbp %in% forest_types, , drop = FALSE]
forest_meta <- forest_meta[forest_meta$site_id %in% names(file_by_site), , drop = FALSE]
site_data <- setNames(lapply(forest_meta$site_id, read_site), forest_meta$site_id)

has_full_panel <- function(site_id, start_year, end_year) {
  d <- site_data[[site_id]]
  if (is.null(d)) return(FALSE)
  yr <- seq.int(start_year, end_year)
  rows <- match(yr, d$YEAR)
  if (anyNA(rows)) return(FALSE)
  all(vapply(required_cols[-1], function(v) {
    all(is.finite(d[[v]][rows]))
  }, logical(1)))
}

# ---- 3. PRE-DECLARED groups and windows (not outcome optimized) --------------
primary_eu <- c("BE-Bra", "CZ-BK1", "DE-Obe", "DE-Tha", "NL-Loo")
# US-CMW (Arizona) intentionally excluded: not an eastern-temperate DBF site.
primary_na <- c("CA-Cbo", "US-Bar", "US-Ha1", "US-MMS", "US-MOz")

configs <- data.frame(
  group_id = c("EU_ENF", "NA_Eastern_DBF", "EU_AllForest", "NA_AllForest"),
  experiment = c("primary", "primary", "sensitivity", "sensitivity"),
  continent = c("EU", "NA", "EU", "NA"),
  start_year = c(2009L, 2004L, 2009L, 2004L),
  end_year   = c(2024L, 2020L, 2024L, 2020L),
  stringsAsFactors = FALSE
)

# Availability audit for every candidate, independent of flux trend/ToE.
audit <- do.call(rbind, lapply(seq_len(nrow(configs)), function(j) {
  cfg <- configs[j, ]
  pool <- forest_meta[forest_meta$continent == cfg$continent, , drop = FALSE]
  data.frame(
    group_id = cfg$group_id,
    site_id = pool$site_id,
    igbp = pool$igbp,
    start_year = cfg$start_year,
    end_year = cfg$end_year,
    complete_all_flux_raw_adj = vapply(pool$site_id, has_full_panel,
                                      logical(1), cfg$start_year, cfg$end_year),
    stringsAsFactors = FALSE
  )
}))
save_csv(audit, paste0(prefix, "_site_availability"))

panels <- vector("list", nrow(configs))
names(panels) <- configs$group_id
for (j in seq_len(nrow(configs))) {
  cfg <- configs[j, ]
  if (cfg$group_id == "EU_ENF") {
    s <- primary_eu
    if (!all(forest_meta$igbp[match(s, forest_meta$site_id)] == "ENF")) {
      stop("EU_ENF contains a non-ENF or unknown site")
    }
  } else if (cfg$group_id == "NA_Eastern_DBF") {
    s <- primary_na
    if (!all(forest_meta$igbp[match(s, forest_meta$site_id)] == "DBF")) {
      stop("NA_Eastern_DBF contains a non-DBF or unknown site")
    }
  } else {
    s <- audit$site_id[audit$group_id == cfg$group_id &
                         audit$complete_all_flux_raw_adj]
  }
  bad <- s[!vapply(s, has_full_panel, logical(1),
                   cfg$start_year, cfg$end_year)]
  if (length(bad)) {
    stop(cfg$group_id, " lacks full aligned data for: ", paste(bad, collapse = ", "),
         ". Do NOT silently drop these sites. Re-audit the inputs.")
  }
  if (length(s) < 3L) stop("Too few sites in fixed panel: ", cfg$group_id)
  panels[[cfg$group_id]] <- s
  message(cfg$group_id, " | ", cfg$start_year, "–", cfg$end_year,
          " | complete sites=", length(s), " | ", paste(s, collapse = ", "))
}
# The broad sensitivity panel should contain every primary site for its region.
stopifnot(all(primary_eu %in% panels$EU_AllForest))
stopifnot(all(primary_na %in% panels$NA_AllForest))

panel_rows <- do.call(rbind, lapply(seq_len(nrow(configs)), function(j) {
  cfg <- configs[j, ]
  s <- panels[[cfg$group_id]]
  m <- meta[match(s, meta$site_id), c("site_id", "lat", "lon", "igbp"), drop = FALSE]
  data.frame(group_id = cfg$group_id, experiment = cfg$experiment,
             continent = cfg$continent, start_year = cfg$start_year,
             end_year = cfg$end_year, n_years = cfg$end_year - cfg$start_year + 1L,
             m, stringsAsFactors = FALSE)
}))
save_csv(panel_rows, paste0(prefix, "_panel_sites"))

# ---- 4. Original ToE calculation: precisely matched years ------------------
# 'calculate_toe' internally uses 1:n for time; in these fixed COMPLETE
# consecutive calendar-year panels that is mathematically identical to YEAR.
metric_from_original <- function(values) {
  if (anyNA(values) || length(values) < 12) {
    stop("Unexpected missing/short series in fixed comparison panel")
  }
  t <- calculate_toe(as.numeric(values))
  data.frame(
    N = as.numeric(t$baseline_noise),
    signed_slope = as.numeric(t$slope_A),
    abs_slope = abs(as.numeric(t$slope_A)),
    toe_unfiltered = as.numeric(t$ToE_A),
    p_value_OLS = as.numeric(t$p_value_A),
    baseline_years = as.integer(t$baseline_years),
    valid_years = as.integer(t$valid_years),
    warnings = paste(t$warnings, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

records <- list()
annual_records <- list()
matrices <- list()
k <- 0L
midx <- 0L
for (j in seq_len(nrow(configs))) {
  cfg <- configs[j, ]
  sid <- panels[[cfg$group_id]]
  years <- seq.int(cfg$start_year, cfg$end_year)
  for (v in vars) {
    for (mode in modes) {
      col <- paste0(v, "_", mode)
      mat <- vapply(sid, function(s) {
        d <- site_data[[s]]
        as.numeric(d[[col]][match(years, d$YEAR)])
      }, numeric(length(years)))
      if (is.null(dim(mat))) mat <- matrix(mat, ncol = 1L)
      colnames(mat) <- sid
      rownames(mat) <- as.character(years)
      if (anyNA(mat) || !all(is.finite(mat))) stop("Incomplete constructed matrix")
      matrices[[paste(cfg$group_id, v, mode, sep = "|")]] <- mat
      reg <- rowMeans(mat)  # one fixed equal-weight observation per site/year
      midx <- midx + 1L
      annual_records[[midx]] <- data.frame(
        group_id = cfg$group_id, experiment = cfg$experiment,
        variable = v, series = mode, year = years,
        n_sites_each_year = ncol(mat), regional_mean = reg
      )
      for (s in c(sid, "REGIONAL_MEAN")) {
        y <- if (s == "REGIONAL_MEAN") reg else mat[, s]
        z <- metric_from_original(y)
        k <- k + 1L
        records[[k]] <- data.frame(
          group_id = cfg$group_id, experiment = cfg$experiment,
          variable = v, series = mode,
          entity = if (s == "REGIONAL_MEAN") "region" else "site",
          site_id = s, start_year = cfg$start_year, end_year = cfg$end_year,
          n_sites_fixed = length(sid), z,
          stringsAsFactors = FALSE
        )
      }
      # Exact linearity QA: slope(mean series) == mean(site slopes), BEFORE
      # calculate_toe() rounding. A breach implies mistaken year alignment.
      exact_region_slope <- unname(coef(lm(reg ~ years))[2])
      exact_site_slopes <- apply(mat, 2, function(y) unname(coef(lm(y ~ years))[2]))
      if (abs(exact_region_slope - mean(exact_site_slopes)) > 1e-8) {
        stop("OLS slope identity failed for ", cfg$group_id, ":", v, ":", mode)
      }
    }
  }
}
site_metrics <- do.call(rbind, records)
annual <- do.call(rbind, annual_records)

# Paired 150-year rule from 04_filter_toe_results.R:
# raw OR adjusted >150 => both ToE estimates NA. Also make the *reported*
# pair jointly missing if either calculation has nonfinite ToE, to avoid
# unmatched paired summaries. N and slope never filtered.
site_metrics$toe_filtered <- site_metrics$toe_unfiltered
site_metrics$filter_reason <- NA_character_
key <- paste(site_metrics$group_id, site_metrics$variable,
             site_metrics$entity, site_metrics$site_id, sep = "|")
for (a in unique(key)) {
  ii <- which(key == a)
  if (length(ii) != 2L || !setequal(site_metrics$series[ii], modes)) {
    stop("Raw/adjusted pairing failure: ", a)
  }
  tt <- site_metrics$toe_unfiltered[ii]
  reason <- if (any(is.finite(tt) & tt > 150)) {
    "raw_or_adj_gt150"
  } else if (any(!is.finite(tt))) {
    "nonfinite_pair"
  } else {
    "retained"
  }
  site_metrics$filter_reason[ii] <- reason
  if (reason != "retained") site_metrics$toe_filtered[ii] <- NA_real_
}
save_csv(site_metrics, paste0(prefix, "_site_and_region_metrics"))
save_csv(annual, paste0(prefix, "_regional_annual_series"))

# ---- 5. Raw/adjusted comparison and correlation/trend diagnostics -----------
# Distances are for describing spatial spread, NOT post hoc site selection.
haversine_km <- function(lat1, lon1, lat2, lon2) {
  to_rad <- base::pi / 180  # mathematical constant; never a loop counter
  dlat <- (lat2-lat1)*to_rad
  dlon <- (lon2-lon1)*to_rad
  a <- sin(dlat/2)^2 + cos(lat1*to_rad)*cos(lat2*to_rad)*sin(dlon/2)^2
  6371 * 2 * asin(pmin(1, sqrt(a)))
}

pair_corr_rows <- list()
compare_rows <- list()
qa_rows <- list()
ci <- 0L; qi <- 0L; pair_index <- 0L
for (j in seq_len(nrow(configs))) {
  cfg <- configs[j, ]
  sid <- panels[[cfg$group_id]]
  n <- length(sid)
  loc <- meta[match(sid, meta$site_id), , drop = FALSE]
  dist <- numeric(0)
  for (a in seq_len(n-1L)) for (b in seq.int(a+1L, n)) {
    dist <- c(dist, haversine_km(loc$lat[a], loc$lon[a], loc$lat[b], loc$lon[b]))
  }
  # Geographic QA: cross-check against impossible all-zero or invalid distances.
  if (length(dist) != choose(n, 2) || any(!is.finite(dist)) ||
      any(dist < 0) || all(dist == 0) || max(dist) > 20040) {
    stop("Invalid pairwise site distances for ", cfg$group_id)
  }
  for (v in vars) for (mode in modes) {
    m <- matrices[[paste(cfg$group_id, v, mode, sep = "|")]]
    group_idx <- site_metrics$group_id == cfg$group_id &
      site_metrics$variable == v & site_metrics$series == mode
    si <- site_metrics[group_idx & site_metrics$entity == "site", , drop = FALSE]
    rg <- site_metrics[group_idx & site_metrics$entity == "region", , drop = FALSE]
    if (nrow(si) != n || nrow(rg) != 1L) stop("Internal metric row-count mismatch")
    Nbase <- rg$baseline_years[1]
    # Overall interannual anomalies are residuals of an individual OLS trend,
    # not simple deviations from a time-invariant site mean.
    x <- seq_len(nrow(m))
    detrended <- apply(m, 2, function(y) residuals(lm(y ~ x)))
    cors <- suppressWarnings(cor(detrended))
    basecors <- suppressWarnings(cor(m[seq_len(Nbase), , drop = FALSE]))
    top <- which(upper.tri(cors), arr.ind = TRUE)
    for (r in seq_len(nrow(top))) {
      a <- top[r,1]; b <- top[r,2]
      pair_index <- pair_index + 1L
      pair_corr_rows[[pair_index]] <- data.frame(
        group_id = cfg$group_id, variable = v, series = mode,
        site_1 = sid[a], site_2 = sid[b],
        detrended_full_period_r = cors[a,b],
        baseline_period_r = basecors[a,b],
        distance_km = haversine_km(loc$lat[a],loc$lon[a],loc$lat[b],loc$lon[b])
      )
    }
    signed_slopes <- si$signed_slope
    mean_abs <- mean(abs(signed_slopes))
    cancellation <- if (mean_abs > 0) abs(mean(signed_slopes))/mean_abs else NA_real_
    consistent <- if (abs(rg$signed_slope[1]) > 0) {
      mean(sign(signed_slopes) == sign(rg$signed_slope[1]))
    } else NA_real_
    medN <- median(si$N)
    medS <- median(si$abs_slope)
    med_toe_raw <- median(si$toe_unfiltered, na.rm = TRUE)
    if (!is.finite(med_toe_raw)) med_toe_raw <- NA_real_
    goodtoe <- is.finite(si$toe_filtered)
    med_toe_filtered <- if (any(goodtoe)) median(si$toe_filtered[goodtoe]) else NA_real_
    ci <- ci + 1L
    compare_rows[[ci]] <- data.frame(
      group_id = cfg$group_id, experiment = cfg$experiment,
      variable = v, series = mode,
      start_year = cfg$start_year, end_year = cfg$end_year,
      n_calendar_years = nrow(m), n_sites_fixed = n,
      n_site_toe_pass_pair_filter = sum(goodtoe),
      site_median_N = medN, regional_N = rg$N,
      N_change_pct = 100*(rg$N/medN - 1),
      site_median_abs_slope = medS, regional_abs_slope = rg$abs_slope,
      abs_slope_change_pct = if (medS > 0) 100*(rg$abs_slope/medS - 1) else NA_real_,
      regional_signed_slope = rg$signed_slope,
      site_mean_signed_slope = mean(signed_slopes),
      site_median_toe_unfiltered = med_toe_raw,
      regional_toe_unfiltered = rg$toe_unfiltered,
      site_median_toe_filtered = med_toe_filtered,
      regional_toe_filtered = rg$toe_filtered,
      toe_change_pct_filtered = if (is.finite(med_toe_filtered) &&
        med_toe_filtered > 0 && is.finite(rg$toe_filtered)) {
        100*(rg$toe_filtered/med_toe_filtered - 1)
      } else NA_real_,
      toe_filter_reason_regional = rg$filter_reason,
      same_sign_as_region_fraction = consistent,
      trend_cancellation_index = cancellation,
      median_pair_distance_km = median(dist),
      max_pair_distance_km = max(dist),
      mean_detrended_pair_r = mean(cors[upper.tri(cors)], na.rm = TRUE),
      mean_baseline_pair_r = mean(basecors[upper.tri(basecors)], na.rm = TRUE),
      stringsAsFactors = FALSE
    )
    qi <- qi + 1L
    qa_rows[[qi]] <- data.frame(
      group_id = cfg$group_id, variable = v, series = mode,
      expected_fixed_sites = n, annual_site_count_min = ncol(m),
      annual_site_count_max = ncol(m),
      number_calendar_years = nrow(m),
      missing_site_year_values = sum(!is.finite(m)),
      actual_regional_baseline_years = Nbase,
      slope_identity_diff_after_rounding =
        abs(rg$signed_slope - mean(si$signed_slope)),
      stringsAsFactors = FALSE
    )
  }
}
comparisons <- do.call(rbind, compare_rows)
correlations <- do.call(rbind, pair_corr_rows)
qa <- do.call(rbind, qa_rows)
save_csv(comparisons, paste0(prefix, "_comparison"))
save_csv(correlations, paste0(prefix, "_site_anomaly_correlations"))
save_csv(qa, paste0(prefix, "_validation"))

# A concise thesis-ready reporting table with UNFILTERED N/S and paired-filtered
# ToE; a missing filtered ToE is reported as NA, never replaced by a small number.
report <- comparisons[, c(
  "group_id", "experiment", "variable", "series", "start_year", "end_year",
  "n_sites_fixed", "n_calendar_years", "n_site_toe_pass_pair_filter",
  "site_median_N", "regional_N", "N_change_pct",
  "site_median_abs_slope", "regional_abs_slope", "abs_slope_change_pct",
  "site_median_toe_filtered", "regional_toe_filtered", "toe_change_pct_filtered",
  "trend_cancellation_index", "mean_detrended_pair_r",
  "toe_filter_reason_regional"
)]
save_csv(report, "53_Table1_spatial_averaging_comparison", tab_dir)

# ---- 6. Figures (base R only; no additional package required) ---------------
# Figure 1. Geographic context (coordinate scatter, not an area-weighted map).
png(file.path(fig_dir, "53_Figure1_spatial_averaging_sites.png"),
    width = 2400, height = 1100, res = 190)
par(mfrow = c(1,2), mar = c(5,5,4,2))
for (reg in c("EU", "NA")) {
  group_main <- if (reg == "EU") "EU_ENF" else "NA_Eastern_DBF"
  group_broad <- if (reg == "EU") "EU_AllForest" else "NA_AllForest"
  d <- panel_rows[panel_rows$group_id == group_broad, , drop = FALSE]
  primary <- d$site_id %in% panels[[group_main]]
  xlim <- if (reg == "EU") c(-13, 27) else c(-125, -65)
  ylim <- if (reg == "EU") c(39, 60) else c(28, 52)
  plot(d$lon, d$lat, type = "n", xlim = xlim, ylim = ylim,
       xlab = "Longitude (degrees)", ylab = "Latitude (degrees)",
       main = if (reg == "EU") "Europe: forest sites" else "North America: forest sites")
  grid(col = "grey90")
  points(d$lon[!primary], d$lat[!primary], pch = 1, cex = 1.5, col = "#a05a2c", lwd = 2)
  points(d$lon[primary], d$lat[primary], pch = 19, cex = 1.45, col = "#17608c")
  text(d$lon, d$lat, d$site_id, pos = 3, cex = .66, offset = .4)
  legend("bottomleft", legend = c("Primary", "Additional in sensitivity"),
         pch = c(19, 1), col = c("#17608c", "#a05a2c"), bty = "n", cex = .85)
}
dev.off()

# Figure 2. Raw site trajectories (grey), raw composite (black), adjusted
# composite (blue): three flux panels per group, exact matched calendar years.
for (j in seq_len(nrow(configs))) {
  cfg <- configs[j, ]
  id <- cfg$group_id
  years <- seq.int(cfg$start_year, cfg$end_year)
  png(file.path(fig_dir, paste0("53_Figure2_", id, "_regional_series.png")),
      width = 1950, height = 1600, res = 190)
  par(mfrow = c(3,1), mar = c(4,5,3,2), oma = c(0,0,2,0))
  for (v in vars) {
    m <- matrices[[paste(id, v, "raw", sep = "|")]]
    raw <- rowMeans(m)
    adj <- rowMeans(matrices[[paste(id,v,"adj",sep = "|")]])
    lim <- range(c(m, raw, adj), finite = TRUE)
    plot(years, raw, type = "n", ylim = lim, xlab = "Year",
         ylab = paste0(v, " (original annual flux units)"),
         main = paste(v, "|", ncol(m), "fixed sites"))
    matlines(years, m, col = "grey80", lty = 1, lwd = .75)
    lines(years, raw, col = "black", lwd = 2.7)
    lines(years, adj, col = "#167ca5", lwd = 2, lty = 2)
    abline(v = years[min(floor(length(years)/2),10)] + .5,
           col = "#a0682f", lty = 3)
    legend("topleft", legend = c("Individual raw sites", "Regional raw", "Regional adjusted"),
           col = c("grey70", "black", "#167ca5"), lty = c(1,1,2),
           lwd = c(1,2.7,2), bty = "n", cex = .78)
  }
  mtext(paste("53 —", id, "|", cfg$start_year, "to", cfg$end_year),
        side = 3, outer = TRUE, line = .4, font = 2)
  dev.off()
}

# Figure 3. Region / site-median ratios. ToE panels use ONLY paired-filtered
# values; missing values are intentionally left blank.
for (mode in modes) {
  d <- comparisons[comparisons$series == mode, , drop = FALSE]
  labs <- paste(d$group_id, d$variable, sep = "\n")
  ratios <- list(
    "Regional N / median site N" = d$regional_N / d$site_median_N,
    "Regional |S| / median site |S|" = d$regional_abs_slope / d$site_median_abs_slope,
    "Regional filtered ToE / median filtered site ToE" =
      d$regional_toe_filtered / d$site_median_toe_filtered
  )
  png(file.path(fig_dir, paste0("53_Figure3_", toupper(mode), "_metric_ratios.png")),
      width = 2400, height = 1780, res = 190)
  par(mfrow = c(3,1), mar = c(8,5,3,2))
  for (metric_name in names(ratios)) {
    x <- ratios[[metric_name]]
    x[!is.finite(x)] <- NA_real_
    finite_x <- x[is.finite(x)]
    lim <- if (length(finite_x)) range(c(0, 1, finite_x)) else c(0,2)
    if (diff(lim) == 0) lim <- lim + c(-.1,.1)
    plot(seq_along(x), x, type = "n", ylim = lim, xaxt = "n",
         xlab = "", ylab = "Ratio", main = metric_name)
    abline(h = 1, col = "grey35", lty = 2)
    points(seq_along(x), x, pch = 19, cex = 1.1,
           col = ifelse(d$experiment == "primary", "#17608c", "#a05a2c"))
    axis(1, at = seq_along(x), labels = labs, las = 2, cex.axis = .65)
  }
  dev.off()
}

# Figure 4. Detrended site anomaly correlations (RAW) by group and flux.
cols_corr <- colorRampPalette(c("#2166ac", "white", "#b2182b"))(101)
for (j in seq_len(nrow(configs))) {
  id <- configs$group_id[j]
  png(file.path(fig_dir, paste0("53_Figure4_", id, "_raw_correlations.png")),
      width = 2550, height = 1070, res = 190)
  par(mfrow = c(1,3), mar = c(8,8,4,2), oma = c(0,0,2,0))
  for (v in vars) {
    m <- matrices[[paste(id, v, "raw", sep = "|")]]
    x <- seq_len(nrow(m))
    detrended <- apply(m, 2, function(y) residuals(lm(y ~ x)))
    C <- cor(detrended)
    n <- ncol(C)
    image(seq_len(n), seq_len(n), C[,n:1,drop=FALSE],
          col = cols_corr, zlim = c(-1,1), axes = FALSE,
          xlab = "", ylab = "", main = paste0(v, " — detrended Pearson r"))
    axis(1, at = seq_len(n), labels = colnames(C), las = 2, cex.axis = .68)
    axis(2, at = seq_len(n), labels = rev(rownames(C)), las = 2, cex.axis = .68)
    box()
  }
  mtext(paste("53 —", id, ": full-period annual anomaly correlation"),
        side = 3, outer = TRUE, line = .4, font = 2)
  dev.off()
}

# ---- 7. Run notes and final validation --------------------------------------
notes <- c(
  "53_SPATIAL_AVERAGING_TOE | methodological record",
  "Primary: EU ENF, 2009-2024; eastern NA DBF, 2004-2020.",
  "Sensitivity: broader forest-type composites in EACH REGION'S EXACT PRIMARY YEARS.",
  "All six columns (NEE/GPP/RECO raw & adjusted) required for EVERY SITE/YEAR.",
  "Fixed, equal-weight site membership, no varying denominators; no infilling.",
  "All groups chosen using location, IGBP, data availability, not ToE results.",
  "Regional composite is a multi-site annual index, NOT area-weighted regional carbon budget.",
  "Method A: source(CODE/calculate_toe_function.R); first min(floor(n/2),10) baseline years.",
  "150-year filter: paired raw & adjusted ToE invalid if either >150.",
  "Additionally report only complete ToE pairs if source returns nonfinite ToE.",
  "N and slopes are not filtered; ToE filtered and unfiltered are BOTH in audit files.",
  "Site N, |S|, ToE are MEDIANS of site-level metrics; regional metric from rowMeans time series.",
  "Median site ToE is NOT equal to 2*median(N)/median(|S|).",
  "Filtered site-ToE medians can contain fewer sites than the fixed composite; the",
  "count is explicitly reported. Never interpret this as matched filtered panels.",
  "Trends can cancel; report signed slopes and cancellation index alongside ToE.",
  "Detrended full-period Pearson r measures interannual co-variability, not causation.",
  "Comparing primary vs broad can test spatial-composition sensitivity, NOT a",
  "clean spatial-scale causal effect because forest composition changes too.",
  "This is an estimated-ToE sensitivity experiment, NOT earlier real-time detection."
)
writeLines(notes, file.path(tab_dir, "53_spatial_averaging_method_notes.txt"))

log_lines <- c(
  paste("Script: 53_spatial_averaging_toe.R | run", as.character(Sys.time())),
  paste("Root:", root), paste("Metadata:", metadata_file),
  paste("Annual series files:", length(files)),
  paste("Eligible forest-site files:", nrow(forest_meta)),
  "", "FIXED PANELS:",
  vapply(configs$group_id, function(id) {
    z <- configs[configs$group_id == id, ]
    paste(id, z$start_year, z$end_year, length(panels[[id]]),
          paste(panels[[id]], collapse = ","), sep = " | ")
  }, character(1)),
  "", "Pair-filter outcomes (site-level):",
  capture.output(print(with(site_metrics[site_metrics$entity == "site", ],
                            table(group_id, series, filter_reason)))),
  "", "Regression QA:",
  capture.output(print(qa, row.names = FALSE)),
  "", notes
)
writeLines(log_lines, file.path(log_dir, "53_spatial_averaging_analysis_log.txt"))

message("\nDONE — Script 53. No existing script, raw input, or earlier result overwritten.")
message("DATA_OUTPUT: 53_spatial_averaging_*.csv")
message("TABLES: 53_Table1_spatial_averaging_comparison.csv")
message("FIGURES: 53_Figure1/2/3/4_*.png")
message("LOGS: 53_spatial_averaging_analysis_log.txt")
print(report[, c("group_id", "variable", "series", "n_sites_fixed",
                 "site_median_N", "regional_N", "site_median_toe_filtered",
                 "regional_toe_filtered")], row.names = FALSE)
