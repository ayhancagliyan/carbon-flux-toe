# Test all eligible tower combinations.

rm(list = ls())
options(stringsAsFactors = FALSE)

# ---- 1. Approved project paths ----------------------------------------------
root <- getwd()
code_dir   <- file.path(root, "CODE")
series_dir <- file.path(root, "DATA_INTERMEDIATE", "adjusted_series")
out_dir    <- file.path(root, "DATA_OUTPUT")
table_dir  <- file.path(root, "TABLES")
figure_dir <- file.path(root, "FIGURES")
log_dir    <- file.path(root, "LOGS")

for (dd in c(out_dir, table_dir, figure_dir, log_dir)) {
  dir.create(dd, recursive = TRUE, showWarnings = FALSE)
}

source_file <- file.path(code_dir, "calculate_toe_function.R")
panel_file  <- file.path(out_dir, "53_spatial_averaging_panel_sites.csv")
metric_file <- file.path(out_dir, "53_spatial_averaging_site_and_region_metrics.csv")
comp_file   <- file.path(out_dir, "53_spatial_averaging_comparison.csv")

for (ff in c(source_file, panel_file, metric_file, comp_file)) {
  if (!file.exists(ff)) stop("Required Script 53 input is missing: ", ff)
}
if (!dir.exists(series_dir)) stop("Missing adjusted_series folder: ", series_dir)
source(source_file)
if (!exists("calculate_toe", mode = "function")) {
  stop("calculate_toe() not found in existing source function")
}

prefix <- "55_spatial_subset"
fluxes <- c("NEE", "GPP", "RECO")
modes  <- c("raw", "adj")
flux_cols <- as.vector(outer(fluxes, modes, paste, sep = "_"))

save_csv <- function(x, name, dir = out_dir) {
  ff <- file.path(dir, paste0(name, ".csv"))
  write.csv(x, ff, row.names = FALSE, na = "")
  message("Saved: ", ff)
}

# ---- 2. Lock exact 53 panels and inventory ----------------------------------
site_panel <- read.csv(panel_file, stringsAsFactors = FALSE)
ref_metrics <- read.csv(metric_file, stringsAsFactors = FALSE)
ref_comp <- read.csv(comp_file, stringsAsFactors = FALSE)

need_panel <- c("group_id", "experiment", "site_id", "start_year", "end_year",
                "lat", "lon", "igbp")
need_metrics <- c("group_id", "entity", "site_id", "variable", "series",
                  "N", "signed_slope", "toe_unfiltered", "toe_filtered",
                  "filter_reason", "baseline_years", "valid_years")
need_comp <- c("group_id", "variable", "series", "n_sites_fixed",
               "regional_N", "regional_signed_slope", "regional_toe_unfiltered",
               "regional_toe_filtered", "toe_filter_reason_regional")
for (check in list(
  list(df = site_panel, cols = need_panel, who = "53 panel"),
  list(df = ref_metrics, cols = need_metrics, who = "53 metrics"),
  list(df = ref_comp, cols = need_comp, who = "53 comparison")
)) {
  absent <- setdiff(check$cols, names(check$df))
  if (length(absent)) stop(check$who, " missing fields: ", paste(absent, collapse = ", "))
}
if (anyDuplicated(paste(site_panel$group_id, site_panel$site_id, sep = "|"))) {
  stop("Duplicate group/site rows in Script 53 panel file")
}

config <- data.frame(
  group_id = c("EU_ENF", "NA_Eastern_DBF", "EU_AllForest", "NA_AllForest"),
  experiment = c("primary", "primary", "sensitivity", "sensitivity"),
  start_year = c(2009L, 2004L, 2009L, 2004L),
  end_year = c(2024L, 2020L, 2024L, 2020L),
  n_sites = c(5L, 5L, 7L, 9L)
)
if (!setequal(site_panel$group_id, config$group_id)) {
  stop("Group names differ from approved Script 53 output")
}

panel_sites <- list()
for (j in seq_len(nrow(config))) {
  cfg <- config[j, ]
  p <- site_panel[site_panel$group_id == cfg$group_id, , drop = FALSE]
  if (nrow(p) != cfg$n_sites || any(p$start_year != cfg$start_year) ||
      any(p$end_year != cfg$end_year) || any(p$experiment != cfg$experiment)) {
    stop("Panel definition differs from Script 53: ", cfg$group_id)
  }
  if (any(!is.finite(p$lat) | !is.finite(p$lon))) {
    stop("Missing geographic coordinates in Script 53 panel: ", cfg$group_id)
  }
  panel_sites[[cfg$group_id]] <- p$site_id
}
expected_eu <- c("BE-Bra", "CZ-BK1", "DE-Obe", "DE-Tha", "NL-Loo")
expected_na <- c("CA-Cbo", "US-Bar", "US-Ha1", "US-MMS", "US-MOz")
if (!setequal(panel_sites$EU_ENF, expected_eu) ||
    !setequal(panel_sites$NA_Eastern_DBF, expected_na) ||
    !all(expected_eu %in% panel_sites$EU_AllForest) ||
    !all(expected_na %in% panel_sites$NA_AllForest)) {
  stop("A primary panel is different from the scientifically approved site lists")
}
if (any(site_panel$igbp[site_panel$group_id == "EU_ENF"] != "ENF") ||
    any(site_panel$igbp[site_panel$group_id == "NA_Eastern_DBF"] != "DBF")) {
  stop("One of the main panels contains an unexpected forest type")
}

# ---- 3. Read every raw annual input, with actual matched YEAR values --------
all_site_ids <- unique(site_panel$site_id)
load_site <- function(id) {
  ff <- file.path(series_dir, paste0(id, "_adjusted_series.csv"))
  if (!file.exists(ff)) stop("Missing annual site series: ", ff)
  dd <- read.csv(ff, stringsAsFactors = FALSE)
  missing_columns <- setdiff(c("YEAR", flux_cols), names(dd))
  if (length(missing_columns)) {
    stop("Missing fields for ", id, ": ", paste(missing_columns, collapse = ", "))
  }
  dd$YEAR <- suppressWarnings(as.integer(as.character(dd$YEAR)))
  if (anyNA(dd$YEAR) || anyDuplicated(dd$YEAR)) stop("Invalid YEAR in ", ff)
  dd <- dd[order(dd$YEAR), , drop = FALSE]
  for (col in flux_cols) {
    dd[[col]] <- suppressWarnings(as.numeric(dd[[col]]))
    dd[[col]][!is.finite(dd[[col]]) | dd[[col]] <= -9990] <- NA_real_
  }
  dd
}
annual_by_site <- setNames(lapply(all_site_ids, load_site), all_site_ids)

# ---- 4. Original function, paired filter, and geographic functions ----------
metric <- function(y) {
  if (length(y) < 12L || any(!is.finite(y))) {
    stop("A subset input series has missing/nonfinite values or is too short")
  }
  z <- calculate_toe(as.numeric(y))
  data.frame(
    N = as.numeric(z$baseline_noise),
    signed_slope = as.numeric(z$slope_A),
    abs_slope = abs(as.numeric(z$slope_A)),
    toe_unfiltered = as.numeric(z$ToE_A),
    p_value_OLS = as.numeric(z$p_value_A),
    baseline_years = as.integer(z$baseline_years),
    valid_years = as.integer(z$valid_years),
    warnings = paste(z$warnings, collapse = ";"),
    stringsAsFactors = FALSE
  )
}

paired_filter <- function(raw_toe, adj_toe) {
  tt <- c(raw_toe, adj_toe)
  if (any(is.finite(tt) & tt > 150)) return("raw_or_adj_gt150")
  if (any(!is.finite(tt))) return("nonfinite_pair")
  "retained"
}

same_numeric <- function(a, b, tol = 0.011) {
  if (length(a) != 1L || length(b) != 1L) return(FALSE)
  if (is.na(a) && is.na(b)) return(TRUE)
  is.finite(a) && is.finite(b) && abs(a - b) <= tol
}

safe_median <- function(x) {
  xx <- x[is.finite(x)]
  if (!length(xx)) NA_real_ else median(xx)
}
safe_quantile <- function(x, probability) {
  xx <- x[is.finite(x)]
  if (!length(xx)) NA_real_ else unname(quantile(xx, probs = probability, names = FALSE))
}
safe_mean <- function(x) {
  xx <- x[is.finite(x)]
  if (!length(xx)) NA_real_ else mean(xx)
}
safe_pct <- function(numerator, denominator) {
  if (denominator <= 0) NA_real_ else 100 * numerator / denominator
}

haversine_km <- function(lat1, lon1, lat2, lon2) {
  rad <- pi / 180  # pi is the mathematical constant; no variable named 'pi'
  dlat <- (lat2 - lat1) * rad
  dlon <- (lon2 - lon1) * rad
  a <- sin(dlat / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin(dlon / 2)^2
  2 * 6371 * asin(pmin(1, sqrt(pmax(0, a))))
}

# ---- 5. Construct common-year site matrices; cache site metrics -------------
series_matrices <- list()
site_metrics <- list()

for (j in seq_len(nrow(config))) {
  cfg <- config[j, ]
  id <- cfg$group_id
  sites <- panel_sites[[id]]
  years <- seq.int(cfg$start_year, cfg$end_year)
  for (v in fluxes) {
    site_metrics[[paste(id, v, sep = "|")]] <- list()
    for (mode in modes) {
      column <- paste0(v, "_", mode)
      mat <- vapply(sites, function(s) {
        dd <- annual_by_site[[s]]
        pos <- match(years, dd$YEAR)
        if (anyNA(pos)) stop("Missing common YEAR in ", id, "/", s)
        dd[[column]][pos]
      }, numeric(length(years)))
      if (is.null(dim(mat))) mat <- matrix(mat, ncol = 1L)
      rownames(mat) <- as.character(years)
      colnames(mat) <- sites
      if (!all(is.finite(mat))) {
        stop("Missing flux observation in locked panel: ", id, "/", v, "/", mode)
      }
      series_matrices[[paste(id, v, mode, sep = "|")]] <- mat
      sm <- do.call(rbind, lapply(sites, function(s) {
        cbind(data.frame(site_id = s, stringsAsFactors = FALSE), metric(mat[, s]))
      }))
      sm$series <- mode
      site_metrics[[paste(id, v, sep = "|")]][[mode]] <- sm
    }
    # Pair-filtered site ToE as in Scripts 53/54; n_sites not modified.
    pair <- site_metrics[[paste(id, v, sep = "|")]]
    for (s in sites) {
      rr <- pair$raw$toe_unfiltered[pair$raw$site_id == s]
      aa <- pair$adj$toe_unfiltered[pair$adj$site_id == s]
      reason <- paired_filter(rr, aa)
      for (mode in modes) {
        ix <- which(pair[[mode]]$site_id == s)
        pair[[mode]]$filter_reason[ix] <- reason
        pair[[mode]]$toe_filtered[ix] <- if (reason == "retained") {
          pair[[mode]]$toe_unfiltered[ix]
        } else NA_real_
      }
    }
    site_metrics[[paste(id, v, sep = "|")]] <- pair
  }
}

# Site-level audit: compare the original ToE function against Script 53 on
# every individual site / group / flux / mode before enumerating subsets.
for (j in seq_len(nrow(config))) for (v in fluxes) for (mode in modes) {
  id <- config$group_id[j]
  sm <- site_metrics[[paste(id, v, sep = "|")]][[mode]]
  for (r in seq_len(nrow(sm))) {
    ref <- ref_metrics[
      ref_metrics$group_id == id & ref_metrics$variable == v &
      ref_metrics$series == mode & ref_metrics$entity == "site" &
      ref_metrics$site_id == sm$site_id[r], , drop = FALSE]
    if (nrow(ref) != 1L) stop("Missing/duplicated Script 53 site metric: ", id)
    if (!same_numeric(sm$N[r], ref$N, 0.00011) ||
        !same_numeric(sm$signed_slope[r], ref$signed_slope, 0.00011) ||
        !same_numeric(sm$toe_unfiltered[r], ref$toe_unfiltered, 0.011) ||
        !same_numeric(sm$toe_filtered[r], ref$toe_filtered, 0.011) ||
        !identical(sm$filter_reason[r], ref$filter_reason) ||
        sm$baseline_years[r] != ref$baseline_years ||
        sm$valid_years[r] != ref$valid_years) {
      stop("Script 55 site metrics do not match Script 53 for: ",
           paste(id, v, mode, sm$site_id[r], sep = "/"))
    }
  }
}

# ---- 6. Complete enumeration of ALL subsets, by group ----------------------
results <- list()
validation <- list()
ridx <- 0L
vidx <- 0L

for (j in seq_len(nrow(config))) {
  cfg <- config[j, ]
  group <- cfg$group_id
  sites <- panel_sites[[group]]
  nsites <- length(sites)
  # Correct lookup must be group-specific: a tower may appear in both
  # the primary and broad groups.
  loc <- site_panel[match(paste(group, sites, sep = "|"),
                          paste(site_panel$group_id, site_panel$site_id, sep = "|")),
                    , drop = FALSE]
  if (anyNA(loc$lat) || anyNA(loc$lon)) stop("Missing geographic site positions")
  D <- matrix(0, nsites, nsites, dimnames = list(sites, sites))
  for (a in seq_len(nsites - 1L)) {
    for (b in seq.int(a + 1L, nsites)) {
      D[a, b] <- haversine_km(loc$lat[a], loc$lon[a], loc$lat[b], loc$lon[b])
      D[b, a] <- D[a, b]
    }
  }
  if (any(!is.finite(D)) || any(D < 0) || max(D) > 20040) {
    stop("Invalid Haversine distance for ", group)
  }
  message("\n55 processing ", group, ": ", nsites, " sites, ",
          cfg$start_year, "-", cfg$end_year)

  for (k in seq.int(2L, nsites)) {
    choices <- combn(sites, k, simplify = FALSE)
    if (length(choices) != choose(nsites, k)) stop("combn count mismatch")
    for (members in choices) {
      # A sorted membership signature is stable across nested groups.
      members <- sort(members)
      n <- length(members)
      dd <- D[members, members, drop = FALSE]
      pair_d <- dd[upper.tri(dd)]
      med_distance <- median(pair_d)
      max_distance <- max(pair_d)
      signature <- paste(cfg$start_year, cfg$end_year,
                         paste(members, collapse = ";"), sep = "|")

      for (v in fluxes) {
        sitem <- site_metrics[[paste(group, v, sep = "|")]]
        site_idx <- match(members, sitem$raw$site_id)
        if (anyNA(site_idx)) stop("Site matrix membership mismatch")
        per_mode <- list()
        for (mode in modes) {
          mat <- series_matrices[[paste(group, v, mode, sep = "|")]][, members, drop = FALSE]
          if (ncol(mat) != n || any(!is.finite(mat))) stop("Subset is incomplete")
          reg <- rowMeans(mat)
          met <- metric(reg)
          # Exact year-matching and OLS linearity checks before rounding.
          exact_reg_s <- unname(coef(lm(reg ~ seq_along(reg)))[2])
          exact_sites_s <- vapply(seq_len(ncol(mat)), function(t) {
            unname(coef(lm(mat[, t] ~ seq_len(nrow(mat))))[2])
          }, numeric(1))
          slope_error <- abs(exact_reg_s - mean(exact_sites_s))
          if (!is.finite(slope_error) || slope_error > 1e-8) {
            stop("Regional OLS mean identity failed: ", signature, " ", v, " ", mode)
          }
          exact_N <- sd(reg[seq_len(min(floor(length(reg) / 2L), 10L))])
          if (abs(exact_N - met$N) > 0.000055) {
            stop("Original-function baseline N differs from exact N")
          }
          if (abs(exact_reg_s - met$signed_slope) > 0.000055) {
            stop("Original-function OLS slope differs from exact slope")
          }
          s <- sitem[[mode]][site_idx, , drop = FALSE]
          signed_slopes <- s$signed_slope
          abs_sum <- sum(abs(signed_slopes))
          # 1 means no sign cancellation; ~0 means strong cancellation.
          cancel <- if (abs_sum > 0) abs(sum(signed_slopes)) / abs_sum else NA_real_
          same_sign <- if (met$signed_slope != 0) {
            mean(sign(signed_slopes) == sign(met$signed_slope))
          } else NA_real_
          site_med_toe <- safe_median(s$toe_filtered)
          n_site_filtered <- sum(is.finite(s$toe_filtered))
          medN <- median(s$N)
          medS <- median(s$abs_slope)
          per_mode[[mode]] <- data.frame(
            group_id = group, experiment = cfg$experiment,
            variable = v, series = mode,
            start_year = cfg$start_year, end_year = cfg$end_year,
            n_years = cfg$end_year - cfg$start_year + 1L,
            n_sites = n, n_group_sites = nsites,
            site_ids = paste(members, collapse = ";"),
            unique_panel_key = signature,
            median_distance_km = med_distance,
            max_distance_km = max_distance,
            regional_N = met$N,
            median_site_N = medN,
            N_reduction_pct = if (is.finite(medN) && medN > 0) {
              100 * (1 - met$N / medN)
            } else NA_real_,
            signed_regional_slope = met$signed_slope,
            abs_regional_slope = met$abs_slope,
            median_site_abs_slope = medS,
            slope_preservation_ratio = if (medS > 0) met$abs_slope / medS else NA_real_,
            trend_cancellation_index = cancel,
            same_sign_fraction = same_sign,
            regional_p_value_OLS = met$p_value_OLS,
            regional_toe_unfiltered = met$toe_unfiltered,
            regional_toe_filtered = NA_real_,  # paired rule assigned below
            n_site_toe_filter = n_site_filtered,
            site_median_toe_filtered = site_med_toe,
            toe_reduction_pct = NA_real_,
            filter_reason = NA_character_,
            slope_identity_abs_error = slope_error,
            regional_warnings = met$warnings,
            stringsAsFactors = FALSE
          )
        }
        reason <- paired_filter(per_mode$raw$regional_toe_unfiltered,
                                per_mode$adj$regional_toe_unfiltered)
        for (mode in modes) {
          z <- per_mode[[mode]]
          z$filter_reason <- reason
          z$regional_toe_filtered <- if (reason == "retained") {
            z$regional_toe_unfiltered
          } else NA_real_
          if (is.finite(z$site_median_toe_filtered) &&
              is.finite(z$regional_toe_filtered) &&
              z$site_median_toe_filtered > 0) {
            z$toe_reduction_pct <- 100 * (1 - z$regional_toe_filtered /
                                           z$site_median_toe_filtered)
          }
          ridx <- ridx + 1L
          results[[ridx]] <- z
        }
      }
    }
    message("  k=", k, " | ", length(choices), " subsets")
  }
}
all_results <- do.call(rbind, results)
rownames(all_results) <- NULL
expected_count <- sum(vapply(config$n_sites, function(n) sum(choose(n, 2:n)), numeric(1)))
if (nrow(all_results) != expected_count * length(fluxes) * length(modes)) {
  stop("Unexpected total number of group/flux/mode subset calculations")
}
if (nrow(all_results) != 4044L || expected_count != 674L) {
  stop("Expected 674 group subsets and 4,044 results, given approved panels")
}

# The same 52 nested primary subsets appear in broader panels. Count both
# within-group results and unique site/year panels; never call them independent.
subset_labels <- unique(all_results[, c("group_id", "unique_panel_key"), drop = FALSE])
unique_labels <- subset_labels[!duplicated(subset_labels$unique_panel_key), , drop = FALSE]
if (nrow(unique_labels) != 622L || nrow(subset_labels) != 674L) {
  stop("Expected 622 unique site/year subsets nested in 674 group subsets")
}
unique_networks <- all_results[
  !duplicated(paste(all_results$unique_panel_key, all_results$variable,
                    all_results$series, sep = "|")), , drop = FALSE]
if (nrow(unique_networks) != 3732L) {
  stop("Unique panel x flux x mode count should be 3,732")
}

# ---- 7. Full-group equality with the 24 corresponding Script 53 rows -------
full_runs <- all_results[all_results$n_sites == all_results$n_group_sites,
                         , drop = FALSE]
match_records <- list()
mc <- 0L
for (j in seq_len(nrow(config))) for (v in fluxes) for (mode in modes) {
  g <- config$group_id[j]
  row55 <- full_runs[full_runs$group_id == g &
    full_runs$variable == v & full_runs$series == mode, , drop = FALSE]
  row53 <- ref_comp[ref_comp$group_id == g &
    ref_comp$variable == v & ref_comp$series == mode, , drop = FALSE]
  if (nrow(row55) != 1L || nrow(row53) != 1L) {
    stop("Missing full-group row needed for 53/55 validation: ", g, "/", v, "/", mode)
  }
  okN <- same_numeric(row55$regional_N, row53$regional_N, 0.00011)
  okS <- same_numeric(row55$signed_regional_slope, row53$regional_signed_slope, 0.00011)
  okU <- same_numeric(row55$regional_toe_unfiltered, row53$regional_toe_unfiltered, 0.011)
  okF <- same_numeric(row55$regional_toe_filtered, row53$regional_toe_filtered, 0.011)
  okC <- row55$n_sites == row53$n_sites_fixed
  okR <- identical(row55$filter_reason, row53$toe_filter_reason_regional)
  mc <- mc + 1L
  match_records[[mc]] <- data.frame(
    group_id = g, variable = v, series = mode,
    matched_N = okN, matched_signed_slope = okS,
    matched_unfiltered_toe = okU, matched_filtered_toe = okF,
    matched_n_sites = okC, matched_filter_reason = okR,
    toe53_filtered = row53$regional_toe_filtered,
    toe55_filtered = row55$regional_toe_filtered,
    N_abs_diff = abs(row55$regional_N - row53$regional_N),
    signed_slope_abs_diff = abs(row55$signed_regional_slope - row53$regional_signed_slope),
    toe_abs_diff = abs(row55$regional_toe_unfiltered - row53$regional_toe_unfiltered),
    stringsAsFactors = FALSE
  )
  if (!all(c(okN, okS, okU, okF, okC, okR))) {
    stop("55 FULL GROUP does not reproduce Script 53: ", g, " / ", v, " / ", mode)
  }
}
match53 <- do.call(rbind, match_records)

# Paired filter and site/year design QA across ALL subsets.
key_pair <- paste(all_results$group_id, all_results$variable,
                  all_results$site_ids, sep = "|")
pairs <- split(seq_len(nrow(all_results)), key_pair)
if (length(pairs) != 2022L || any(lengths(pairs) != 2L)) {
  stop("Each group-subset-flux must have exactly raw and adjusted rows")
}
for (ii in pairs) {
  z <- all_results[ii, , drop = FALSE]
  if (!setequal(z$series, modes) || length(unique(z$filter_reason)) != 1L ||
      (z$filter_reason[1] == "retained" && any(!is.finite(z$regional_toe_filtered))) ||
      (z$filter_reason[1] != "retained" && any(is.finite(z$regional_toe_filtered)))) {
    stop("Paired filter mismatch in subset ", z$site_ids[1])
  }
}

validation <- data.frame(
  check = c("all_53_full_group_matches", "group_subset_count", "all_result_count",
            "unique_site_year_subsets", "unique_flux_mode_results",
            "paired_flux_subset_count", "panel_years_common_and_complete",
            "slope_identity_max_abs_error", "baseline_years"),
  value = as.character(c(nrow(match53), expected_count, nrow(all_results),
    nrow(unique_labels), nrow(unique_networks), length(pairs),
    TRUE, max(all_results$slope_identity_abs_error),
    paste(unique(config$end_year - config$start_year + 1L), collapse = ";"))),
  status = c(rep("PASS", 7),
             if (max(all_results$slope_identity_abs_error) <= 1e-8) "PASS" else "FAIL",
             "PASS")
)

# ---- 8. Site-count summaries: distributions + filter fractions -------------
summary_list <- list()
si <- 0L
for (g in config$group_id) for (v in fluxes) for (mode in modes) {
  sub <- all_results[all_results$group_id == g &
    all_results$variable == v & all_results$series == mode, , drop = FALSE]
  for (k in sort(unique(sub$n_sites))) {
    z <- sub[sub$n_sites == k, , drop = FALSE]
    n <- nrow(z)
    retained <- is.finite(z$regional_toe_filtered)
    comparable <- retained & is.finite(z$site_median_toe_filtered)
    benefit <- comparable & (z$regional_toe_filtered < z$site_median_toe_filtered)
    si <- si + 1L
    summary_list[[si]] <- data.frame(
      group_id = g,
      experiment = z$experiment[1], variable = v, series = mode,
      start_year = z$start_year[1], end_year = z$end_year[1],
      n_sites = k, n_combinations = n,
      n_retained = sum(retained),
      n_gt150_paired = sum(z$filter_reason == "raw_or_adj_gt150"),
      n_nonfinite_paired = sum(z$filter_reason == "nonfinite_pair"),
      pct_retained = safe_pct(sum(retained), n),
      pct_filtered = safe_pct(sum(!retained), n),
      n_with_filtered_site_median_and_region = sum(comparable),
      n_region_shorter_than_site_median = sum(benefit),
      pct_region_shorter_among_comparable = safe_pct(sum(benefit), sum(comparable)),
      median_N = median(z$regional_N),
      N_q25 = safe_quantile(z$regional_N, .25),
      N_q75 = safe_quantile(z$regional_N, .75),
      median_abs_slope = median(z$abs_regional_slope),
      abs_slope_q25 = safe_quantile(z$abs_regional_slope, .25),
      abs_slope_q75 = safe_quantile(z$abs_regional_slope, .75),
      median_N_reduction_pct = safe_median(z$N_reduction_pct),
      pct_N_lower_than_site_median = safe_pct(sum(z$N_reduction_pct > 0,
                                                  na.rm = TRUE),
                                               sum(is.finite(z$N_reduction_pct))),
      median_cancellation_index = safe_median(z$trend_cancellation_index),
      median_toe_filtered = safe_median(z$regional_toe_filtered),
      toe_q25_filtered = safe_quantile(z$regional_toe_filtered, .25),
      toe_q75_filtered = safe_quantile(z$regional_toe_filtered, .75),
      median_toe_unfiltered_finite = safe_median(z$regional_toe_unfiltered),
      median_toe_reduction_pct_among_comparable = safe_median(
        z$toe_reduction_pct[comparable]),
      median_site_toe_among_comparable = safe_median(
        z$site_median_toe_filtered[comparable]),
      median_max_pair_distance_km = median(z$max_distance_km),
      median_pair_distance_km = median(z$median_distance_km),
      stringsAsFactors = FALSE
    )
  }
}
summary_by_k <- do.call(rbind, summary_list)
rownames(summary_by_k) <- NULL

# ---- 9. Most geographically compact subset of each size (NOT optimized ToE)
compact_rows <- list()
ci <- 0L
for (g in config$group_id) {
  z_group <- all_results[all_results$group_id == g &
    all_results$variable == "NEE" & all_results$series == "raw", , drop = FALSE]
  for (k in sort(unique(z_group$n_sites))) {
    z <- z_group[z_group$n_sites == k, , drop = FALSE]
    # Minimize the maximum inter-tower distance, then median distance.
    # Remaining ties are broken alphabetically by site list.
    ord <- order(z$max_distance_km, z$median_distance_km, z$site_ids)
    chosen <- z$site_ids[ord[1]]
    chosen_rows <- all_results[
      all_results$group_id == g & all_results$n_sites == k &
      all_results$site_ids == chosen, , drop = FALSE]
    if (nrow(chosen_rows) != length(fluxes) * length(modes)) {
      stop("Compact site subset has missing RAW/ADJ or flux results")
    }
    for (r in seq_len(nrow(chosen_rows))) {
      ci <- ci + 1L
      compact_rows[[ci]] <- chosen_rows[r, , drop = FALSE]
    }
  }
}
compact <- do.call(rbind, compact_rows)
rownames(compact) <- NULL

# ---- 10. Save ALL audit outputs and simple reporting tables -----------------
save_csv(all_results, paste0(prefix, "_all_combinations"))
save_csv(summary_by_k, paste0(prefix, "_summary_by_site_count"))
save_csv(compact, paste0(prefix, "_compact_networks"))
save_csv(unique_networks, paste0(prefix, "_unique_networks"))
save_csv(match53, paste0(prefix, "_full_group_53_audit"))
save_csv(validation, paste0(prefix, "_validation"))

primary_raw <- summary_by_k[summary_by_k$experiment == "primary" &
                              summary_by_k$series == "raw", , drop = FALSE]
broad_raw <- summary_by_k[summary_by_k$experiment == "sensitivity" &
                            summary_by_k$series == "raw", , drop = FALSE]
columns_short <- c("group_id", "variable", "n_sites", "n_combinations",
                   "n_retained", "pct_filtered", "median_N",
                   "median_N_reduction_pct", "median_abs_slope",
                   "median_cancellation_index", "median_toe_filtered",
                   "toe_q25_filtered", "toe_q75_filtered",
                   "pct_region_shorter_among_comparable")
save_csv(primary_raw[, columns_short], "55_Table1_primary_RAW_by_site_count", table_dir)
save_csv(broad_raw[, columns_short], "55_Table2_allforest_RAW_by_site_count", table_dir)
save_csv(compact[compact$series == "raw", c(
  "group_id", "variable", "n_sites", "site_ids", "max_distance_km",
  "median_distance_km", "regional_N", "signed_regional_slope",
  "trend_cancellation_index", "regional_toe_unfiltered",
  "regional_toe_filtered", "filter_reason")],
  "55_Table3_compact_networks_RAW", table_dir)

# ---- 11. Figures (base R only; reproducible on a regular Windows R install) -
var_colors <- c(NEE = "#17608c", GPP = "#22826f", RECO = "#a05a2c")
add_band <- function(x, low, high, col = "grey85") {
  good <- is.finite(x) & is.finite(low) & is.finite(high)
  if (sum(good) >= 2L) {
    polygon(c(x[good], rev(x[good])), c(low[good], rev(high[good])),
            col = col, border = NA)
  }
}
plot_metric <- function(sub, var, field, low_field, high_field,
                        y_label, chart_title, color) {
  z <- sub[sub$variable == var, , drop = FALSE]
  z <- z[order(z$n_sites), , drop = FALSE]
  y <- z[[field]]; low <- z[[low_field]]; high <- z[[high_field]]
  rng <- range(c(0, y, low, high), finite = TRUE)
  if (!all(is.finite(rng)) || diff(rng) == 0) rng <- c(0, 1)
  rng[2] <- rng[2] * 1.10
  plot(z$n_sites, y, type = "n", xlim = range(z$n_sites), ylim = rng,
       xaxt = "n", xlab = "Number of sites", ylab = y_label,
       main = chart_title, cex.main = .92)
  axis(1, at = z$n_sites)
  grid(col = "grey92", lty = 1)
  add_band(z$n_sites, low, high, "grey86")
  lines(z$n_sites, y, col = color, lwd = 2.7, type = "b", pch = 19)
  if (any(!is.finite(y))) {
    legend("topright", legend = "All ToEs filtered at some k",
           bty = "n", cex = .6, text.col = "grey45")
  }
}

# Fig 1: median (and interquartile band) N, |S|, filtered ToE for each flux.
for (g in config$group_id) for (mode in modes) {
  sub <- summary_by_k[summary_by_k$group_id == g &
                        summary_by_k$series == mode, , drop = FALSE]
  png(file.path(figure_dir,
                paste0("55_Figure1_", g, "_", toupper(mode), "_N_S_ToE.png")),
      width = 2900, height = 2500, res = 220)
  par(mfrow = c(3, 3), mar = c(4.3, 4.6, 3.0, 1.2),
      oma = c(0, 0, 2.5, 0))
  for (v in fluxes) {
    col <- var_colors[[v]]
    plot_metric(sub, v, "median_N", "N_q25", "N_q75",
                "Regional N", paste(v, "| variability"), col)
    plot_metric(sub, v, "median_abs_slope", "abs_slope_q25", "abs_slope_q75",
                "Regional |S|", paste(v, "| slope magnitude"), col)
    plot_metric(sub, v, "median_toe_filtered", "toe_q25_filtered", "toe_q75_filtered",
                "Filtered ToE (years)", paste(v, "| estimated ToE"), col)
  }
  mtext(paste("55 subset sensitivity |", g, "|", toupper(mode),
              "| line = median, band = IQR"),
        side = 3, outer = TRUE, line = .6, font = 2, cex = 1.15)
  dev.off()
}

# Fig 2: filtering fraction and paired-ToE benefit; no unsupported significance.
for (g in config$group_id) for (mode in modes) {
  sub <- summary_by_k[summary_by_k$group_id == g &
                        summary_by_k$series == mode, , drop = FALSE]
  png(file.path(figure_dir,
                paste0("55_Figure2_", g, "_", toupper(mode),
                       "_retention_benefit.png")),
      width = 2700, height = 1560, res = 220)
  par(mfrow = c(2, 3), mar = c(4.8, 4.6, 3, 1.3), oma = c(0,0,2.5,0))
  for (measurement in c("pct_retained", "pct_region_shorter_among_comparable")) {
    for (v in fluxes) {
      z <- sub[sub$variable == v, , drop = FALSE]
      z <- z[order(z$n_sites), , drop = FALSE]
      plot(z$n_sites, z[[measurement]], type = "b", pch = 19, lwd = 2.5,
           col = var_colors[[v]], ylim = c(0, 100), xaxt = "n",
           xlab = "Number of sites", ylab = "Percent (%)",
           main = paste(v, if (measurement == "pct_retained")
             "| paired-ToE retained" else "| regional ToE shorter"),
           cex.main = .87)
      axis(1, at = z$n_sites)
      grid(col = "grey93")
      if (measurement == "pct_region_shorter_among_comparable") {
        mtext("Among retained + comparable subsets", side = 3,
              line = .2, cex = .63, col = "grey40")
      }
    }
  }
  mtext(paste("55 coverage/benefit |", g, "|", toupper(mode),
              "| subsets are NOT independent"),
        side = 3, outer = TRUE, line = .5, font = 2, cex = 1.1)
  dev.off()
}

# Fig 3: geographically MOST COMPACT subset (location-based) vs all-subset
# median ToE, with both RAW and ADJ; excluded compact cases shown at y=150.
for (g in config$group_id) {
  png(file.path(figure_dir,
                paste0("55_Figure3_", g, "_compact_vs_all.png")),
      width = 2650, height = 2150, res = 210)
  par(mfrow = c(3, 2), mar = c(4.6, 4.9, 3, 1.2), oma = c(0,0,2.3,0))
  for (v in fluxes) for (mode in modes) {
    s <- summary_by_k[summary_by_k$group_id == g &
                        summary_by_k$variable == v &
                        summary_by_k$series == mode, , drop = FALSE]
    s <- s[order(s$n_sites), , drop = FALSE]
    cpt <- compact[compact$group_id == g & compact$variable == v &
                     compact$series == mode, , drop = FALSE]
    cpt <- cpt[order(cpt$n_sites), , drop = FALSE]
    upper <- range(c(0, s$median_toe_filtered, s$toe_q75_filtered,
                     cpt$regional_toe_filtered, 150), finite = TRUE)[2]
    upper <- max(160, upper * 1.03)
    plot(s$n_sites, s$median_toe_filtered, type = "n", xaxt = "n",
         ylim = c(0, upper), xlab = "Number of sites", ylab = "Estimated ToE (yr)",
         main = paste(v, "|", toupper(mode)), cex.main = .92)
    axis(1, at = s$n_sites)
    grid(col = "grey92")
    lines(s$n_sites, s$median_toe_filtered, type = "b",
          pch = 19, col = "#17608c", lwd = 2.5)
    lines(cpt$n_sites, cpt$regional_toe_filtered, type = "b",
          pch = 17, col = "#bd653b", lwd = 2.2)
    bad <- !is.finite(cpt$regional_toe_filtered)
    if (any(bad)) points(cpt$n_sites[bad], rep(150, sum(bad)),
                         pch = 4, col = "#bd653b", cex = 1.5, lwd = 2.2)
    if (v == "NEE" && mode == "raw") {
      legend("topright", legend = c("All-subset median (retained)",
                                     "Smallest max-distance subset", "Filtered compact subset (X at 150)"),
             col = c("#17608c", "#bd653b", "#bd653b"),
             pch = c(19, 17, 4), lty = c(1,1,NA),
             lwd = c(2.5, 2.2, NA), bty = "n", cex = .64)
    }
  }
  mtext(paste("55 |", g, "| spatially compact selections are NOT ToE-selected"),
        outer = TRUE, side = 3, line = .4, font = 2)
  dev.off()
}

# Fig 4: all-subset spatial spread vs filtered ToE, points colored by k.
for (g in config$group_id) {
  sub <- all_results[all_results$group_id == g &
                       all_results$series == "raw", , drop = FALSE]
  Nfull <- max(sub$n_group_sites)
  colors_k <- setNames(hcl.colors(Nfull - 1L, palette = "YlOrRd", rev = TRUE),
                       2:Nfull)
  png(file.path(figure_dir,
                paste0("55_Figure4_", g, "_distance_vs_ToE_RAW.png")),
      width = 2900, height = 1150, res = 205)
  par(mfrow = c(1,3), mar = c(4.8, 5, 3, 1.2), oma = c(0,0,2.5,0))
  for (v in fluxes) {
    z <- sub[sub$variable == v, , drop = FALSE]
    good <- is.finite(z$regional_toe_filtered)
    xmax <- max(z$max_distance_km)
    ymax <- max(c(150, z$regional_toe_filtered[good]), na.rm = TRUE) * 1.04
    plot(z$max_distance_km[good], z$regional_toe_filtered[good],
         xlim = c(0, xmax * 1.06), ylim = c(0, ymax), pch = 19,
         col = unname(colors_k[as.character(z$n_sites[good])]), cex = .9,
         xlab = "Maximum distance within subset (km)",
         ylab = "Filtered regional ToE (yr)", main = v)
    grid(col = "grey92")
    if (any(!good)) {
      points(z$max_distance_km[!good], rep(150, sum(!good)), pch = 4,
             col = "grey30", cex = .95)
    }
    legend("topright", legend = c(paste0("k=", names(colors_k)), "Filtered (X at 150)"),
           pch = c(rep(19, length(colors_k)), 4),
           col = c(unname(colors_k), "grey30"),
           bty = "n", cex = .63, ncol = 2)
  }
  mtext(paste("55 |", g,
              "| distance association is descriptive; no causal inference"),
        outer = TRUE, side = 3, line = .5, font = 2)
  dev.off()
}

# ---- 12. Transparent methodological notes and execution log ----------------
method_notes <- c(
  "55_SPATIAL_SUBSET_NETWORK_SENSITIVITY | methodological notes",
  "Extension of Script 53 (original site averaging) and 54 (LOSO).",
  "Group memberships and calendar windows read from Script 53, not re-optimized.",
  "Primary: 5 EU ENF sites (2009-2024), 5 eastern NA DBF sites (2004-2020).",
  "Sensitivity: 7 EU all-forest (2009-2024), 9 NA all-forest (2004-2020).",
  "ALL possible subsets k=2..N; 674 group subsets, 622 unique year/site subsets.",
  "4,044 group/flux/mode rows, 3,732 unique year/site/flux/mode rows.",
  "Nested groups overlap; combination records are NOT independent samples.",
  "Annual site-level values are RE-READ from adjusted_series; summaries are not",
  "substitutes for raw annual data. No temporal smoothing in Script 55.",
  "Fixed equal-weight site panel within every subset and same exact calendar years.",
  "All 6 variable/mode columns must be nonmissing for every site/year.",
  "Original calculate_toe_function.R retained unchanged (capped Method A).",
  "ToE = 2N/|S|; first 8 years baseline for both 16/17-year windows.",
  "If raw OR adjusted ToE >150, both filtered ToEs are NA.",
  "Nonfinite pair also excluded; raw N, S and unfiltered ToE remain in output.",
  "Subset median site-ToE uses only paired-filter-valid sites; regional mean",
  "still uses ALL fixed sites. Filtered counts may differ (explicit columns).",
  "Raw mode is primary; dynamically adjusted mode is secondary.",
  "Unfiltered N and signed slopes are always reported, regardless of ToE filter.",
  "ToE distributions are summarized AMONG RETAINED subsets; report filtering",
  "fraction alongside any filtered median because it can be selection-biased.",
  "A geographically compact subset minimizes the MAX pairwise distance at",
  "each k; ties: median pair distance then lexical site list, NEVER ToE.",
  "Trend cancellation index = |sum signed site slopes| / sum |site slopes|.",
  "Zero = maximal cancellation; one = identical trend signs (unless all zero).",
  "More sites may reduce N but can also reduce |S| and increase ToE.",
  "The experiment does not establish a maximum possible noise reduction",
  "under temporal moving averages or prove earlier real-time detection.",
  "This is NOT an area-weighted regional flux or causal network-size test.",
  "Raw versus dynamically adjusted results preserve 53's pairing/filter rule.",
  "Original 53 inputs/outputs and original ToE function are READ-ONLY."
)
writeLines(method_notes, file.path(table_dir,
  "55_spatial_subset_method_notes.txt"))

logtext <- c(
  "55_SPATIAL_SUBSET_NETWORK_SENSITIVITY | execution record",
  paste("Time:", as.character(Sys.time())),
  paste("Root:", root),
  paste("Original ToE function:", source_file),
  paste("Annual series folder:", series_dir),
  paste("Group subsets:", expected_count),
  paste("Unique year/site subsets:", nrow(unique_labels)),
  paste("Flux/mode group-specific rows:", nrow(all_results)),
  paste("Flux/mode unique rows:", nrow(unique_networks)),
  paste("Paired filtered group-subset-flux combinations:",
        sum(all_results$series == "raw" & all_results$filter_reason != "retained")),
  "", "Approved group memberships:",
  vapply(config$group_id, function(g) paste(g, paste(panel_sites[[g]], collapse = ", ")),
         character(1)),
  "", "Validation:", capture.output(print(validation, row.names = FALSE)),
  "", "Full group matches:", capture.output(print(match53, row.names = FALSE)),
  "", method_notes
)
writeLines(logtext, file.path(log_dir,
  "55_spatial_subset_network_sensitivity_log.txt"))

message("\nDONE — SCRIPT 55 COMPLETED.")
message("No existing ToE function, input or Script 53/54 results were overwritten.")
message("DATA_OUTPUT/55_spatial_subset_*: results, summaries and QA.")
message("TABLES/55_Table1, Table2, Table3: reporting tables.")
message("FIGURES/55_Figure1..Figure4: site-count and distance diagnostics.")
message("LOGS/55_spatial_subset_network_sensitivity_log.txt")
print(primary_raw[, c("group_id", "variable", "n_sites", "n_combinations",
                       "pct_filtered", "median_N", "median_toe_filtered")],
      row.names = FALSE)
