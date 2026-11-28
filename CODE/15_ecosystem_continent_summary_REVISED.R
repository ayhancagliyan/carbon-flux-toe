# Summarize annual trends and ToE by ecosystem and region.

rm(list = ls())

# 0. PATHS AND SETTINGS

root <- getwd()

meta_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")
flux_dir  <- file.path(root, "DATA_INPUT", "flux_sites")
toe_file  <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
out_dir   <- file.path(root, "DATA_OUTPUT")

variables <- c("NEE", "GPP", "RECO")
min_valid_years <- 12L
alpha <- 0.05

if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
if (!file.exists(meta_file)) stop("Metadata file not found: ", meta_file)
if (!dir.exists(flux_dir)) stop("Flux directory not found: ", flux_dir)
if (!file.exists(toe_file)) stop("Filtered ToE file not found: ", toe_file)

meta <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
toe  <- read.csv(toe_file, stringsAsFactors = FALSE, check.names = FALSE)

required_meta <- c("site_id", "igbp")
missing_meta_cols <- setdiff(required_meta, names(meta))
if (length(missing_meta_cols) > 0) {
  stop("Missing required metadata columns: ", paste(missing_meta_cols, collapse = ", "))
}
if (!"site_id" %in% names(toe)) stop("ToE file does not contain site_id.")
if (anyDuplicated(meta$site_id)) {
  dup <- unique(meta$site_id[duplicated(meta$site_id)])
  stop("Duplicate site_id values in metadata: ", paste(dup, collapse = ", "))
}

# 1. HELPERS

is_ABC <- function(x) {
  x %in% c("A", "B", "C", "A (>=25 yr)", "B (20-24 yr)", "C (15-19 yr)")
}

clean_character <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA_character_
  x
}

classify_ecosystem <- function(igbp) {
  igbp <- toupper(clean_character(igbp))
  out <- rep("Other/Unclassified", length(igbp))
  out[igbp %in% c("ENF", "DBF", "EBF", "DNF", "MF")] <- "Forest"
  out[igbp %in% c("GRA")] <- "Grassland"
  out[igbp %in% c("CRO")] <- "Cropland"
  out[igbp %in% c("WET")] <- "Wetland"
  out[igbp %in% c("OSH", "CSH", "SAV", "WSA")] <- "Shrubland/Savanna"
  out
}

# Prefer a valid continent column already present in metadata. Otherwise infer
# from the two-letter site prefix. Unknown prefixes are NOT assigned to Europe.
infer_continent_from_site_id <- function(site_id) {
  site_id <- toupper(clean_character(site_id))
  prefix <- sub("-.*$", "", site_id)

  north_america <- c("US", "CA", "MX")
  south_america <- c("BR", "AR", "CL", "PE", "CO", "EC", "UY", "VE", "BO")
  europe <- c("AT", "BE", "CH", "CZ", "DE", "DK", "ES", "FI", "FR", "GR",
              "HU", "IE", "IS", "IT", "NL", "NO", "PL", "PT", "SE", "SI",
              "SK", "UK")
  asia <- c("CN", "JP", "KR", "IN", "ID", "TH", "IL", "RU", "MY", "MN",
            "PH", "TW", "VN", "KZ")
  africa <- c("ZA", "SN", "GH", "CG", "BW", "SD", "ZM", "ZW", "KE", "ET",
              "MA", "DZ", "TN", "UG", "TZ")
  oceania <- c("AU", "NZ")

  out <- rep("Unclassified", length(prefix))
  out[prefix %in% north_america] <- "North America"
  out[prefix %in% south_america] <- "South America"
  out[prefix %in% europe] <- "Europe"
  out[prefix %in% asia] <- "Asia"
  out[prefix %in% africa] <- "Africa"
  out[prefix %in% oceania] <- "Australia/Oceania"
  out
}

resolve_continent <- function(meta_df) {
  inferred <- infer_continent_from_site_id(meta_df$site_id)

  existing_candidates <- c("continent", "Continent", "CONTINENT")
  existing_col <- existing_candidates[existing_candidates %in% names(meta_df)]

  if (length(existing_col) == 0) return(inferred)

  existing <- clean_character(meta_df[[existing_col[1]]])
  standard <- existing
  standard[tolower(existing) %in% c("north america", "n. america", "na")] <- "North America"
  standard[tolower(existing) %in% c("south america", "s. america", "sa")] <- "South America"
  standard[tolower(existing) %in% c("europe", "eu")] <- "Europe"
  standard[tolower(existing) %in% c("asia", "as")] <- "Asia"
  standard[tolower(existing) %in% c("africa", "af")] <- "Africa"
  standard[tolower(existing) %in% c("australia", "oceania", "australia/oceania") ] <- "Australia/Oceania"

  valid <- standard %in% c("North America", "South America", "Europe", "Asia",
                           "Africa", "Australia/Oceania")
  out <- inferred
  out[valid] <- standard[valid]
  out
}

find_year_column <- function(df) {
  candidates <- c("year", "Year", "YEAR", "yr", "Yr", "calendar_year")
  found <- candidates[candidates %in% names(df)]
  if (length(found) == 0) return(NA_character_)
  found[1]
}

fit_annual_trend <- function(year, value, min_n = 12L) {
  dat <- data.frame(
    year = suppressWarnings(as.numeric(year)),
    value = suppressWarnings(as.numeric(value))
  )
  dat <- dat[is.finite(dat$year) & is.finite(dat$value), , drop = FALSE]

  if (nrow(dat) == 0) {
    return(list(ok = FALSE, reason = "no_finite_year_value_pairs"))
  }

  duplicate_years <- sum(duplicated(dat$year))
  if (duplicate_years > 0) {
    # Annual files should normally contain one row per year. If duplicates are
    # present, average within year but record this in diagnostics.
    dat <- aggregate(value ~ year, data = dat, FUN = mean, na.rm = TRUE)
  }

  dat <- dat[order(dat$year), , drop = FALSE]
  n <- nrow(dat)
  if (n < min_n) {
    return(list(ok = FALSE, reason = "fewer_than_min_valid_years", n = n,
                duplicate_years = duplicate_years))
  }
  if (length(unique(dat$year)) < 2) {
    return(list(ok = FALSE, reason = "fewer_than_two_unique_years", n = n,
                duplicate_years = duplicate_years))
  }

  model <- lm(value ~ year, data = dat)
  coef_tab <- summary(model)$coefficients
  ci <- suppressMessages(confint(model, "year", level = 0.95))
  residuals_model <- residuals(model)

  list(
    ok = TRUE,
    reason = "ok",
    n = n,
    start_year = min(dat$year),
    end_year = max(dat$year),
    record_span = max(dat$year) - min(dat$year) + 1,
    missing_years_within_span = (max(dat$year) - min(dat$year) + 1) - n,
    duplicate_years = duplicate_years,
    slope = unname(coef(model)["year"]),
    intercept = unname(coef(model)["(Intercept)"]),
    slope_se = coef_tab["year", "Std. Error"],
    t_value = coef_tab["year", "t value"],
    p_value = coef_tab["year", "Pr(>|t|)"],
    ci_low = ci[1],
    ci_high = ci[2],
    r_squared = summary(model)$r.squared,
    adjusted_r_squared = summary(model)$adj.r.squared,
    residual_sd = if (length(residuals_model) > 1) sd(residuals_model) else NA_real_,
    data = dat
  )
}

safe_pct <- function(x, denominator) {
  if (denominator <= 0) return(NA_real_)
  100 * x / denominator
}

summarize_trends <- function(df, by_col = NULL) {
  work <- df
  if (is.null(by_col)) {
    work$summary_group <- "All sites"
    by_col <- "summary_group"
  }

  groups <- sort(unique(work[[by_col]]))
  out <- list()
  k <- 0L

  for (grp in groups) {
    for (var in variables) {
      s <- work[work[[by_col]] == grp & work$variable == var & is.finite(work$slope), , drop = FALSE]
      n <- nrow(s)
      if (n == 0) next

      positive <- s$slope > 0
      negative <- s$slope < 0
      sig <- is.finite(s$p_value) & s$p_value < alpha
      sig_positive <- positive & sig
      sig_negative <- negative & sig

      k <- k + 1L
      out[[k]] <- data.frame(
        category = grp,
        variable = var,
        n = n,
        positive_n = sum(positive),
        positive_percent = round(safe_pct(sum(positive), n), 1),
        negative_n = sum(negative),
        negative_percent = round(safe_pct(sum(negative), n), 1),
        significant_positive_n = sum(sig_positive),
        significant_positive_percent = round(safe_pct(sum(sig_positive), n), 1),
        significant_negative_n = sum(sig_negative),
        significant_negative_percent = round(safe_pct(sum(sig_negative), n), 1),
        significant_any_n = sum(sig),
        significant_any_percent = round(safe_pct(sum(sig), n), 1),
        median_slope_gC_m2_yr2 = round(median(s$slope), 3),
        mean_slope_gC_m2_yr2 = round(mean(s$slope), 3),
        sd_slope_gC_m2_yr2 = round(sd(s$slope), 3),
        q25_slope_gC_m2_yr2 = round(unname(quantile(s$slope, 0.25)), 3),
        q75_slope_gC_m2_yr2 = round(unname(quantile(s$slope, 0.75)), 3),
        mean_minus_median = round(mean(s$slope) - median(s$slope), 3),
        interpretation_flag = ifelse(n < 5, "very_small_n",
                                     ifelse(n < 10, "small_n", "adequate_n")),
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(out) == 0) return(data.frame())
  do.call(rbind, out)
}

summarize_toe_by <- function(df, by_col, min_n = 3L) {
  out <- list()
  k <- 0L

  groups <- sort(unique(df[[by_col]]))
  for (grp in groups) {
    for (var in variables) {
      group_col  <- paste0("group_", var)
      status_col <- paste0("status_", var)
      raw_col    <- paste0(var, "_raw_toe")
      adj_col    <- paste0(var, "_adj_toe")

      required <- c(group_col, status_col, raw_col, adj_col)
      if (!all(required %in% names(df))) next

      dat <- df[df[[by_col]] == grp & is_ABC(df[[group_col]]), , drop = FALSE]
      network_dat <- dat[
        dat[[status_col]] %in% c("adjusted", "no_circulation_signal") &
          !is.na(dat[[raw_col]]) & !is.na(dat[[adj_col]]), , drop = FALSE
      ]
      adjusted_dat <- dat[
        dat[[status_col]] == "adjusted" &
          !is.na(dat[[raw_col]]) & !is.na(dat[[adj_col]]), , drop = FALSE
      ]

      if (nrow(network_dat) < min_n) next

      delta <- adjusted_dat[[adj_col]] - adjusted_dat[[raw_col]]
      decrease_n <- sum(delta < 0, na.rm = TRUE)
      increase_n <- sum(delta > 0, na.rm = TRUE)
      no_change_n <- sum(delta == 0, na.rm = TRUE)

      binom_p <- NA_real_
      if ((decrease_n + increase_n) > 0) {
        binom_p <- binom.test(decrease_n, decrease_n + increase_n,
                              p = 0.5, alternative = "two.sided")$p.value
      }

      k <- k + 1L
      out[[k]] <- data.frame(
        category = grp,
        variable = var,
        network_n = nrow(network_dat),
        raw_median = round(median(network_dat[[raw_col]], na.rm = TRUE), 3),
        raw_mean = round(mean(network_dat[[raw_col]], na.rm = TRUE), 3),
        adjusted_median = round(median(network_dat[[adj_col]], na.rm = TRUE), 3),
        adjusted_mean = round(mean(network_dat[[adj_col]], na.rm = TRUE), 3),
        adjusted_n = nrow(adjusted_dat),
        delta_median = if (length(delta) > 0) round(median(delta, na.rm = TRUE), 3) else NA_real_,
        delta_mean = if (length(delta) > 0) round(mean(delta, na.rm = TRUE), 3) else NA_real_,
        decrease_n = decrease_n,
        increase_n = increase_n,
        no_change_n = no_change_n,
        decrease_percent = round(safe_pct(decrease_n, decrease_n + increase_n + no_change_n), 1),
        binomial_p = binom_p,
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(out) == 0) return(data.frame())
  do.call(rbind, out)
}

# 2. METADATA CLASSIFICATION AND DIAGNOSTICS

meta$site_id <- clean_character(meta$site_id)
meta$igbp <- toupper(clean_character(meta$igbp))
meta$ecosystem <- classify_ecosystem(meta$igbp)
meta$continent <- resolve_continent(meta)

metadata_diagnostics <- data.frame(
  site_id = meta$site_id,
  igbp = meta$igbp,
  ecosystem = meta$ecosystem,
  continent = meta$continent,
  ecosystem_unclassified = meta$ecosystem == "Other/Unclassified",
  continent_unclassified = meta$continent == "Unclassified",
  stringsAsFactors = FALSE
)

# 3. SITE-LEVEL TRENDS USING ACTUAL CALENDAR YEARS

trend_list <- list()
input_diag_list <- list()
common_balance_list <- list()
trend_k <- 0L
diag_k <- 0L
balance_k <- 0L

for (i in seq_len(nrow(meta))) {
  site_id <- meta$site_id[i]
  flux_file <- file.path(flux_dir, paste0(site_id, ".csv"))

  if (!file.exists(flux_file)) {
    diag_k <- diag_k + 1L
    input_diag_list[[diag_k]] <- data.frame(
      site_id = site_id, variable = NA_character_, status = "flux_file_missing",
      detail = flux_file, stringsAsFactors = FALSE
    )
    next
  }

  flux <- tryCatch(
    read.csv(flux_file, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) e
  )
  if (inherits(flux, "error")) {
    diag_k <- diag_k + 1L
    input_diag_list[[diag_k]] <- data.frame(
      site_id = site_id, variable = NA_character_, status = "flux_file_read_error",
      detail = conditionMessage(flux), stringsAsFactors = FALSE
    )
    next
  }

  year_col <- find_year_column(flux)
  if (is.na(year_col)) {
    stop("No calendar-year column found in ", flux_file,
         ". Expected one of: year, Year, YEAR, yr, Yr, calendar_year.")
  }

  site_fits <- list()

  for (var in variables) {
    group_col <- paste0("group_", var)
    valid_col <- paste0("valid_", var)

    if (!group_col %in% names(meta)) {
      stop("Metadata column missing: ", group_col)
    }
    if (!valid_col %in% names(meta)) {
      stop("Metadata column missing: ", valid_col)
    }

    site_group <- meta[[group_col]][i]

    if (!is_ABC(site_group)) {
      diag_k <- diag_k + 1L
      input_diag_list[[diag_k]] <- data.frame(
        site_id = site_id, variable = var, status = "not_group_ABC",
        detail = as.character(site_group), stringsAsFactors = FALSE
      )
      next
    }

    if (!var %in% names(flux)) {
      diag_k <- diag_k + 1L
      input_diag_list[[diag_k]] <- data.frame(
        site_id = site_id, variable = var, status = "flux_column_missing",
        detail = var, stringsAsFactors = FALSE
      )
      next
    }

    fit <- fit_annual_trend(flux[[year_col]], flux[[var]], min_n = min_valid_years)
    site_fits[[var]] <- fit

    if (!isTRUE(fit$ok)) {
      diag_k <- diag_k + 1L
      input_diag_list[[diag_k]] <- data.frame(
        site_id = site_id, variable = var, status = fit$reason,
        detail = if (!is.null(fit$n)) paste0("n=", fit$n) else NA_character_,
        stringsAsFactors = FALSE
      )
      next
    }

    trend_k <- trend_k + 1L
    trend_list[[trend_k]] <- data.frame(
      site_id = site_id,
      variable = var,
      group = site_group,
      valid_years = fit$n,
      valid_years_metadata = suppressWarnings(as.numeric(meta[[valid_col]][i])),
      valid_year_difference = fit$n - suppressWarnings(as.numeric(meta[[valid_col]][i])),
      start_year = fit$start_year,
      end_year = fit$end_year,
      record_span_years = fit$record_span,
      missing_years_within_span = fit$missing_years_within_span,
      duplicate_year_rows = fit$duplicate_years,
      slope = fit$slope,
      slope_se = fit$slope_se,
      slope_ci_low = fit$ci_low,
      slope_ci_high = fit$ci_high,
      t_value = fit$t_value,
      p_value = fit$p_value,
      significant_p_lt_0_05 = is.finite(fit$p_value) && fit$p_value < alpha,
      trend_direction = ifelse(fit$slope > 0, "positive",
                               ifelse(fit$slope < 0, "negative", "zero")),
      r_squared = fit$r_squared,
      adjusted_r_squared = fit$adjusted_r_squared,
      residual_sd = fit$residual_sd,
      ecosystem = meta$ecosystem[i],
      igbp = meta$igbp[i],
      continent = meta$continent[i],
      stringsAsFactors = FALSE
    )
  }

  # Common-year diagnostic: refit all three variables over exactly the same
  # years. This is the valid way to assess NEE = RECO - GPP consistency.
  all_groups_ABC <- all(vapply(variables, function(v) {
    is_ABC(meta[[paste0("group_", v)]][i])
  }, logical(1)))

  if (all_groups_ABC && all(variables %in% names(flux))) {
    common_dat <- data.frame(
      year = suppressWarnings(as.numeric(flux[[year_col]])),
      NEE = suppressWarnings(as.numeric(flux$NEE)),
      GPP = suppressWarnings(as.numeric(flux$GPP)),
      RECO = suppressWarnings(as.numeric(flux$RECO))
    )
    common_dat <- common_dat[
      is.finite(common_dat$year) & is.finite(common_dat$NEE) &
        is.finite(common_dat$GPP) & is.finite(common_dat$RECO), , drop = FALSE
    ]

    if (anyDuplicated(common_dat$year)) {
      common_dat <- aggregate(cbind(NEE, GPP, RECO) ~ year,
                              data = common_dat, FUN = mean, na.rm = TRUE)
    }
    common_dat <- common_dat[order(common_dat$year), , drop = FALSE]

    if (nrow(common_dat) >= min_valid_years) {
      fit_nee <- fit_annual_trend(common_dat$year, common_dat$NEE, min_valid_years)
      fit_gpp <- fit_annual_trend(common_dat$year, common_dat$GPP, min_valid_years)
      fit_reco <- fit_annual_trend(common_dat$year, common_dat$RECO, min_valid_years)

      annual_balance_residual <- common_dat$NEE - (common_dat$RECO - common_dat$GPP)
      expected_nee_slope <- fit_reco$slope - fit_gpp$slope
      slope_residual <- fit_nee$slope - expected_nee_slope

      balance_k <- balance_k + 1L
      common_balance_list[[balance_k]] <- data.frame(
        site_id = site_id,
        common_n_years = nrow(common_dat),
        common_start_year = min(common_dat$year),
        common_end_year = max(common_dat$year),
        ecosystem = meta$ecosystem[i],
        continent = meta$continent[i],
        nee_slope_common = fit_nee$slope,
        gpp_slope_common = fit_gpp$slope,
        reco_slope_common = fit_reco$slope,
        expected_nee_slope_reco_minus_gpp = expected_nee_slope,
        slope_balance_residual = slope_residual,
        abs_slope_balance_residual = abs(slope_residual),
        annual_balance_residual_mean = mean(annual_balance_residual),
        annual_balance_residual_median = median(annual_balance_residual),
        annual_balance_residual_sd = sd(annual_balance_residual),
        annual_balance_max_abs_residual = max(abs(annual_balance_residual)),
        balance_exact_within_tolerance_1e_6 =
          max(abs(annual_balance_residual)) < 1e-6,
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(trend_list) == 0) {
  stop("No trend rows were created. Check group labels, year columns, and flux columns.")
}

trend_rows <- do.call(rbind, trend_list)
input_diagnostics <- if (length(input_diag_list) > 0) {
  do.call(rbind, input_diag_list)
} else {
  data.frame(site_id = character(), variable = character(), status = character(),
             detail = character(), stringsAsFactors = FALSE)
}
common_balance <- if (length(common_balance_list) > 0) {
  do.call(rbind, common_balance_list)
} else {
  data.frame()
}

# 4. TREND SUMMARIES (PROPOSED TABLES S12-S14)

trend_overall   <- summarize_trends(trend_rows, by_col = NULL)
trend_ecosystem <- summarize_trends(trend_rows, by_col = "ecosystem")
trend_continent <- summarize_trends(trend_rows, by_col = "continent")

# Check whether every overall row is fully represented by continent rows.
continent_count_check <- do.call(rbind, lapply(variables, function(var) {
  overall_n <- sum(trend_rows$variable == var)
  by_continent <- aggregate(
    site_id ~ continent,
    data = trend_rows[trend_rows$variable == var, , drop = FALSE],
    FUN = length
  )
  represented_n <- sum(by_continent$site_id)
  data.frame(
    variable = var,
    overall_n = overall_n,
    continent_sum_n = represented_n,
    difference = overall_n - represented_n,
    unclassified_n = sum(trend_rows$variable == var &
                           trend_rows$continent == "Unclassified"),
    status = ifelse(overall_n == represented_n, "PASS", "FAIL"),
    stringsAsFactors = FALSE
  )
}))

# Mean-median diagnostic, useful for NEE interpretation.
mean_median_diagnostics <- do.call(rbind, lapply(variables, function(var) {
  x <- trend_rows$slope[trend_rows$variable == var]
  data.frame(
    variable = var,
    n = length(x),
    median_slope = median(x),
    mean_slope = mean(x),
    mean_minus_median = mean(x) - median(x),
    mean_median_same_sign = sign(mean(x)) == sign(median(x)),
    skewness_pearson_2 = ifelse(sd(x) > 0, 3 * (mean(x) - median(x)) / sd(x), NA_real_),
    stringsAsFactors = FALSE
  )
}))

# Identify sites with the greatest effect on the mean. This does not claim a
# causal mechanism; it simply shows which slopes pull the mean upward/downward.
influential_trend_sites <- do.call(rbind, lapply(variables, function(var) {
  s <- trend_rows[trend_rows$variable == var, , drop = FALSE]
  s$distance_from_median <- s$slope - median(s$slope)
  s$absolute_distance_from_median <- abs(s$distance_from_median)
  s$rank_highest_slope <- rank(-s$slope, ties.method = "first")
  s$rank_lowest_slope <- rank(s$slope, ties.method = "first")
  s$rank_absolute_distance <- rank(-s$absolute_distance_from_median,
                                   ties.method = "first")
  s[order(s$rank_absolute_distance), c(
    "site_id", "variable", "slope", "p_value", "ecosystem", "continent",
    "distance_from_median", "absolute_distance_from_median",
    "rank_highest_slope", "rank_lowest_slope", "rank_absolute_distance"
  )]
}))

# Common-year balance summaries overall and by ecosystem/continent.
summarize_balance <- function(df, by_col = NULL) {
  if (nrow(df) == 0) return(data.frame())
  work <- df
  if (is.null(by_col)) {
    work$category <- "All sites"
    by_col <- "category"
  }

  do.call(rbind, lapply(sort(unique(work[[by_col]])), function(grp) {
    s <- work[work[[by_col]] == grp, , drop = FALSE]
    data.frame(
      category = grp,
      n_sites = nrow(s),
      median_nee_slope_common = median(s$nee_slope_common),
      median_gpp_slope_common = median(s$gpp_slope_common),
      median_reco_slope_common = median(s$reco_slope_common),
      median_expected_nee_slope = median(s$expected_nee_slope_reco_minus_gpp),
      median_slope_balance_residual = median(s$slope_balance_residual),
      mean_slope_balance_residual = mean(s$slope_balance_residual),
      median_abs_slope_balance_residual = median(s$abs_slope_balance_residual),
      max_abs_slope_balance_residual = max(s$abs_slope_balance_residual),
      median_annual_balance_max_abs_residual =
        median(s$annual_balance_max_abs_residual),
      stringsAsFactors = FALSE
    )
  }))
}

balance_summary_overall <- summarize_balance(common_balance)
balance_summary_ecosystem <- summarize_balance(common_balance, "ecosystem")
balance_summary_continent <- summarize_balance(common_balance, "continent")

common_balance_summary <- rbind(
  transform(balance_summary_overall, summary_level = "overall"),
  transform(balance_summary_ecosystem, summary_level = "ecosystem"),
  transform(balance_summary_continent, summary_level = "continent")
)
common_balance_summary <- common_balance_summary[, c(
  "summary_level", setdiff(names(common_balance_summary), "summary_level")
)]

# 5. RETAIN EXISTING ToE SUMMARIES

# Avoid accidental duplicate metadata columns after merge.
toe_meta <- merge(
  toe,
  meta[, c("site_id", "igbp", "ecosystem", "continent")],
  by = "site_id",
  all.x = TRUE,
  sort = FALSE
)

no_signal_list <- list()
for (var in variables) {
  group_col <- paste0("group_", var)
  status_col <- paste0("status_", var)
  if (!all(c(group_col, status_col) %in% names(toe_meta))) next

  dat <- toe_meta[is_ABC(toe_meta[[group_col]]), , drop = FALSE]
  no_signal_list[[var]] <- data.frame(
    variable = var,
    total_ABC = nrow(dat),
    adjusted_n = sum(dat[[status_col]] == "adjusted", na.rm = TRUE),
    no_circulation_signal_n = sum(dat[[status_col]] == "no_circulation_signal", na.rm = TRUE),
    insufficient_data_n = sum(dat[[status_col]] == "insufficient_data", na.rm = TRUE),
    missing_or_other_n = sum(
      !dat[[status_col]] %in% c("adjusted", "no_circulation_signal", "insufficient_data") |
        is.na(dat[[status_col]])
    ),
    stringsAsFactors = FALSE
  )
}
no_signal_summary <- do.call(rbind, no_signal_list)

toe_ecosystem <- summarize_toe_by(toe_meta, by_col = "ecosystem")
toe_continent <- summarize_toe_by(toe_meta, by_col = "continent")

# 6. WRITE OUTPUTS

write.csv(trend_rows,
          file.path(out_dir, "15_site_level_slopes.csv"), row.names = FALSE)
write.csv(trend_overall,
          file.path(out_dir, "15_trend_summary_overall.csv"), row.names = FALSE)
write.csv(trend_ecosystem,
          file.path(out_dir, "15_trend_summary_ecosystem.csv"), row.names = FALSE)
write.csv(trend_continent,
          file.path(out_dir, "15_trend_summary_continent.csv"), row.names = FALSE)

write.csv(input_diagnostics,
          file.path(out_dir, "15_trend_input_diagnostics.csv"), row.names = FALSE)
write.csv(metadata_diagnostics,
          file.path(out_dir, "15_metadata_diagnostics.csv"), row.names = FALSE)
write.csv(continent_count_check,
          file.path(out_dir, "15_continent_count_check.csv"), row.names = FALSE)
write.csv(common_balance,
          file.path(out_dir, "15_common_year_flux_balance.csv"), row.names = FALSE)
write.csv(common_balance_summary,
          file.path(out_dir, "15_common_year_flux_balance_summary.csv"), row.names = FALSE)
write.csv(influential_trend_sites,
          file.path(out_dir, "15_influential_trend_sites.csv"), row.names = FALSE)
write.csv(mean_median_diagnostics,
          file.path(out_dir, "15_mean_median_diagnostics.csv"), row.names = FALSE)

write.csv(toe_ecosystem,
          file.path(out_dir, "15_toe_summary_ecosystem.csv"), row.names = FALSE)
write.csv(toe_continent,
          file.path(out_dir, "15_toe_summary_continent.csv"), row.names = FALSE)
write.csv(no_signal_summary,
          file.path(out_dir, "15_no_circulation_summary.csv"), row.names = FALSE)

# 7. CONSOLE VALIDATION REPORT

cat("\n============================================================\n")
cat("SCRIPT 15 REVISED: COMPLETED\n")
cat("============================================================\n")

cat("\nIMPORTANT CHANGE:\n")
cat("Trends were fitted against the actual calendar-year column, not seq_along(y).\n")
cat("This prevents missing years from being treated as consecutive years.\n")

cat("\nPROPOSED TABLE S12 - OVERALL TRENDS:\n")
print(trend_overall)

cat("\nPROPOSED TABLE S13 - ECOSYSTEM TRENDS:\n")
print(trend_ecosystem)

cat("\nPROPOSED TABLE S14 - CONTINENT TRENDS:\n")
print(trend_continent)

cat("\nCONTINENT COUNT CHECK (all rows should PASS):\n")
print(continent_count_check)

cat("\nMEAN-MEDIAN DIAGNOSTICS:\n")
print(mean_median_diagnostics)

cat("\nCOMMON-YEAR FLUX-BALANCE SUMMARY:\n")
print(balance_summary_overall)

cat("\nMETADATA WARNINGS:\n")
cat("Unclassified ecosystems:", sum(metadata_diagnostics$ecosystem_unclassified), "\n")
cat("Unclassified continents:", sum(metadata_diagnostics$continent_unclassified), "\n")

cat("\nOLS SIGNIFICANCE NOTE:\n")
cat("p-values are from ordinary least-squares regressions and do not correct\n")
cat("for temporal autocorrelation. Treat significance columns as descriptive.\n")

cat("\nOUTPUT DIRECTORY:\n", out_dir, "\n", sep = "")
cat("============================================================\n")
