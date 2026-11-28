# Summarize signal and noise for MA-3 to MA-10.

root <- getwd()
code_dir <- file.path(root, "CODE")
input_dir <- file.path(root, "DATA_OUTPUT")
adjusted_dir <- file.path(root, "DATA_INTERMEDIATE", "adjusted_series")
table_dir <- file.path(root, "TABLES")
log_dir <- file.path(root, "LOGS")

fun_file <- file.path(code_dir, "calculate_toe_function.R")
archive_file <- file.path(input_dir, "04_toe_results_filtered.csv")
site51_file <- file.path(input_dir, "51_MA3to10_site_level.csv")
plot52_file <- file.path(input_dir, "52_MA3to10_two_panel_plot_data.csv")

file_fixed <- file.path(table_dir, "56_TableS_MA3to10_fixed_N_S.csv")
file_all <- file.path(table_dir, "56_TableS_MA3to10_all_eligible_N_S.csv")
file_numeric <- file.path(input_dir, "56_MA3to10_N_S_summary_numeric.csv")
file_detail <- file.path(input_dir, "56_MA3to10_N_S_site_level.csv")
file_check <- file.path(input_dir, "56_MA3to10_N_S_validation.csv")
file_log <- file.path(log_dir, "56_MA3to10_N_S_run_log.txt")
output_files <- c(file_fixed, file_all, file_numeric,
                  file_detail, file_check, file_log)

windows <- 3:10
fluxes <- c("NEE", "GPP", "RECO")
min_smoothed_years <- 12L
toe_limit <- 150
comparison_tolerance_years <- 0.021  # original archived ToE values round to 0.01 yr

for (p in c(fun_file, archive_file, site51_file, plot52_file)) {
  if (!file.exists(p)) stop("Required input is missing: ", p)
}
if (!dir.exists(adjusted_dir)) stop("Adjusted-series folder is missing: ", adjusted_dir)
if (!requireNamespace("zoo", quietly = TRUE)) {
  stop("Package 'zoo' is required. Install with install.packages('zoo').")
}

# Strict no-overwrite protection, including outputs from a previous run of 56.
existing_outputs <- output_files[file.exists(output_files)]
if (length(existing_outputs)) {
  stop("STOPPED to protect existing files. No files were changed.\n",
       "The following output filenames already exist:\n  ",
       paste(existing_outputs, collapse = "\n  "),
       "\nTo rerun, choose different NEW output filenames in the script.")
}

source(fun_file)
if (!exists("calculate_toe", mode = "function")) {
  stop("calculate_toe() was not loaded from ", fun_file)
}

# 2. Load and validate the EXISTING Figure 6 cohorts ------------------------
site51 <- read.csv(site51_file, stringsAsFactors = FALSE,
                   check.names = FALSE)
plot52 <- read.csv(plot52_file, stringsAsFactors = FALSE,
                   check.names = FALSE)
archive <- read.csv(archive_file, stringsAsFactors = FALSE,
                    check.names = FALSE)

assert_columns <- function(x, needed, label) {
  missing <- setdiff(needed, names(x))
  if (length(missing)) stop(label, " is missing: ", paste(missing, collapse = ", "))
}
assert_columns(site51, c("site_id", "flux", "window", "n_smoothed", "toe_ma"),
               "51 site-level CSV")
assert_columns(plot52, c("flux", "window", "n", "median_toe", "panel"),
               "52 two-panel CSV")
assert_columns(archive, "site_id", "04 archived CSV")

site51$window <- as.integer(site51$window)
site51$n_smoothed <- as.integer(site51$n_smoothed)
site51$toe_ma <- as.numeric(site51$toe_ma)

if (!nrow(site51) || anyNA(site51$site_id) || anyNA(site51$flux) ||
    anyNA(site51$window) ||
    any(!site51$flux %in% fluxes) ||
    any(!site51$window %in% windows)) {
  stop("51 site-level CSV has unexpected site/flux/window entries.")
}
site_key <- paste(site51$site_id, site51$flux, site51$window, sep = "||")
if (anyDuplicated(site_key)) stop("51 site-level CSV contains duplicate site-flux-window rows.")
if (anyDuplicated(archive$site_id)) stop("04 archive contains duplicate site IDs.")

# The original script 51 outputs all 8 windows for each included site+flux.
flux_site_key <- paste(site51$site_id, site51$flux, sep = "||")
window_count <- tapply(site51$window, flux_site_key,
                       function(x) length(unique(x)))
if (any(window_count != length(windows))) {
  stop("51 site-level CSV does not contain all 8 windows for every site-flux pair.")
}

# Validate the original archive eligibility for every site-flux pair.
unique_pairs <- unique(site51[, c("site_id", "flux")])
for (i in seq_len(nrow(unique_pairs))) {
  sid <- unique_pairs$site_id[i]
  v <- unique_pairs$flux[i]
  idx <- match(sid, archive$site_id)
  if (is.na(idx)) stop("A 51 site is not in the 04 archive: ", sid)
  required <- c(paste0("group_", v), paste0("status_", v),
                paste0(v, "_raw_toe"), paste0(v, "_adj_toe"),
                paste0(v, "_ma5_toe"), paste0(v, "_ma8_toe"))
  assert_columns(archive, required, "04 archive")
  group <- as.character(archive[[paste0("group_", v)]][idx])
  status <- as.character(archive[[paste0("status_", v)]][idx])
  raw_toe <- as.numeric(archive[[paste0(v, "_raw_toe")]][idx])
  adj_toe <- as.numeric(archive[[paste0(v, "_adj_toe")]][idx])
  valid_group <- group %in% c("A", "B", "C", "A (>=25 yr)",
                              "B (20-24 yr)", "C (15-19 yr)",
                              "A (\u226525 yr)", "B (20\u201324 yr)",
                              "C (15\u201319 yr)")
  if (!valid_group || !status %in% c("adjusted", "no_circulation_signal") ||
      !is.finite(raw_toe) || !is.finite(adj_toe) ||
      raw_toe < 0 || adj_toe < 0 ||
      raw_toe > toe_limit || adj_toe > toe_limit) {
    stop("The archived eligibility differs from script 51 for site/flux: ",
         sid, " / ", v)
  }
}

# 3. Recompute MA N, slope, ToE, and matched-span adjusted metrics -----------
valid_toe <- function(x) is.finite(x) && x >= 0 && x <= toe_limit
safe_ratio <- function(num, den) {
  if (!is.finite(num) || !is.finite(den) || abs(den) < 1e-10) return(NA_real_)
  num / den
}

rows <- vector("list", nrow(site51))
n_recalculated <- 0L
site_ids <- unique(site51$site_id)

for (sid in site_ids) {
  series_path <- file.path(adjusted_dir, paste0(sid, "_adjusted_series.csv"))
  if (!file.exists(series_path)) stop("Missing adjusted annual file: ", series_path)
  df <- read.csv(series_path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"YEAR" %in% names(df)) stop("YEAR column missing in ", series_path)
  if (anyNA(df$YEAR) || anyDuplicated(df$YEAR)) {
    stop("Invalid/duplicate YEAR in ", series_path)
  }
  df <- df[order(df$YEAR), , drop = FALSE]

  for (v in unique(site51$flux[site51$site_id == sid])) {
    col <- paste0(v, "_adj")
    if (!col %in% names(df)) stop("Missing ", col, " in ", series_path)
    y <- as.numeric(df[[col]])

    for (w in windows) {
      i <- which(site51$site_id == sid & site51$flux == v &
                   site51$window == w)
      if (length(i) != 1L) stop("Missing or duplicate row in 51 for ", sid, "/", v, "/", w)

      if (length(y) >= w) {
        # EXACT same moving average as scripts 03 and 51; this is not a
        # new smoothing convention for even-numbered windows.
        ma_full <- zoo::rollmean(y, k = w, fill = NA_real_, align = "center")
        matched_idx <- which(!is.na(ma_full))
        ma <- ma_full[matched_idx]
        adjusted_same_span <- y[matched_idx]
      } else {
        matched_idx <- integer(0)
        ma <- numeric(0)
        adjusted_same_span <- numeric(0)
      }

      if (length(ma) != site51$n_smoothed[i]) {
        stop("Number of retained MA observations disagrees with 51: ",
             sid, " / ", v, " / MA", w)
      }
      if (any(!is.finite(ma)) || any(!is.finite(adjusted_same_span))) {
        stop("Nonfinite data encountered: ", sid, " / ", v, " / MA", w)
      }

      toe_recalculated <- NA_real_
      n_ma <- n_adjusted <- s_ma <- s_adjusted <- NA_real_
      n_ratio <- s_ratio <- NA_real_
      n_reduction_pct <- abs_s_change_pct <- NA_real_
      sign_changed <- NA
      baseline_years <- NA_integer_

      if (length(ma) >= min_smoothed_years) {
        m <- calculate_toe(ma)
        a <- calculate_toe(adjusted_same_span)
        toe_recalculated <- as.numeric(m$ToE_A)
        if (!valid_toe(toe_recalculated)) toe_recalculated <- NA_real_

        # calculate_toe() reports N and S rounded to 4 decimals, which
        # is sufficient for the table and EXACTLY the same method as 51.
        # Recompute unrounded N and S solely to avoid ratio-rounding bias.
        baseline_years <- min(floor(length(ma) / 2), 10L)
        n_ma <- stats::sd(ma[seq_len(baseline_years)])
        n_adjusted <- stats::sd(adjusted_same_span[seq_len(baseline_years)])
        s_ma <- unname(stats::coef(stats::lm(ma ~ seq_along(ma)))[2])
        s_adjusted <- unname(stats::coef(stats::lm(
          adjusted_same_span ~ seq_along(adjusted_same_span)))[2])

        # Independent consistency check against the official function.
        if (abs(n_ma - as.numeric(m$baseline_noise)) > 0.000055 ||
            abs(n_adjusted - as.numeric(a$baseline_noise)) > 0.000055 ||
            abs(s_ma - as.numeric(m$slope_A)) > 0.000055 ||
            abs(s_adjusted - as.numeric(a$slope_A)) > 0.000055) {
          stop("N/slope calculation disagrees with calculate_toe(): ",
               sid, " / ", v, " / MA", w)
        }
        n_ratio <- safe_ratio(n_ma, n_adjusted)
        s_ratio <- safe_ratio(abs(s_ma), abs(s_adjusted))
        n_reduction_pct <- if (is.finite(n_ratio)) 100 * (1 - n_ratio) else NA_real_
        abs_s_change_pct <- if (is.finite(s_ratio)) 100 * (s_ratio - 1) else NA_real_
        sign_changed <- (sign(s_ma) != sign(s_adjusted))
      }

      # Archive verification reproduces the exact 51 ToE filter and rounding.
      toe51 <- site51$toe_ma[i]
      both_na <- is.na(toe51) && is.na(toe_recalculated)
      both_close <- is.finite(toe51) && is.finite(toe_recalculated) &&
        abs(toe51 - toe_recalculated) <= comparison_tolerance_years
      if (!(both_na || both_close)) {
        stop("STOP: Recomputed ToE differs from saved 51 results: ",
             sid, " / ", v, " / MA", w,
             " (saved=", toe51, ", new=", toe_recalculated, ")")
      }

      # Also verify exact existing MA5/MA8 archive results.
      if (w %in% c(5L, 8L)) {
        ai <- match(sid, archive$site_id)
        archive_toe <- as.numeric(archive[[paste0(v, "_ma", w, "_toe")]][ai])
        same_na <- is.na(archive_toe) && is.na(toe_recalculated)
        close <- is.finite(archive_toe) && is.finite(toe_recalculated) &&
          abs(archive_toe - toe_recalculated) <= comparison_tolerance_years
        if (!(same_na || close)) {
          stop("STOP: MA5/MA8 value differs from 04 archive: ",
               sid, " / ", v, " / MA", w)
        }
      }

      rows[[i]] <- data.frame(
        site_id = sid, flux = v, window = w,
        n_smoothed = length(ma), baseline_years = baseline_years,
        toe_ma = toe_recalculated,
        N_adjusted_matched = n_adjusted, N_MA = n_ma,
        signed_S_adjusted_matched = s_adjusted, signed_S_MA = s_ma,
        absS_adjusted_matched = abs(s_adjusted), absS_MA = abs(s_ma),
        N_ratio_MA_to_adjusted = n_ratio,
        absS_ratio_MA_to_adjusted = s_ratio,
        N_reduction_pct = n_reduction_pct,
        absS_change_pct = abs_s_change_pct,
        slope_sign_changed = sign_changed,
        retained_for_figure6 = is.finite(toe_recalculated),
        stringsAsFactors = FALSE
      )
      n_recalculated <- n_recalculated + 1L
    }
  }
}

if (any(vapply(rows, is.null, logical(1)))) {
  stop("Internal error: some rows of script 51 were not recomputed.")
}
detail <- do.call(rbind, rows)
row.names(detail) <- NULL

# 4. Rebuild Figure 6 eligibility and verify BOTH plotted panels --------------
eligible <- detail[detail$retained_for_figure6, , drop = FALSE]
if (!nrow(eligible)) stop("No eligible MA results were found.")

pair_key <- paste(eligible$flux, eligible$site_id, sep = "||")
valid_window_count <- tapply(eligible$window, pair_key,
                             function(x) length(unique(x)))
fixed_keys <- names(valid_window_count)[valid_window_count == length(windows)]
fixed <- eligible[pair_key %in% fixed_keys, , drop = FALSE]
if (!nrow(fixed)) stop("No fixed-cohort sites are valid for all MA windows.")

# Verify the fixed site roster is the one already used by script 51.
fixed_list_file <- file.path(input_dir, "51_MA3to10_fixed_cohort_sites.csv")
if (file.exists(fixed_list_file)) {
  fixed51 <- read.csv(fixed_list_file, stringsAsFactors = FALSE,
                      check.names = FALSE)
  assert_columns(fixed51, c("site_id", "flux"), "51 fixed-site roster")
  expected_fixed <- sort(unique(paste(fixed51$flux, fixed51$site_id, sep = "||")))
  actual_fixed <- sort(unique(paste(fixed$flux, fixed$site_id, sep = "||")))
  if (!identical(expected_fixed, actual_fixed)) {
    stop("Fixed cohort does not match script 51's fixed-site roster.")
  }
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  unname(stats::median(x))
}

one_summary_row <- function(df, flux, w, cohort) {
  x <- df[df$flux == flux & df$window == w, , drop = FALSE]
  if (!nrow(x)) stop("No records for ", cohort, " ", flux, " MA", w)
  data.frame(
    cohort = cohort, flux = flux, window = w, n = nrow(x),
    median_N_adjusted_matched = safe_median(x$N_adjusted_matched),
    median_N_MA = safe_median(x$N_MA),
    median_N_reduction_pct = safe_median(x$N_reduction_pct),
    median_absS_adjusted_matched = safe_median(x$absS_adjusted_matched),
    median_absS_MA = safe_median(x$absS_MA),
    median_absS_change_pct = safe_median(x$absS_change_pct),
    median_toe_ma_years = safe_median(x$toe_ma),
    n_N_ratios = sum(is.finite(x$N_reduction_pct)),
    n_S_ratios = sum(is.finite(x$absS_change_pct)),
    n_slope_sign_changes = sum(x$slope_sign_changed, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

summary_rows <- list()
for (cohort in c("fixed", "all_eligible")) {
  d <- if (cohort == "fixed") fixed else eligible
  for (v in fluxes) {
    for (w in windows) {
      summary_rows[[length(summary_rows) + 1L]] <-
        one_summary_row(d, v, w, cohort)
    }
  }
}
summary_numeric <- do.call(rbind, summary_rows)
row.names(summary_numeric) <- NULL

# Check all 48 summary points against the EXISTING Figure 6 plotting CSV.
if (nrow(plot52) != nrow(summary_numeric)) {
  stop("Figure 6 point count differs from saved 52 plotting data.")
}
plot_checks <- vector("list", nrow(summary_numeric))
for (i in seq_len(nrow(summary_numeric))) {
  s <- summary_numeric[i, , drop = FALSE]
  which_panel <- if (s$cohort == "fixed") {
    grepl("^A\\.", plot52$panel)
  } else {
    grepl("^B\\.", plot52$panel)
  }
  k <- which(plot52$flux == s$flux &
               as.integer(plot52$window) == s$window & which_panel)
  if (length(k) != 1L) stop("52 plotting data row not found exactly once: ",
                            s$cohort, "/", s$flux, "/MA", s$window)
  pass_n <- (as.integer(plot52$n[k]) == s$n)
  pass_toe <- is.finite(plot52$median_toe[k]) &&
    abs(as.numeric(plot52$median_toe[k]) - s$median_toe_ma_years) <=
    comparison_tolerance_years
  plot_checks[[i]] <- data.frame(
    cohort = s$cohort, flux = s$flux, window = s$window,
    n_52 = as.integer(plot52$n[k]), n_56 = s$n,
    median_toe_52 = as.numeric(plot52$median_toe[k]),
    median_toe_56 = s$median_toe_ma_years,
    n_match = pass_n, toe_match = pass_toe,
    stringsAsFactors = FALSE
  )
  if (!(pass_n && pass_toe)) {
    stop("STOP: Table cohort/ToE differs from Figure 6: ",
         s$cohort, "/", s$flux, "/MA", s$window)
  }
}
validation <- do.call(rbind, plot_checks)

# 5. Simple, supplementary-ready tables -------------------------------------
# Each N/S pair displays network medians for adjusted matched-span -> MA.
# Percentage columns display median of per-site paired percentage changes.
format_pair <- function(a, b, digits = 2) {
  sprintf(paste0("%.", digits, "f -> %.", digits, "f"), a, b)
}
format_num <- function(x, digits = 1) {
  ifelse(is.finite(x), sprintf(paste0("%+.", digits, "f"), x), "NA")
}

make_paper_table <- function(cohort) {
  s <- summary_numeric[summary_numeric$cohort == cohort, , drop = FALSE]
  data.frame(
    Flux = s$flux,
    MA_window = paste0("MA", s$window),
    n = s$n,
    Median_N_adjusted_to_MA = format_pair(s$median_N_adjusted_matched,
                                           s$median_N_MA, 2),
    Median_N_reduction_percent = format_num(s$median_N_reduction_pct, 1),
    Median_absS_adjusted_to_MA = format_pair(s$median_absS_adjusted_matched,
                                              s$median_absS_MA, 2),
    Median_absS_change_percent = format_num(s$median_absS_change_pct, 1),
    Median_ToE_MA_years = sprintf("%.2f", s$median_toe_ma_years),
    stringsAsFactors = FALSE
  )
}
fixed_table <- make_paper_table("fixed")
all_table <- make_paper_table("all_eligible")

# 6. Save ONLY brand-new files, after ALL validation passes -----------------
# The collision check is repeated immediately before writing.
if (any(file.exists(output_files))) {
  stop("One or more 56 output files now exist; refusing to overwrite anything.")
}
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

write.csv(fixed_table, file_fixed, row.names = FALSE, na = "NA")
write.csv(all_table, file_all, row.names = FALSE, na = "NA")
write.csv(summary_numeric, file_numeric, row.names = FALSE, na = "NA")
write.csv(detail, file_detail, row.names = FALSE, na = "NA")
write.csv(validation, file_check, row.names = FALSE, na = "NA")

log_lines <- c(
  "56: MA3-to-MA10 N and absolute-slope supplementary tables",
  paste("Run:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  "All existing scripts, results, and figures were read-only.",
  paste("Rows recomputed and checked against script 51:", n_recalculated),
  paste("Figure 6 points matched to script 52:", nrow(validation),
        "of", nrow(validation)),
  "Archive MA5/MA8 cross-checks: passed for every available site/flux.",
  "Original MA smoothing: zoo::rollmean(), center-aligned, windows 3 to 10.",
  "At least 12 retained MA observations, original 150-year ToE filter.",
  "Baseline: first min(floor(n/2), 10) available years.",
  "Each adjusted comparator uses EXACTLY the same retained positions as its MA.",
  "Percent columns are medians of within-site paired changes; not ratios of medians.",
  "Positive N reduction % = less baseline noise after MA.",
  "Positive absolute slope change % = larger |S| after MA.",
  "Fixed group includes only sites with valid MA3--MA10 ToE for every window.",
  "All-eligible group allows the sites to change at each window.",
  "Even the fixed cohort loses edge years as MA window size increases.",
  "No figures created.",
  "Units: N, g C m^-2 yr^-1; |S|, g C m^-2 yr^-2; ToE, years.",
  "",
  "NEW FILES:", paste("  ", output_files)
)
writeLines(log_lines, file_log)

cat("\nSUCCESS: 56 supplementary analysis complete.\n")
cat("Validated", n_recalculated, "site-flux-window rows against 51 and",
    nrow(validation), "Figure 6 points against 52.\n")
cat("\nFixed-cohort summary:\n")
print(fixed_table, row.names = FALSE)
cat("\nAll-eligible summary:\n")
print(all_table, row.names = FALSE)
cat("\nNew output files:\n", paste(output_files, collapse = "\n"), "\n")
