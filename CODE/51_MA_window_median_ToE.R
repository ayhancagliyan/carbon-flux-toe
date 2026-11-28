# Calculate ToE for MA-3 to MA-10.

rm(list = ls())

# 1. Project paths
root <- getwd()
adjusted_dir  <- file.path(root, "DATA_INTERMEDIATE", "adjusted_series")
filtered_file <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
toe_fun_file  <- file.path(root, "CODE", "calculate_toe_function.R")
out_dir       <- file.path(root, "DATA_OUTPUT")
fig_dir       <- file.path(root, "FIGURES", "discussion")

windows <- 3:10
min_smoothed_years <- 12L
toe_limit <- 150
fluxes <- c("NEE", "GPP", "RECO")

for (f in c(filtered_file, toe_fun_file)) {
  if (!file.exists(f)) stop("Missing input file: ", f)
}
if (!dir.exists(adjusted_dir)) stop("Missing adjusted-series folder: ", adjusted_dir)

packages <- c("zoo", "ggplot2", "dplyr")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) {
  stop("Install required packages: ", paste(missing_packages, collapse = ", "))
}
suppressPackageStartupMessages({
  library(zoo)
  library(ggplot2)
  library(dplyr)
})
source(toe_fun_file)
if (!exists("calculate_toe", mode = "function")) stop("calculate_toe() not loaded")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
archive <- read.csv(filtered_file, stringsAsFactors = FALSE, check.names = FALSE)

# 2. Input checks and original site-eligibility rules
needed <- c("site_id")
for (v in fluxes) {
  needed <- c(needed, paste0("group_", v), paste0("status_", v),
              paste0(v, "_raw_toe"), paste0(v, "_adj_toe"),
              paste0(v, "_ma5_toe"), paste0(v, "_ma8_toe"))
}
if (length(setdiff(needed, names(archive)))) {
  stop("Missing columns: ", paste(setdiff(needed, names(archive)), collapse = ", "))
}
if (anyDuplicated(archive$site_id)) stop("Duplicate site IDs in archive")

is_ABC <- function(x) {
  x %in% c("A", "B", "C", "A (>=25 yr)", "B (20-24 yr)", "C (15-19 yr)",
           "A (\u226525 yr)", "B (20\u201324 yr)", "C (15\u201319 yr)")
}
valid_toe <- function(x) is.finite(x) & x >= 0 & x <= toe_limit

# 3. Compute window-specific site ToE using EXACT archive calculation method
records <- list()
count <- 0L
missing_sites <- character(0)

for (i in seq_len(nrow(archive))) {
  site <- as.character(archive$site_id[i])
  eligible <- fluxes[vapply(fluxes, function(v) {
    is_ABC(archive[[paste0("group_", v)]][i]) &&
      archive[[paste0("status_", v)]][i] %in%
      c("adjusted", "no_circulation_signal") &&
      valid_toe(as.numeric(archive[[paste0(v, "_raw_toe")]][i])) &&
      valid_toe(as.numeric(archive[[paste0(v, "_adj_toe")]][i]))
  }, logical(1))]
  if (!length(eligible)) next

  f <- file.path(adjusted_dir, paste0(site, "_adjusted_series.csv"))
  if (!file.exists(f)) {
    missing_sites <- c(missing_sites, site)
    next
  }
  dat <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
  if (!"YEAR" %in% names(dat)) stop("YEAR column missing in ", f)
  dat <- dat[order(dat$YEAR), , drop = FALSE]

  for (v in eligible) {
    col <- paste0(v, "_adj")
    if (!col %in% names(dat)) stop("Missing column ", col, " in ", f)
    y <- as.numeric(dat[[col]])

    for (w in windows) {
      toe <- NA_real_
      n_smoothed <- 0L
      if (length(y) >= w) {
        # Same centered rollmean as 03_calculate_toe.R (including even windows).
        smoothed <- zoo::rollmean(y, k = w, fill = NA_real_, align = "center")
        smoothed <- smoothed[!is.na(smoothed)]
        n_smoothed <- length(smoothed)
        if (n_smoothed >= min_smoothed_years) {
          toe <- as.numeric(calculate_toe(smoothed)$ToE_A)
          if (!valid_toe(toe)) toe <- NA_real_
        }
      }
      count <- count + 1L
      records[[count]] <- data.frame(
        site_id = site, flux = v, window = w,
        n_smoothed = n_smoothed, toe_ma = toe,
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(missing_sites)) {
  stop("Adjusted CSVs missing for eligible sites: ",
       paste(unique(missing_sites), collapse = ", "))
}
if (!length(records)) stop("No eligible site-flux records were found")
site_level <- dplyr::bind_rows(records)

# 4. Automatic archive validation. On failure, do NOT create figures.
checks <- list()
for (v in fluxes) {
  for (w in c(5L, 8L)) {
    computed <- site_level[site_level$flux == v & site_level$window == w,
                           c("site_id", "toe_ma")]
    archived <- archive[, c("site_id", paste0(v, "_ma", w, "_toe"))]
    names(archived)[2] <- "archived_toe"
    check <- merge(computed, archived, by = "site_id", all.x = TRUE,
                   sort = FALSE)
    check$flux <- v
    check$window <- w
    check$match <- (is.na(check$toe_ma) & is.na(check$archived_toe)) |
      (!is.na(check$toe_ma) & !is.na(check$archived_toe) &
         abs(check$toe_ma - check$archived_toe) <= 0.021)
    checks[[length(checks) + 1L]] <- check
  }
}
validation <- dplyr::bind_rows(checks)
write.csv(validation, file.path(out_dir, "51_MA3to10_validation_MA5_MA8.csv"),
          row.names = FALSE)
if (any(is.na(validation$match)) || any(!validation$match, na.rm = TRUE)) {
  print(utils::head(validation[is.na(validation$match) |
                                 !validation$match, ], 12))
  stop("MA-5/MA-8 validation FAILED. No figures saved; inspect validation CSV.")
}
cat("PASS: MA-5 and MA-8 agree with the final archived results.\n")

# 5. Per-window (variable-size) and fixed-cohort summaries
valid <- site_level %>% dplyr::filter(!is.na(toe_ma))
if (!nrow(valid)) stop("No valid MA ToE values after filtering")
summary_all <- valid %>%
  dplyr::group_by(flux, window) %>%
  dplyr::summarise(n_sites = dplyr::n_distinct(site_id),
                   median_toe = median(toe_ma),
                   q25 = unname(quantile(toe_ma, 0.25)),
                   q75 = unname(quantile(toe_ma, 0.75)),
                   .groups = "drop")

fixed_sites <- valid %>%
  dplyr::group_by(flux, site_id) %>%
  dplyr::summarise(n_windows = dplyr::n_distinct(window), .groups = "drop") %>%
  dplyr::filter(n_windows == length(windows)) %>%
  dplyr::select(flux, site_id)
fixed <- valid %>% dplyr::inner_join(fixed_sites, by = c("flux", "site_id"))
summary_fixed <- fixed %>%
  dplyr::group_by(flux, window) %>%
  dplyr::summarise(n_sites = dplyr::n_distinct(site_id),
                   median_toe = median(toe_ma),
                   q25 = unname(quantile(toe_ma, 0.25)),
                   q75 = unname(quantile(toe_ma, 0.75)),
                   .groups = "drop")

write.csv(site_level, file.path(out_dir, "51_MA3to10_site_level.csv"),
          row.names = FALSE)
write.csv(summary_all, file.path(out_dir, "51_MA3to10_summary_all_eligible.csv"),
          row.names = FALSE)
write.csv(summary_fixed, file.path(out_dir, "51_MA3to10_summary_fixed_cohort.csv"),
          row.names = FALSE)
write.csv(fixed_sites, file.path(out_dir, "51_MA3to10_fixed_cohort_sites.csv"),
          row.names = FALSE)

# 6. Journal-oriented plots: no title, subtitle, or top legend.
# Color/shape/line-style key for CAPTION: NEE blue/solid/circle;
# GPP green/dashed/triangle; RECO orange/dotted/square.
palette <- c(NEE = "#6F85BA", GPP = "#39966A", RECO = "#D47759")
shapes <- c(NEE = 16, GPP = 17, RECO = 15)
linetypes <- c(NEE = "solid", GPP = "dashed", RECO = "dotted")

make_plot <- function(df, file_stem, fixed_cohort = FALSE) {
  if (!nrow(df)) return(invisible(FALSE))
  df$flux <- factor(df$flux, levels = fluxes)
  # Preserve important sample-size information without a top explanatory note.
  # Fixed cohort n is constant, so show it only at the first window.
  label_windows <- if (fixed_cohort) 3 else c(3, 5, 8, 10)
  lbl <- df[df$window %in% label_windows, , drop = FALSE]

  p <- ggplot(df, aes(x = window, y = median_toe,
                      color = flux, shape = flux, linetype = flux,
                      group = flux)) +
    geom_line(linewidth = 0.9, na.rm = TRUE) +
    geom_point(size = 2.6, na.rm = TRUE) +
    geom_text(data = lbl, aes(label = paste0("n=", n_sites)),
              inherit.aes = TRUE, show.legend = FALSE,
              vjust = -1.0, size = 2.7, check_overlap = TRUE, na.rm = TRUE) +
    scale_color_manual(values = palette, drop = FALSE) +
    scale_shape_manual(values = shapes, drop = FALSE) +
    scale_linetype_manual(values = linetypes, drop = FALSE) +
    scale_x_continuous(breaks = windows, limits = range(windows)) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.16))) +
    labs(x = "Centered moving-average window (observations)",
         y = "Median observational ToE (years)") +
    theme_classic(base_size = 12) +
    theme(legend.position = "none", plot.title = element_blank(),
          plot.subtitle = element_blank(), axis.text.x = element_text(size = 10),
          plot.margin = margin(10, 13, 8, 10))

  png_path <- file.path(fig_dir, paste0(file_stem, ".png"))
  pdf_path <- file.path(fig_dir, paste0(file_stem, ".pdf"))
  ggplot2::ggsave(png_path, p, width = 9.5, height = 5.6, units = "in",
                  dpi = 500, bg = "white")
  ggplot2::ggsave(pdf_path, p, width = 9.5, height = 5.6, units = "in",
                  device = "pdf", useDingbats = FALSE, bg = "white")
  print(p)
  cat("Saved: ", png_path, "\nSaved: ", pdf_path, "\n", sep = "")
  invisible(TRUE)
}

make_plot(summary_all, "51_MA3to10_median_ToE_all_eligible", FALSE)
if (nrow(summary_fixed)) {
  make_plot(summary_fixed, "51_MA3to10_median_ToE_fixed_cohort", TRUE)
} else {
  warning("No records are eligible across all MA windows 3-10")
}

cat("\n=== Samples by window (all eligible) ===\n")
print(as.data.frame(summary_all[, c("flux", "window", "n_sites", "median_toe")]),
      row.names = FALSE)
cat("\n=== Fixed-cohort number of sites ===\n")
print(as.data.frame(fixed_sites %>% dplyr::count(flux, name = "n_sites")),
      row.names = FALSE)
cat("\nFigure location: ", fig_dir, "\n", sep = "")
cat("Numerical outputs: ", out_dir, "\n", sep = "")
cat("Note: These are controlled smoothing comparisons, not observed emergence dates.\n")
