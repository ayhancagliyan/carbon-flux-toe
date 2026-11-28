# Summarize in-sample ridge regression fit.

rm(list = ls())

root <- getwd()

toe_file <- file.path(
  root,
  "DATA_OUTPUT",
  "04_toe_results_filtered.csv"
)

meta_file <- file.path(
  root,
  "DATA_INPUT",
  "site_metadata.csv"
)

out_dir <- file.path(root, "DATA_OUTPUT")

toe <- read.csv(toe_file, stringsAsFactors = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)

# Helpers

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

safe_sd <- function(x) {
  if (length(x) <= 1 || all(is.na(x))) return(NA_real_)
  sd(x, na.rm = TRUE)
}

# Merge metadata group columns if needed

meta_groups <- meta[, c("site_id", "group_NEE", "group_GPP", "group_RECO")]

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

# Detect available R2 columns

cat("\nAvailable R2-like columns:\n")
print(grep("R2|r2|CV|cv", names(toe), value = TRUE))

# Expected in-sample columns may be:
#   R2_NEE, R2_GPP, R2_RECO
# or similar.
# This helper finds the first matching column.

find_col <- function(possible_names, df_names) {
  hit <- possible_names[possible_names %in% df_names]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

# Build site-level long table

site_rows <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  group_col  <- paste0("group_", var)
  status_col <- paste0("status_", var)
  raw_col    <- paste0(var, "_raw_toe")
  adj_col    <- paste0(var, "_adj_toe")

  r2_col <- find_col(
    c(
      paste0("R2_", var),
      paste0(var, "_R2"),
      paste0("r2_", var),
      paste0(var, "_r2")
    ),
    names(toe)
  )

  cv_col <- find_col(
    c(
      paste0("R2_CV_", var),
      paste0("CV_R2_", var),
      paste0("cv_R2_", var),
      paste0(var, "_R2_CV"),
      paste0(var, "_CV_R2")
    ),
    names(toe)
  )

  dat <- toe[
    is_ABC(toe[[group_col]]),
  ]

  for (i in seq_len(nrow(dat))) {

    status <- dat[[status_col]][i]

    raw_toe <- dat[[raw_col]][i]
    adj_toe <- dat[[adj_col]][i]

    delta <- NA_real_
    delta_class <- NA_character_

    if (!is.na(raw_toe) && !is.na(adj_toe)) {
      delta <- adj_toe - raw_toe
      delta_class <- ifelse(delta < 0, "decreased", "not_decreased")
    }

    site_rows <- rbind(
      site_rows,
      data.frame(
        site_id = dat$site_id[i],
        variable = var,
        group = dat[[group_col]][i],
        status = status,
        raw_toe = raw_toe,
        adj_toe = adj_toe,
        delta_toe = delta,
        delta_class = delta_class,
        R2_in_sample = ifelse(!is.na(r2_col), dat[[r2_col]][i], NA_real_),
        R2_CV = ifelse(!is.na(cv_col), dat[[cv_col]][i], NA_real_),
        stringsAsFactors = FALSE
      )
    )
  }
}

# R2 summary for adjusted sites only

r2_summary <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  dat <- site_rows[
    site_rows$variable == var &
      site_rows$status == "adjusted" &
      !is.na(site_rows$R2_in_sample),
  ]

  cv_available <- any(!is.na(dat$R2_CV))

  r2_summary <- rbind(
    r2_summary,
    data.frame(
      variable = var,
      adjusted_n = nrow(dat),
      R2_mean = round(safe_mean(dat$R2_in_sample), 3),
      R2_median = round(safe_median(dat$R2_in_sample), 3),
      R2_sd = round(safe_sd(dat$R2_in_sample), 3),
      R2_min = ifelse(nrow(dat) > 0, round(min(dat$R2_in_sample, na.rm = TRUE), 3), NA),
      R2_max = ifelse(nrow(dat) > 0, round(max(dat$R2_in_sample, na.rm = TRUE), 3), NA),
      CV_R2_available = cv_available,
      CV_R2_mean = ifelse(cv_available, round(safe_mean(dat$R2_CV), 3), NA),
      CV_R2_median = ifelse(cv_available, round(safe_median(dat$R2_CV), 3), NA),
      CV_R2_negative_n = ifelse(cv_available, sum(dat$R2_CV < 0, na.rm = TRUE), NA),
      stringsAsFactors = FALSE
    )
  )
}

# R2 by ToE response group: decreased vs not decreased

delta_group_summary <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  dat <- site_rows[
    site_rows$variable == var &
      site_rows$status == "adjusted" &
      !is.na(site_rows$R2_in_sample) &
      !is.na(site_rows$delta_class),
  ]

  for (cls in c("decreased", "not_decreased")) {

    sub <- dat[dat$delta_class == cls, ]

    cv_available <- any(!is.na(sub$R2_CV))

    delta_group_summary <- rbind(
      delta_group_summary,
      data.frame(
        variable = var,
        delta_class = cls,
        n = nrow(sub),
        R2_mean = round(safe_mean(sub$R2_in_sample), 3),
        R2_median = round(safe_median(sub$R2_in_sample), 3),
        CV_R2_mean = ifelse(cv_available, round(safe_mean(sub$R2_CV), 3), NA),
        CV_R2_median = ifelse(cv_available, round(safe_median(sub$R2_CV), 3), NA),
        stringsAsFactors = FALSE
      )
    )
  }
}

# no-signal count summary

no_signal_summary <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  dat <- site_rows[site_rows$variable == var, ]

  no_signal_summary <- rbind(
    no_signal_summary,
    data.frame(
      variable = var,
      total_ABC = nrow(dat),
      adjusted_n = sum(dat$status == "adjusted", na.rm = TRUE),
      no_signal_n = sum(dat$status == "no_circulation_signal", na.rm = TRUE),
      insufficient_n = sum(dat$status == "insufficient_data", na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  )
}

# Save outputs

write.csv(
  site_rows,
  file.path(out_dir, "22_ridge_R2_site_level.csv"),
  row.names = FALSE
)

write.csv(
  r2_summary,
  file.path(out_dir, "22_ridge_R2_summary.csv"),
  row.names = FALSE
)

write.csv(
  delta_group_summary,
  file.path(out_dir, "22_ridge_R2_delta_groups.csv"),
  row.names = FALSE
)

write.csv(
  no_signal_summary,
  file.path(out_dir, "22_ridge_R2_no_signal_summary.csv"),
  row.names = FALSE
)

cat("\nDONE.\n\n")

cat("R2 summary:\n")
print(r2_summary)

cat("\nR2 by ToE response group:\n")
print(delta_group_summary)

cat("\nNo-signal summary:\n")
print(no_signal_summary)

cat("\nSaved outputs:\n")
cat(file.path(out_dir, "22_ridge_R2_site_level.csv"), "\n")
cat(file.path(out_dir, "22_ridge_R2_summary.csv"), "\n")
cat(file.path(out_dir, "22_ridge_R2_delta_groups.csv"), "\n")
cat(file.path(out_dir, "22_ridge_R2_no_signal_summary.csv"), "\n")
