# Plot median ToE for fixed and window-specific site groups.

rm(list = ls())

root <- getwd()
in_file <- file.path(root, "DATA_OUTPUT", "51_MA3to10_site_level.csv")
out_dir <- file.path(root, "DATA_OUTPUT")
fig_dir <- file.path(root, "FIGURES", "discussion")

if (!file.exists(in_file)) {
  stop("Input file not found: ", in_file,
       "\nPlease make sure 51_MA3to10_site_level.csv exists.")
}

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

needed_pkgs <- c("ggplot2", "dplyr")
not_installed <- needed_pkgs[!vapply(needed_pkgs, requireNamespace,
                                     logical(1), quietly = TRUE)]
if (length(not_installed)) {
  stop("Install missing packages first: install.packages(c(",
       paste(sprintf('\"%s\"', not_installed), collapse = ", "), "))")
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
})

windows <- 3:10
flux_levels <- c("NEE", "GPP", "RECO")

dat <- read.csv(in_file, stringsAsFactors = FALSE, check.names = FALSE)

# keep only MA 3:10 and valid ToE values
dat <- dat %>%
  filter(window %in% windows) %>%
  filter(is.finite(toe_ma)) %>%
  filter(!is.na(site_id), !is.na(flux))

dat$flux <- factor(dat$flux, levels = flux_levels)

# Panel A: fixed cohort
# same site-flux records must be present at every window from 3 to 10
fixed_ids <- dat %>%
  group_by(flux, site_id) %>%
  summarise(n_windows = n_distinct(window), .groups = "drop") %>%
  filter(n_windows == length(windows))

fixed_dat <- dat %>%
  inner_join(fixed_ids[, c("flux", "site_id")], by = c("flux", "site_id"))

fixed_sum <- fixed_dat %>%
  group_by(flux, window) %>%
  summarise(
    median_toe = median(toe_ma, na.rm = TRUE),
    n = n_distinct(site_id),
    .groups = "drop"
  ) %>%
  mutate(panel = "A. Same sites across all windows")

# label only first point in fixed panel
fixed_labels <- fixed_sum %>%
  filter(window == min(windows)) %>%
  mutate(label = paste0("n=", n))

# Panel B: all eligible
# window-specific eligible site-flux records
all_sum <- dat %>%
  group_by(flux, window) %>%
  summarise(
    median_toe = median(toe_ma, na.rm = TRUE),
    n = n_distinct(site_id),
    .groups = "drop"
  ) %>%
  mutate(panel = "B. All eligible sites at each window",
         label = paste0("n=", n))

# Combined plotting data
plot_dat <- bind_rows(fixed_sum, all_sum)
plot_dat$panel <- factor(plot_dat$panel,
                         levels = c("A. Same sites across all windows", "B. All eligible sites at each window"))

label_dat <- bind_rows(
  fixed_labels %>%
    mutate(panel = "A. Same sites across all windows") %>%
    select(flux, window, median_toe, n, panel, label),
  all_sum %>%
    select(flux, window, median_toe, n, panel, label)
)

label_dat$panel <- factor(label_dat$panel,
                          levels = c("A. Same sites across all windows", "B. All eligible sites at each window"))
label_dat$flux <- factor(label_dat$flux, levels = flux_levels)

# Save summary tables
write.csv(fixed_sum,
          file.path(out_dir, "52_MA3to10_fixed_cohort_summary.csv"),
          row.names = FALSE)

write.csv(select(all_sum, -label),
          file.path(out_dir, "52_MA3to10_all_eligible_summary.csv"),
          row.names = FALSE)

write.csv(select(plot_dat, -label),
          file.path(out_dir, "52_MA3to10_two_panel_plot_data.csv"),
          row.names = FALSE)

# Restore the paper layout. Show sample sizes at selected windows only.
col_map <- c(NEE = "#6C83BE", GPP = "#3C9A67", RECO = "#D97A55")
shape_map <- c(NEE = 16, GPP = 17, RECO = 15)
line_map <- c(NEE = "solid", GPP = "dashed", RECO = "dotted")
labels <- label_dat %>%
  filter(panel == "A. Same sites across all windows" | window %in% c(3, 5, 8, 10)) %>%
  mutate(label_y = median_toe + case_when(
    panel == "B. All eligible sites at each window" & window == 3 & flux == "NEE" ~ 1.05,
    panel == "B. All eligible sites at each window" & window == 3 & flux == "RECO" ~ 0.05,
    panel == "B. All eligible sites at each window" & window == 10 & flux == "NEE" ~ 0.95,
    TRUE ~ 0.38),
    label_x = window + case_when(
      panel == "A. Same sites across all windows" & flux == "NEE" ~ -0.10,
      panel == "A. Same sites across all windows" & flux == "RECO" ~ 0.12,
      panel == "B. All eligible sites at each window" & window == 3 & flux == "NEE" ~ -0.12,
      panel == "B. All eligible sites at each window" & window == 3 & flux == "RECO" ~ 0.12,
      panel == "B. All eligible sites at each window" & window == 10 & flux == "NEE" ~ -0.12,
      panel == "B. All eligible sites at each window" & window == 10 & flux == "GPP" ~ 0.10,
      TRUE ~ 0))

p <- ggplot(plot_dat, aes(window, median_toe, color = flux, shape = flux,
                          linetype = flux, group = flux)) +
  geom_line(linewidth = 0.9) + geom_point(size = 3.0) +
  geom_text(data = labels, aes(x = label_x, y = label_y, label = label),
            show.legend = FALSE, size = 3.5) +
  facet_wrap(~panel, ncol = 1, scales = "fixed") +
  scale_x_continuous(breaks = windows, expand = expansion(add = 0.45)) +
  scale_y_continuous(breaks = seq(5, 17.5, 2.5)) +
  coord_cartesian(ylim = c(4.3, 17.8)) +
  scale_color_manual(values = col_map, name = NULL) +
  scale_shape_manual(values = shape_map, name = NULL) +
  scale_linetype_manual(values = line_map, name = NULL) +
  labs(x = "Centered moving-average window (observations)",
       y = "Median observational ToE (years)") +
  theme_classic(base_size = 16) +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 15),
        panel.spacing = grid::unit(1.4, "lines"),
        axis.title = element_text(size = 15), axis.text = element_text(size = 13))

ggsave(file.path(fig_dir, "52_MA3to10_two_panel_ToE.png"), p,
       width = 11, height = 13, dpi = 450, bg = "white")
ggsave(file.path(fig_dir, "52_MA3to10_two_panel_ToE.pdf"), p,
       width = 11, height = 13, bg = "white")
