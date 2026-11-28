# Plot changes in ToE after adjustment.

rm(list = ls())

library(ggplot2)

root <- getwd()

toe_file <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
stats_file <- file.path(root, "DATA_OUTPUT", "05_statistics_primary_REFRESH.csv")

fig_dir <- file.path(root, "FIGURES", "main")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

toe <- read.csv(toe_file, stringsAsFactors = FALSE)
stats <- read.csv(stats_file, stringsAsFactors = FALSE)

make_delta_df <- function(toe, var) {

  group_col <- paste0("group_", var)
  status_col <- paste0("status_", var)
  raw_col <- paste0(var, "_raw_toe")
  adj_col <- paste0(var, "_adj_toe")

  dat <- toe[
    toe[[group_col]] %in% c("A", "B", "C") &
      toe[[status_col]] == "adjusted" &
      !is.na(toe[[raw_col]]) &
      !is.na(toe[[adj_col]]),
  ]

  data.frame(
    site_id = dat$site_id,
    variable = var,
    delta_toe = dat[[adj_col]] - dat[[raw_col]],
    stringsAsFactors = FALSE
  )
}

plot_df <- rbind(
  make_delta_df(toe, "NEE"),
  make_delta_df(toe, "GPP"),
  make_delta_df(toe, "RECO")
)

plot_df$variable <- factor(
  plot_df$variable,
  levels = c("NEE", "GPP", "RECO")
)

ann <- data.frame()

for (var in c("NEE", "GPP", "RECO")) {

  s <- stats[stats$variable == var, ]

  n_total <- s$adjusted_n
  n_decrease <- s$decrease_n
  decrease_pct <- round(100 * s$decrease_fraction)

  p_label <- ifelse(
    s$binomial_p < 0.001,
    "p < 0.001",
    paste0("p = ", signif(s$binomial_p, 2))
  )

  label <- paste0(
    n_decrease, "/", n_total,
    " decreased (", decrease_pct, "%)\n",
    p_label, "\n",
    "Median \u0394ToE = ", round(s$delta_median, 2), " yr\n",
    "Mean \u0394ToE = ", round(s$delta_mean, 2), " yr"
  )

  ann <- rbind(
    ann,
    data.frame(
      variable = var,
      x = var,
      y = 24,
      label = label,
      stringsAsFactors = FALSE
    )
  )
}

ann$variable <- factor(
  ann$variable,
  levels = c("NEE", "GPP", "RECO")
)

p <- ggplot(
  plot_df,
  aes(x = variable, y = delta_toe, fill = variable)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.6,
    color = "black"
  ) +
  geom_violin(
    width = 0.8,
    alpha = 0.65,
    color = NA,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    fill = "white",
    color = "gray25",
    linewidth = 0.45
  ) +
  geom_jitter(
    width = 0.08,
    size = 1.4,
    alpha = 0.55,
    color = "gray25"
  ) +
  geom_text(
    data = ann,
    aes(x = x, y = y, label = label),
    inherit.aes = FALSE,
    size = 3.3,
    lineheight = 1.03
  ) +
  scale_fill_manual(
    values = c(
      "NEE" = "#8da0cb",
      "GPP" = "#a6dba0",
      "RECO" = "#fb8072"
    )
  ) +
  coord_cartesian(
    ylim = c(-20, 26)
  ) +
  labs(
    x = NULL,
    y = expression(Delta * "ToE (years)"),
    caption = ""
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 12, face = "bold"),
    axis.text.y = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    plot.caption = element_text(
      size = 9,
      color = "gray40",
      face = "italic",
      hjust = 1
    ),
    plot.margin = margin(8, 12, 8, 8)
  )

ggsave(
  filename = file.path(fig_dir, "Figure2_delta_toe_distribution.png"),
  plot = p,
  width = 9,
  height = 6,
  dpi = 400
)

ggsave(
  filename = file.path(fig_dir, "Figure2_delta_toe_distribution.pdf"),
  plot = p,
  width = 9,
  height = 6
)

cat("Figure 2 saved:\n")
cat(file.path(fig_dir, "Figure2_delta_toe_distribution.png"), "\n")
cat(file.path(fig_dir, "Figure2_delta_toe_distribution.pdf"), "\n")




