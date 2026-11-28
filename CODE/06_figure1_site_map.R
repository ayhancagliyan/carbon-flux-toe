# Map the flux tower sites.

rm(list = ls())

library(ggplot2)
library(maps)

# Paths

root <- getwd()

shuttle_file <- file.path(getwd(), "DATA_INPUT", "fluxnet_shuttle_snapshot_clean_20260507.csv")

metadata_file <- file.path(
  root,
  "DATA_INPUT",
  "site_metadata.csv"
)

fig_dir <- file.path(
  root,
  "FIGURES",
  "main"
)

dir.create(
  fig_dir,
  recursive = TRUE,
  showWarnings = FALSE
)

# Load data

shuttle <- read.csv(
  shuttle_file,
  stringsAsFactors = FALSE
)

meta <- read.csv(
  metadata_file,
  stringsAsFactors = FALSE
)

world <- map_data("world")

# Prepare Shuttle background sites

all_sites <- shuttle[, c(
  "site_id",
  "location_lat",
  "location_long"
)]

names(all_sites) <- c(
  "site_id",
  "lat",
  "lon"
)

all_sites <- all_sites[
  !is.na(all_sites$lat) &
    !is.na(all_sites$lon),
]
all_sites <- all_sites[!duplicated(all_sites$site_id), ]

# Remove sites already represented in the compiled metadata foreground layer
short_sites <- all_sites[
  !all_sites$site_id %in% meta$site_id,
]

short_sites$duration_class <- "<12 yr"

# Prepare compiled candidate sites

meta$record_span <- meta$last_year - meta$first_year + 1

meta$duration_class <- ifelse(
  meta$record_span >= 25,
  ">=25 yr",
  ifelse(
    meta$record_span >= 20,
    "20-24 yr",
    ifelse(
      meta$record_span >= 15,
      "15-19 yr",
      ifelse(
        meta$record_span >= 12,
        "12-14 yr",
        "<12 yr"
      )
    )
  )
)

plot_sites <- meta[, c(
  "site_id",
  "lat",
  "lon",
  "duration_class"
)]

# Combine short Shuttle sites and compiled candidate sites into one plotting table
map_sites <- rbind(
  short_sites[, c("site_id", "lat", "lon", "duration_class")],
  plot_sites
)

duration_levels <- c(
  ">=25 yr",
  "20-24 yr",
  "15-19 yr",
  "12-14 yr",
  "<12 yr"
)

map_sites$duration_class <- factor(
  map_sites$duration_class,
  levels = duration_levels
)

# Counts and legend labels

duration_counts <- table(map_sites$duration_class)

legend_labels <- c(
  ">=25 yr" = paste0(">=25 yr (n = ", duration_counts[">=25 yr"], ")"),
  "20-24 yr" = paste0("20-24 yr (n = ", duration_counts["20-24 yr"], ")"),
  "15-19 yr" = paste0("15-19 yr (n = ", duration_counts["15-19 yr"], ")"),
  "12-14 yr" = paste0("12-14 yr (n = ", duration_counts["12-14 yr"], ")"),
  "<12 yr" = paste0("<12 yr (n = ", duration_counts["<12 yr"], ")")
)

# Plot

p <- ggplot() +
  geom_polygon(
    data = world,
    aes(
      x = long,
      y = lat,
      group = group
    ),
    fill = "gray96",
    color = "gray82",
    linewidth = 0.2
  ) +

  # <12 yr Shuttle sites
  geom_point(
    data = map_sites[map_sites$duration_class == "<12 yr", ],
    aes(
      x = lon,
      y = lat,
      shape = duration_class,
      fill = duration_class
    ),
    color = "gray45",
    alpha = 0.55,
    size = 0.9
  ) +

  # 12+ yr compiled candidate sites
  geom_point(
    data = map_sites[map_sites$duration_class != "<12 yr", ],
    aes(
      x = lon,
      y = lat,
      shape = duration_class,
      fill = duration_class
    ),
    color = "black",
    linewidth = 0.22,
    size = 2.0,
    alpha = 0.95
  ) +

  scale_shape_manual(
    name = "Calendar record span",
    values = c(
      ">=25 yr" = 23,
      "20-24 yr" = 21,
      "15-19 yr" = 22,
      "12-14 yr" = 24,
      "<12 yr" = 20
    ),
    labels = legend_labels,
    drop = FALSE
  ) +

  scale_fill_manual(
    name = "Calendar record span",
    values = c(
      ">=25 yr" = "#b2182b",
      "20-24 yr" = "#ef8a62",
      "15-19 yr" = "#67a9cf",
      "12-14 yr" = "gray55",
      "<12 yr" = "gray55"
    ),
    labels = legend_labels,
    drop = FALSE
  ) +

  coord_quickmap(
    xlim = c(-180, 180),
    ylim = c(-60, 85)
  ) +

  labs(
    x = NULL,
    y = NULL
  ) +

  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.title = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    plot.margin = margin(5, 5, 5, 5)
  ) +

  guides(
    shape = guide_legend(
      nrow = 1,
      override.aes = list(size = 3, alpha = 1)
    ),
    fill = guide_legend(
      nrow = 1,
      override.aes = list(size = 3, alpha = 1)
    )
  )

# Save

ggsave(
  filename = file.path(fig_dir, "Figure1_site_network_map.png"),
  plot = p,
  width = 11,
  height = 6,
  dpi = 400
)

ggsave(
  filename = file.path(fig_dir, "Figure1_site_network_map.pdf"),
  plot = p,
  width = 11,
  height = 6
)

cat("Figure 1 saved:\n")
cat(file.path(fig_dir, "Figure1_site_network_map.png"), "\n")
cat(file.path(fig_dir, "Figure1_site_network_map.pdf"), "\n\n")

cat("Calendar record span counts:\n")
print(duration_counts)


