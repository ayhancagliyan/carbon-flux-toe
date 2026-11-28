if (!requireNamespace("cowplot", quietly = TRUE)) stop("Missing package: cowplot")
library(cowplot)

# Map the direction of ToE changes.

rm(list = ls())

library(ggplot2)
library(maps)
library(cowplot)

root <- getwd()

toe_file  <- file.path(root, "DATA_OUTPUT", "04_toe_results_filtered.csv")
meta_file <- file.path(root, "DATA_INPUT", "site_metadata.csv")
fig_dir   <- file.path(root, "FIGURES", "main")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

toe  <- read.csv(toe_file, stringsAsFactors = FALSE)
meta <- read.csv(meta_file, stringsAsFactors = FALSE)
world <- map_data("world")

toe <- merge(
  toe,
  meta[, c("site_id", "lat", "lon")],
  by = "site_id",
  all.x = TRUE
)

make_map_df <- function(df, var){

  group_col  <- paste0("group_", var)
  status_col <- paste0("status_", var)
  raw_col    <- paste0(var, "_raw_toe")
  adj_col    <- paste0(var, "_adj_toe")

  dat <- df[
    df[[group_col]] %in% c("A","B","C") &
      !is.na(df$lat) &
      !is.na(df$lon),
  ]

  dat$response <- NA_character_

  # No detectable circulation signal
  dat$response[
    dat[[status_col]] == "no_circulation_signal" &
      !is.na(dat[[raw_col]]) &
      !is.na(dat[[adj_col]])
  ] <- "No change"

  # Adjustment decreased ToE
  dat$response[
    dat[[status_col]] == "adjusted" &
      !is.na(dat[[raw_col]]) &
      !is.na(dat[[adj_col]]) &
      dat[[adj_col]] < dat[[raw_col]]
  ] <- "Decrease"

  # Adjustment increased ToE
  dat$response[
    dat[[status_col]] == "adjusted" &
      !is.na(dat[[raw_col]]) &
      !is.na(dat[[adj_col]]) &
      dat[[adj_col]] > dat[[raw_col]]
  ] <- "Increase"

  # Adjusted but numerically unchanged ToE
  dat$response[
    dat[[status_col]] == "adjusted" &
      !is.na(dat[[raw_col]]) &
      !is.na(dat[[adj_col]]) &
      dat[[adj_col]] == dat[[raw_col]]
  ] <- "No change"

  dat <- dat[!is.na(dat$response), ]
  dat$variable <- var

  dat[, c("site_id","lat","lon","variable","response")]
}

map_df <- rbind(
  make_map_df(toe,"NEE"),
  make_map_df(toe,"GPP"),
  make_map_df(toe,"RECO")
)

map_df$variable <- factor(map_df$variable,
                          levels=c("NEE","GPP","RECO"))

map_df$response <- factor(map_df$response,
                          levels=c("Decrease","Increase","No change"))

response_colors <- c(
  "Decrease"="#2166ac",
  "Increase"="#b2182b",
  "No change"="#f4a582"
)

make_global_map <- function(var_label){

  dat <- map_df[map_df$variable==var_label,]
  n_sites <- nrow(dat)

  p_global <- ggplot() +
    geom_polygon(data=world,
                 aes(x=long,y=lat,group=group),
                 fill="gray96", color="gray82", linewidth=0.18) +
    geom_point(data=dat,
               aes(x=lon,y=lat,color=response),
               size=2, alpha=0.95) +
    scale_color_manual(values=response_colors, drop=FALSE) +
    coord_quickmap(xlim=c(-180,180), ylim=c(-55,82)) +
    labs(title=paste0(var_label," (n = ",n_sites,")")) +
    theme_void(base_size=11) +
    theme(
      plot.title=element_text(hjust=.5,size=12,face="bold"),
      legend.position="none",
      plot.margin=margin(2,2,2,2)
    )

  dat_eu <- dat[
    dat$lon>=-12 & dat$lon<=35 &
      dat$lat>=35 & dat$lat<=65,
  ]

  p_eu <- ggplot() +
    geom_polygon(data=world,
                 aes(x=long,y=lat,group=group),
                 fill="gray97", color="gray75", linewidth=.2) +
    geom_point(data=dat_eu,
               aes(x=lon,y=lat,color=response),
               size=2.4, alpha=.98) +
    scale_color_manual(values=response_colors, drop=FALSE) +
    coord_quickmap(xlim=c(-12,35), ylim=c(35,65)) +
    theme_void(base_size=8) +
    theme(
      legend.position="none",
      panel.border=element_rect(color="gray35",fill=NA,linewidth=.35)
    )

  ggdraw(p_global) +
    draw_plot(p_eu, x=.39, y=0, width=.34, height=.34) +
    draw_label("Europe", x=.41, y=.34, hjust=0, size=7)
}

p_nee  <- make_global_map("NEE")
p_gpp  <- make_global_map("GPP")
p_reco <- make_global_map("RECO")

legend_df <- data.frame(
  response=factor(names(response_colors), levels=names(response_colors)),
  x=1:3, y=1
)

legend_plot <- ggplot(legend_df,aes(x=x,y=y,color=response))+
  geom_point(size=3)+
  scale_color_manual(values=response_colors,name=NULL,drop=FALSE)+
  guides(color=guide_legend(nrow=1,override.aes=list(size=3)))+
  theme_void()+
  theme(legend.position="bottom")

shared_legend <- get_legend(legend_plot)

main_row <- plot_grid(p_nee,p_gpp,p_reco,nrow=1,align="h")

final_plot <- plot_grid(main_row,shared_legend,ncol=1,rel_heights=c(1,.08))

ggsave(file.path(fig_dir,"Figure3_spatial_response_maps.png"),
       final_plot,width=13,height=4.8,dpi=400,bg="white")

ggsave(file.path(fig_dir,"Figure3_spatial_response_maps.pdf"),
       final_plot,width=13,height=4.8,bg="white")

cat("Sites shown by variable and response:\n")
print(table(map_df$variable,map_df$response))
