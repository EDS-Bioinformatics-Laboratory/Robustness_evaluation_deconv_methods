###############################################################################
# Fig_per_celltype_error_plots.R
# Lymph node dataset
# Plot per-cell-type RMSE for rm0 with ST1, ST2, ST3 side by side
###############################################################################

source("Init_env.R")

st_nums <- c(1, 2, 3)

analysis_results <- file.path("../../4_Analysis_results/Results/")

celltype_labels <- c(
  "Adipocytes" = "Adipo",
  "B_cells" = "B",
  "CD4_T_cells" = "CD4 T",
  "CD8_T_cells" = "CD8 T",
  "Endothelial_cells" = "Endo",
  "Fibroblasts" = "Fibro",
  "HSC" = "HSC",
  "Macrophages" = "Macro",
  "Monocytes" = "Mono",
  "Myocytes" = "Myo",
  "Neutrophils" = "Neutro",
  "NK_cells" = "NK",
  "Skeletal_muscle" = "SkeMus"
)

methods_ <- c(
  "cell2location", "RCTD", "CARD", "SCDC",
  "MuSiC", "Stereoscope", "Seurat", "SPOTlight"
)

plot_df <- dplyr::bind_rows(
  lapply(st_nums, function(st_num) {
    x <- readRDS(file.path(analysis_results, paste0("PerCellType_RMSE.rm0.", st_num, "_ST.rds")))
    x$celltype <- rownames(x)
    
    tidyr::pivot_longer(
      x,
      cols = -celltype,
      names_to = "method",
      values_to = "value"
    ) |>
      dplyr::mutate(
        ST_dataset = paste0("ST", st_num),
        celltype_short = ifelse(
          celltype %in% names(celltype_labels),
          celltype_labels[celltype],
          celltype
        )
      )
  })
)

plot_df$method <- factor(plot_df$method, levels = methods_)
plot_df$ST_dataset <- factor(plot_df$ST_dataset, levels = c("ST1", "ST2", "ST3"))

p_rmse <- ggplot2::ggplot(
  plot_df,
  ggplot2::aes(
    x = method,
    y = forcats::fct_rev(celltype_short),
    fill = value
  )
) +
  ggplot2::geom_tile(color = "white", linewidth = 0.5) +
  ggplot2::facet_wrap(~ST_dataset, nrow = 1) +
  ggplot2::scale_fill_gradient(
    low = "white",
    high = "deepskyblue4",
    na.value = "grey40"
  ) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    legend.title = ggplot2::element_blank(),
    strip.text = ggplot2::element_text(size = 11, color = "dodgerblue4"),
    plot.title = ggplot2::element_text(size = 12, color = "#05445E", hjust = 0),
    axis.text.x = ggplot2::element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
    axis.text.y = ggplot2::element_text(size = 9, color = "black"),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank(),
    panel.background = ggplot2::element_rect(fill = "white"),
    panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.1),
    panel.grid.minor = ggplot2::element_blank()
  ) +
  ggplot2::ggtitle("Per-cell-type RMSE for ST1, ST2 and ST3")

ggplot2::ggsave(
  filename = file.path(Results, "Fig_per_celltype_RMSE_rm0_ST1_ST2_ST3.jpg"),
  plot = p_rmse,
  width = 10.8,
  height = 6,
  dpi = 450,
  units = "in",
  device = "jpeg"
)
