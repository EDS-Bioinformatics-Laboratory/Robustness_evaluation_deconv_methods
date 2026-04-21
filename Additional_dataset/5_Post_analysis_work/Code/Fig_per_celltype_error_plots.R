###############################################################################
# Fig_per_celltype_error_plots.R
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- ifelse(length(args) >= 1, as.integer(args[1]), 1)


pct_rmse <- readRDS(file.path(analysis_results, paste0("PerCellType_RMSE.rm0.", st_num, "_ST.rds")))

pct_rmse$celltype <- rownames(pct_rmse)

pct_rmse <- tidyr::pivot_longer(pct_rmse, cols = -celltype, names_to = "method", values_to = "value")

pct_rmse$celltype_short <- ifelse(pct_rmse$celltype %in% names(celltype_labels), celltype_labels[pct_rmse$celltype], pct_rmse$celltype)

p_rmse <- ggplot2::ggplot(
  pct_rmse,
  ggplot2::aes(x = factor(method, levels = methods_), y = forcats::fct_rev(celltype_short), fill = value)
) +
  ggplot2::geom_tile(color = "white", linewidth = 0.5) +
  ggplot2::scale_fill_gradient(low = "white", high = "deepskyblue4", na.value = "grey40") +
  ggplot2::theme_classic() +
  ggplot2::theme(
    legend.title = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = 12, color = "#05445E", hjust = 0),
    axis.text.x = ggplot2::element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
    axis.text.y = ggplot2::element_text(size = 10, color = "black"),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_blank()
  ) +
  ggplot2::ggtitle("Per-cell-type RMSE")

ggplot2::ggsave(file.path(Results, paste0("Fig_per_celltype_RMSE_rm0_", st_num, "st.jpg")),
                plot = p_rmse, width = 4.8, height = 6, dpi = 450, units = "in", device = "jpeg")
