###############################################################################
# Fig_celltype_assignments.R
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- ifelse(length(args) >= 1, as.integer(args[1]), 1)

read_assign_obj <- function(scn) {
  readRDS(file.path(
    analysis_results,
    paste0("CT_assign_", scn, ".", st_num, "_ST.rds")
  ))
}

shorten_one_label <- function(x) {
  x <- as.character(x)
  ifelse(x %in% names(celltype_labels), unname(celltype_labels[x]), x)
}

shorten_group_label <- function(x) {
  x <- as.character(x)
  parts <- strsplit(x, " \\+ ")[[1]]
  parts_short <- ifelse(parts %in% names(celltype_labels), unname(celltype_labels[parts]), parts)
  paste(parts_short, collapse = ",\n")
}

plot_one_assignment_panel <- function(mat_method, method_name, show_y = FALSE) {
  dp <- reshape2::melt(mat_method)
  colnames(dp) <- c("RemovedGroup", "PredictedCelltype", "value")
  
  dp$RemovedGroup <- as.character(dp$RemovedGroup)
  dp$PredictedCelltype <- as.character(dp$PredictedCelltype)
  
  dp$RemovedGroupShort <- vapply(dp$RemovedGroup, shorten_group_label, character(1))
  dp$PredictedCelltypeShort <- vapply(dp$PredictedCelltype, shorten_one_label, character(1))
  
  ggplot2::ggplot(
    dp,
    ggplot2::aes(
      y = forcats::fct_rev(RemovedGroupShort),
      x = PredictedCelltypeShort
    )
  ) +
    ggplot2::geom_tile(ggplot2::aes(fill = value), color = "white", lwd = .5) +
    ggplot2::scale_fill_gradient2(
      low = "brown3",
      high = "deepskyblue4",
      mid = "white",
      midpoint = 0, 
      na.value = "grey40",
      
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      legend.title = ggplot2::element_blank(),
      legend.box.margin = ggplot2::margin(t = -10, r = 20, b = -20, l = -10),
      legend.text = ggplot2::element_text(size = 7),
      legend.key.size = grid::unit(.35, "cm"),
      plot.title = ggplot2::element_text(size = 9, color = "dodgerblue4", hjust = 0),
      panel.background = ggplot2::element_rect(fill = "white"),
      axis.text.x = ggplot2::element_text(size = 7, angle = 60, vjust = 1, hjust = 1),
      axis.text.y = if (show_y) ggplot2::element_text(size = 8) else ggplot2::element_blank(),
      axis.title.x = ggplot2::element_blank(),
      axis.title.y = ggplot2::element_blank(),
      axis.ticks.y = if (show_y) ggplot2::element_line() else ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_line(colour = "grey70", linewidth = 0.1)
    ) +
    ggplot2::ggtitle(method_name)
}

save_assignment_figure <- function(scn, filename, ylab_text, width_, height_) {
  arr <- read_assign_obj(scn)
  
  plot_list <- lapply(seq_along(methods_), function(i) {
    m <- methods_[i]
    mat_i <- arr[, , m, drop = TRUE]
    plot_one_assignment_panel(mat_i, m, show_y = i %in% c(1, 5))
  })
  
  l1 <- cowplot::plot_grid(
    plot_list[[1]], NULL, plot_list[[2]], NULL, plot_list[[3]], NULL, plot_list[[4]], NULL,
    nrow = 1, align = "hv", rel_widths = c(1, -.12, 1, -.12, 1, -.12, 1, -.12)
  )
  
  l2 <- cowplot::plot_grid(
    plot_list[[5]], NULL, plot_list[[6]], NULL, plot_list[[7]], NULL, plot_list[[8]], NULL,
    nrow = 1, align = "hv", rel_widths = c(1, -.12, 1, -.12, 1, -.12, 1, -.12)
  )
  
  prow <- cowplot::plot_grid(l1, NULL, l2, align = "hv", ncol = 1, rel_heights = c(1, 0, 1))
  
  y_grob <- grid::textGrob(
    ylab_text,
    gp = grid::gpar(fontface = "bold", col = "dodgerblue4", fontsize = 10),
    rot = 90
  )
  
  png(file.path(Results, filename), res = 450, width = width_, height = height_, units = "in")
  print(gridExtra::grid.arrange(gridExtra::arrangeGrob(prow, left = y_grob)))
  grDevices::dev.off()
}

save_assignment_figure("rm1",  paste0("Fig_Celltype_assignment_rm1_",  st_num, "st.jpg"),
                       "Removed cell type (in grey)", width = 10.8, height = 4.8)
save_assignment_figure("rm2",  paste0("Fig_Celltype_assignment_rm2_",  st_num, "st.jpg"),
                       "Removed cell type set", width = 10.8, height = 4.5)
save_assignment_figure("rm3",  paste0("Fig_Celltype_assignment_rm3_",  st_num, "st.jpg"),
                       "Removed cell type set", width = 10.8, height = 4.5)
