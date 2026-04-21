###############################################################################
# Fig_jsd_rmse_plots.R
# Additional dataset
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- ifelse(length(args) >= 1, as.integer(args[1]), 1)

jsd.lists <- readRDS(file.path(analysis_results, paste0("JSD.mean.", st_num, "_ST.rds")))
rmse.lists <- readRDS(file.path(analysis_results, paste0("RMSE.mean.", st_num, "_ST.rds")))

scenario_order <- c("rm0", "rm1", "rm2", "rm3", "rm11", "rm12")
jsd.lists <- jsd.lists[scenario_order[scenario_order %in% names(jsd.lists)]]
rmse.lists <- rmse.lists[scenario_order[scenario_order %in% names(rmse.lists)]]

cust_methods <- c(
  "cell2location",
  "MuSiC",
  "CARD",
  "SCDC",
  "RCTD",
  "Stereoscope",
  "Seurat",
  "SPOTlight"
)


## 1. Order methods by baseline JSD median exactly like the original script
jsd.base.mat <- jsd.lists[["rm0"]]
new_col_order <- names(sort(apply(jsd.base.mat, 2, median, na.rm = TRUE)))

jsd.lists <- lapply(jsd.lists, function(df) {
  common_cols <- intersect(new_col_order, colnames(df))
  df[, common_cols, drop = FALSE]
})

rmse.lists <- lapply(rmse.lists, function(df) {
  common_cols <- intersect(new_col_order, colnames(df))
  df[, common_cols, drop = FALSE]
})


## 2. Baseline violin plots
jsdPlot1 <- reshape2::melt(jsd.lists[["rm0"]])
rmsePlot1 <- reshape2::melt(rmse.lists[["rm0"]])

jsd.base <- ggplot2::ggplot(jsdPlot1, ggplot2::aes(x = variable, y = value)) +
  ggplot2::geom_violin(trim = TRUE) +
  ggplot2::stat_summary(fun = median, geom = "point", shape = 4, color = "red", size = 3) +
  ggplot2::guides(fill = ggplot2::guide_legend("", nrow = 1)) +
  ggplot2::ylab("JSD") +
  ggplot2::scale_y_continuous(breaks = c(0.0, 0.2, 0.4, 0.6, 0.8, 1.0)) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    legend.text = ggplot2::element_text(size = 10),
    legend.key.size = grid::unit(.8, "cm"),
    legend.box.margin = ggplot2::margin(t = -10, r = -5, b = -10, l = -20),
    panel.background = ggplot2::element_rect(fill = "white"),
    plot.title = ggplot2::element_text(size = 12, color = "#05445E", hjust = 0),
    axis.text.x = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(size = 13, color = "black"),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(size = 14, angle = 90, vjust = 0.5, color = "dodgerblue4"),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "grey95", linewidth = 0.1)
  ) +
  Seurat::NoLegend() #+
  # ggplot2::ggtitle("Baseline scenario")

rmse.base <- ggplot2::ggplot(rmsePlot1, ggplot2::aes(x = variable, y = value)) +
  ggplot2::geom_violin(trim = TRUE) +
  ggplot2::stat_summary(fun = median, geom = "point", shape = 4, color = "red", size = 3) +
  ggplot2::guides(fill = ggplot2::guide_legend("", nrow = 1)) +
  ggplot2::ylab("RMSE") +
  ggplot2::scale_y_continuous(breaks = c(0.0, 0.1, 0.2, 0.3), limits = c(0, 0.35)) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    legend.text = ggplot2::element_text(size = 10),
    legend.key.size = grid::unit(.8, "cm"),
    legend.box.margin = ggplot2::margin(t = -10, r = -5, b = -10, l = -20),
    panel.background = ggplot2::element_rect(fill = "white"),
    plot.title = ggplot2::element_text(size = 12, color = "#05445E", hjust = 0),
    axis.text.x = ggplot2::element_text(size = 12, color = "dodgerblue4", vjust = 1),
    axis.text.y = ggplot2::element_text(size = 13, color = "black", hjust = 1),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(size = 14, angle = 90, vjust = 0.5, color = "dodgerblue4"),
    panel.grid.minor = ggplot2::element_blank(),
    panel.grid.major = ggplot2::element_line(colour = "grey95", linewidth = 0.1)
  ) +
  Seurat::NoLegend() #+
  # ggplot2::ggtitle("Baseline scenario")

jpeg(
  file.path(Results, paste0("Fig_baseline_st_", st_num, ".jpg")),
  res = 450, width = 9.6, height = 6, units = "in"
)
print(cowplot::plot_grid(jsd.base, rmse.base, ncol = 1, rel_heights = c(.7, .8)))
grDevices::dev.off()


## 3. Delta boxplots for mismatch scenarios
make_delta_plot_df <- function(metric_lists) {
  baseline <- metric_lists[["rm0"]]
  scns <- setdiff(names(metric_lists), "rm0")
  mat.plot <- list()
  
  for (i in seq_along(scns)) {
    scn <- scns[i]
    common_methods <- intersect(colnames(metric_lists[[scn]]), colnames(baseline))
    tmp <- metric_lists[[scn]][, common_methods, drop = FALSE] -
      baseline[, common_methods, drop = FALSE]
    tmp <- tmp |>
      data.frame(check.names = FALSE) |>
      dplyr::mutate(scene = scn)
    mat.plot[[i]] <- tmp
  }
  
  reshape2::melt(do.call(rbind, mat.plot), id = "scene")
}

mean.JSD.plot <- make_delta_plot_df(jsd.lists)
mean.JSD.plot[is.na(mean.JSD.plot)] <- -0.5
mean.JSD.plot$scene <- factor(mean.JSD.plot$scene, levels = c("rm1", "rm2", "rm3", "rm11", "rm12"))

jsd.other <- ggplot2::ggplot(mean.JSD.plot, ggplot2::aes(x = variable, y = value)) +
  ggplot2::geom_boxplot(ggplot2::aes(fill = scene), outlier.shape = NA, na.rm = FALSE) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = .2) +
  ggplot2::ylab(expression(Delta * "JSD")) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = 12, color = "#05445E", hjust = 0),
    axis.text.x = ggplot2::element_blank(),
    axis.text.y = ggplot2::element_text(size = 13, color = "black"),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(size = 14, angle = 90, vjust = 0.5, color = "dodgerblue4"),
    panel.background = ggplot2::element_rect(fill = "white"),
    panel.grid.major = ggplot2::element_line(colour = "grey95", linewidth = 0.1)
  ) +
  Seurat::NoLegend() #+
  # ggplot2::ggtitle("Cell type mismatch scenario")

mean.RMSE.plot <- make_delta_plot_df(rmse.lists)
mean.RMSE.plot[is.na(mean.RMSE.plot)] <- -0.25
mean.RMSE.plot$scene <- factor(mean.RMSE.plot$scene, levels = c("rm1", "rm2", "rm3", "rm11", "rm12"))

rmse.other <- ggplot2::ggplot(mean.RMSE.plot, ggplot2::aes(x = variable, y = value)) +
  ggplot2::geom_boxplot(ggplot2::aes(fill = scene), outlier.shape = NA, na.rm = FALSE) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = .2) +
  ggplot2::ylab(expression(Delta * "RMSE")) +
  ggplot2::theme_classic() +
  ggplot2::theme(
    legend.position = "bottom",
    legend.title = ggplot2::element_text(size = 10, color = "black"),
    legend.text = ggplot2::element_text(size = 8),
    legend.key.size = grid::unit(0.5, "cm"),
    panel.grid.minor = ggplot2::element_blank(),
    plot.title = ggplot2::element_text(size = 12, color = "#05445E", hjust = 0),
    axis.text.x = ggplot2::element_text(size = 12, color = "dodgerblue4", vjust = 1),
    axis.text.y = ggplot2::element_text(size = 13, color = "black", hjust = 1),
    axis.title.x = ggplot2::element_blank(),
    axis.title.y = ggplot2::element_text(size = 14, angle = 90, vjust = 0.5, color = "dodgerblue4"),
    panel.background = ggplot2::element_rect(fill = "white"),
    panel.grid.major = ggplot2::element_line(colour = "grey95", linewidth = 0.1)
  ) +
  ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
  ggplot2::scale_fill_discrete(
    name = "# missing cell types ",
    labels = c("1", "2", "3", "11", "12")
  ) #+
  # ggplot2::ggtitle("Cell type mismatch scenario")

jpeg(
  file.path(Results, paste0("Fig_removal_scenario_st_", st_num, ".jpg")),
  res = 450, width = 9.6, height = 6, units = "in"
)
print(cowplot::plot_grid(jsd.other, rmse.other, ncol = 1, rel_heights = c(.7, .9)))
grDevices::dev.off()


## 4. Median delta regression plots
make_delta_median_df <- function(metric_lists) {
  baseline <- metric_lists[["rm0"]]
  scns <- setdiff(names(metric_lists), "rm0")
  
  mat.plot <- list()
  for (i in seq_along(scns)) {
    scn <- scns[i]
    common_methods <- intersect(colnames(metric_lists[[scn]]), colnames(baseline))
    tmp <- metric_lists[[scn]][, common_methods, drop = FALSE] -
      baseline[, common_methods, drop = FALSE]
    tmp <- tmp |>
      data.frame(check.names = FALSE) |>
      dplyr::mutate(scene = scn)
    mat.plot[[i]] <- tmp
  }
  
  dp <- reshape2::melt(do.call(rbind, mat.plot), id = "scene")
  stats::aggregate(value ~ scene + variable, data = dp, median)
}

delta.jsd.median <- make_delta_median_df(jsd.lists)
delta.rmse.median <- make_delta_median_df(rmse.lists)

## Correct mapping: x starts at 1 for rm1, not baseline
scene_map <- c(
  rm1 = 1,
  rm2 = 2,
  rm3 = 3,
  rm11 = 11,
  rm12 = 12
)

delta.jsd.median$x <- unname(scene_map[delta.jsd.median$scene])
delta.rmse.median$x <- unname(scene_map[delta.rmse.median$scene])

## pad full x grid so the facets show the intended axis layout
full_grid_jsd <- expand.grid(
  x = c(1, 2, 3, 11, 12),
  variable = unique(delta.jsd.median$variable),
  stringsAsFactors = FALSE
)

full_grid_rmse <- expand.grid(
  x = c(1, 2, 3, 11, 12),
  variable = unique(delta.rmse.median$variable),
  stringsAsFactors = FALSE
)

delta.jsd.full <- dplyr::left_join(
  full_grid_jsd,
  delta.jsd.median[, c("x", "variable", "value")],
  by = c("x", "variable")
)

# slopes for each method
slopes.jsd <- delta.jsd.full %>%
  dplyr::group_by(variable) %>%
  dplyr::summarise(
    slope = coef(lm(value ~ x, data = pick(x, value)))[2],
    .groups = "drop"
  )

delta.rmse.full <- dplyr::left_join(
  full_grid_rmse,
  delta.rmse.median[, c("x", "variable", "value")],
  by = c("x", "variable")
)

# slopes for each method
slopes.rmse <- delta.rmse.full %>%
  dplyr::group_by(variable) %>%
  dplyr::summarise(
    slope = coef(lm(value ~ x, data = pick(x, value)))[2],
    .groups = "drop"
  )

delta.jsd.full$variable <- factor(delta.jsd.full$variable, levels = cust_methods)
delta.rmse.full$variable <- factor(delta.rmse.full$variable, levels = cust_methods)

gg1 <- ggplot2::ggplot(delta.jsd.full, ggplot2::aes(x = x, y = value, colour = variable)) +
  ggplot2::geom_point(na.rm = TRUE) +
  ggplot2::geom_smooth(method = "lm", se = FALSE, na.rm = TRUE, linewidth = .5) +
  geom_text(data = slopes.jsd,
            aes(x = 9, y = Inf, label = paste0("Slope = ", round(slope, 4))),
            inherit.aes = FALSE, hjust = 1.1, vjust = 1.2, size = 2.5, colour = "black") +
  ggplot2::facet_wrap(~ variable, nrow = 1, scales = "free_x") +
  ggplot2::scale_x_continuous(
    breaks = 1:12,
    labels = 1:12,
    limits = c(0.8, 12.2)
  ) +
  ggplot2::labs(x = "", y = expression(Delta*"JSD (median)")) +
  ggplot2::theme(
    legend.position = "none",
    legend.key.size = grid::unit(0.5, "cm"),
    strip.text = ggplot2::element_text(size = 11, color = "dodgerblue2"),
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(size = 7, color = "black", vjust = 1, angle = 30),
    axis.text.y = ggplot2::element_text(size = 10, color = "black", hjust = 1),
    axis.title.y = ggplot2::element_text(size = 12, angle = 90, vjust = 0.5, color = "dodgerblue4"),
    panel.background = ggplot2::element_rect(fill = "white"),
    panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.1)
  )

gg2 <- ggplot2::ggplot(delta.rmse.full, ggplot2::aes(x = x, y = value, colour = variable)) +
  ggplot2::geom_point(na.rm = TRUE) +
  ggplot2::geom_smooth(method = "lm", se = FALSE, na.rm = TRUE, linewidth = .5) +
  geom_text(data = slopes.rmse,
            aes(x = 9, y = Inf, label = paste0("Slope = ", round(slope, 4))),
            inherit.aes = FALSE, hjust = 1.1, vjust = 1.2, size = 2.5, colour = "black") +
  ggplot2::facet_wrap(~ variable, nrow = 1, scales = "free_x") +
  ggplot2::scale_x_continuous(
    breaks = 1:12,
    labels = 1:12,
    limits = c(0.8, 12.2)
  ) +
  ggplot2::labs(x = "# missing cell types", y = expression(Delta*"RMSE (median)")) +
  ggplot2::theme(
    legend.position = "none",
    legend.key.size = grid::unit(0.5, "cm"),
    strip.text = ggplot2::element_text(size = 11, color = "dodgerblue2"),
    panel.border = ggplot2::element_rect(color = "black", fill = NA, linewidth = 0.5),
    panel.grid.minor = ggplot2::element_blank(),
    axis.text.x = ggplot2::element_text(size = 7, color = "black", vjust = 1, angle = 30),
    axis.text.y = ggplot2::element_text(size = 10, color = "black", hjust = 1),
    axis.title.x = ggplot2::element_text(size = 12, angle = 0, vjust = 0.5, color = "dodgerblue4"),
    axis.title.y = ggplot2::element_text(size = 12, angle = 90, vjust = 0.5, color = "dodgerblue4"),
    panel.background = ggplot2::element_rect(fill = "white"),
    panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.1)
  )

jpeg(
  file.path(Results, paste0("delta_median_st_", st_num, ".jpg")),
  res = 450, width = 10.8, height = 4.8, units = "in"
)
print(gg1 + gg2 + patchwork::plot_layout(nrow = 2))
grDevices::dev.off()