###############################################################################
# Funky_plots.R
# Additional dataset
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- ifelse(length(args) >= 1, as.integer(args[1]), 1)

norm_min_max <- function(x) {
  process <- caret::preProcess(as.data.frame(x), method = c("range"))
  predict(process, as.data.frame(x))
}

jsd.lists <- readRDS(file.path(analysis_results, paste0("JSD.mean.", st_num, "_ST.rds")))
rmse.lists <- readRDS(file.path(analysis_results, paste0("RMSE.mean.", st_num, "_ST.rds")))

jsd.lists <- jsd.lists[scenario_levels[names(jsd.lists) %in% scenario_levels]]
rmse.lists <- rmse.lists[scenario_levels[names(rmse.lists) %in% scenario_levels]]

jsd.mat <- as.data.frame(1 - do.call(rbind, lapply(jsd.lists, colMeans, na.rm = TRUE)))
rownames(jsd.mat) <- c("0ctj", "1ctj", "2ctj", "3ctj", "11ctj", "12ctj") 
jsd.mat[is.na(jsd.mat)] <- 0
jsd.rank <- t(as.data.frame(apply(jsd.mat, 1, rank)))

rmse.mat <- as.data.frame(1 - do.call(rbind, lapply(rmse.lists, colMeans, na.rm = TRUE)))
rownames(rmse.mat) <- c("0ctr", "1ctr", "2ctr", "3ctr", "11ctr", "12ctr")
rmse.mat[is.na(rmse.mat)] <- 0
rmse.rank <- t(as.data.frame(apply(rmse.mat, 1, rank)))

tmp <- as.data.frame(t(rbind(jsd.rank, rmse.rank)))
overall.rank <- as.data.frame((colMeans(jsd.rank) + colMeans(rmse.rank)) / 2)
colnames(overall.rank) <- "overall.rank"

overall.rank <- overall.rank[order(-overall.rank$overall.rank), , drop = FALSE]
tmp <- tmp[rownames(overall.rank), , drop = FALSE]

final_df <- cbind(tmp, overall.rank) |> tibble::rownames_to_column("id")

column_info <- tidyr::tribble(
  ~id, ~group, ~name, ~geom, ~options,
  "id", "Methods", "", "text", list(palette = "methods", hjust = 0, width = 6, fontface = "italic", size = 5),
  
  "overall.rank", "Overall1", "", "bar", list(palette = "ranks", width = 4.5),
  
  "0ctj", "Accuracy1", "JSD", "bar", list(palette = "accuracy", width = 3),
  "0ctr", "Accuracy1", "RMSE", "bar", list(palette = "accuracy", width = 3),
  
  "1ctj", "RobustnessDataset11", "JSD", "funkyrect", list(palette = "rm", width = 1.2),
  "1ctr", "RobustnessDataset11", "RMSE", "funkyrect", list(palette = "rm", width = 1.2),
  "2ctj", "RobustnessDataset12", "JSD", "funkyrect", list(palette = "rm", width = 1.2),
  "2ctr", "RobustnessDataset12", "RMSE", "funkyrect", list(palette = "rm", width = 1.2),
  "3ctj", "RobustnessDataset13", "JSD", "funkyrect", list(palette = "rm", width = 1.2),
  "3ctr", "RobustnessDataset13", "RMSE", "funkyrect", list(palette = "rm", width = 1.2),
  "11ctj", "RobustnessDataset14", "JSD", "funkyrect", list(palette = "rm", width = 1.2),
  "11ctr", "RobustnessDataset14", "RMSE", "funkyrect", list(palette = "rm", width = 1.2),
  "12ctj", "RobustnessDataset15", "JSD", "funkyrect", list(palette = "rm", width = 1.2),
  "12ctr", "RobustnessDataset15", "RMSE", "funkyrect", list(palette = "rm", width = 1.2)
)

col_groups <- tibble::tibble(
  col1 = c(
    "Method",
    "Overall",
    "Accuracy",
    "Robustness to cell type mismatch",
    "Robustness to cell type mismatch",
    "Robustness to cell type mismatch",
    "Robustness to cell type mismatch",
    "Robustness to cell type mismatch"
  ),
  Category = c("", "", "Baseline", "1 excl.", "2 excl.", "3 excl.", "3 incl.", "2 incl."),
  group = c(
    "Methods",
    "Overall1",
    "Accuracy1",
    "RobustnessDataset11",
    "RobustnessDataset12",
    "RobustnessDataset13",
    "RobustnessDataset14",
    "RobustnessDataset15"
  ),
  palette = c("methods", "ranks", "accuracy", "rm", "rm", "rm", "rm", "rm")
)

palettes <- list(
  methods = "Greys",
  ranks = RColorBrewer::brewer.pal(9, "Blues"),
  accuracy = RColorBrewer::brewer.pal(9, "Greens"),
  rm = RColorBrewer::brewer.pal(9, "Reds")
)

legends <- list(
  list(
    title = "Overall ranking",
    palette = "ranks",
    geom = "funkyrect",
    labels = c(" 8", "", "", "", "", "", "", "1"),
    size = rep(1, 8)
  ),
  list(
    title = "Baseline ranking",
    palette = "accuracy",
    geom = "funkyrect",
    labels = c(" 8", "", "", "", "", "", "", "1"),
    size = rep(1, 8)
  ),
  list(
    title = "Mismatch ranking",
    palette = "rm",
    geom = "funkyrect",
    labels = c(" 8", "", "", "", "", "", "", "1"),
    size = c(.25, .375, .5, .6, .7, .8, .9, 1)
  )
)

funky <- funkyheatmap::funky_heatmap(
  as.data.frame(norm_min_max(final_df)),
  column_info = column_info,
  column_groups = col_groups,
  palettes = palettes,
  legends = legends,
  add_abc = FALSE,
  scale_column = FALSE,
  position_args = funkyheatmap::position_arguments(
    row_height = 1.2,
    row_space = 0.5,
    row_bigspace = 1.5,
    col_width = 1.2,
    col_space = 0.1,
    col_bigspace = 1,
    expand_xmin = 0,
    expand_xmax = 2,
    expand_ymin = 0,
    expand_ymax = 0,
    col_annot_angle = 30,
    col_annot_offset = 2
  )
)

png(
  filename = file.path(Results, paste0("Fig_funky_rank_", st_num, "st.jpg")),
  res = 450, width = 10.8, height = 7.2, units = "in"
)
print(funky)
grDevices::dev.off()