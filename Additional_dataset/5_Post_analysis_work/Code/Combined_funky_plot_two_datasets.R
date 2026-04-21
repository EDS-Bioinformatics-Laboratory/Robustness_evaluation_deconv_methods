###############################################################################
# Combined_funky_plot_two_datasets.R
# Create a single combined funkyheatmap by:
# 1) ranking methods within each dataset separately
# 2) averaging those ranks across LN + HTH
#
# Run from:
# Additional_dataset/5_Post_analysis_work/Code
#
# Usage:
# Rscript Combined_funky_plot_two_datasets.R 1 1
#   arg1 = lymph node ST dataset number (default 1)
#   arg2 = hypothalamus ST dataset number (default 1)
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)
ln_st_num  <- ifelse(length(args) >= 1, as.integer(args[1]), 1)
hth_st_num <- ifelse(length(args) >= 2, as.integer(args[2]), 1)

ln_analysis_results <- normalizePath(
  file.path(getwd(), "..", "..", "..", "4_Analysis_results", "Results"),
  winslash = "/",
  mustWork = TRUE
)

n_methods <- length(methods_)

## Read results
ln_jsd_lists  <- readRDS(file.path(ln_analysis_results,  paste0("JSD.means.",  ln_st_num,  "_ST.rds")))
ln_rmse_lists <- readRDS(file.path(ln_analysis_results,  paste0("RMSE.means.", ln_st_num, "_ST.rds")))
names(ln_jsd_lists) <- c("rm0", "rm1", "rm2", "rm3", "rm5", "rm10", "rm11")
names(ln_rmse_lists) <- c("rm0", "rm1", "rm2", "rm3", "rm5", "rm10", "rm11")

hth_jsd_lists  <- readRDS(file.path(analysis_results, paste0("JSD.mean.",  hth_st_num,  "_ST.rds")))
hth_rmse_lists <- readRDS(file.path(analysis_results, paste0("RMSE.mean.", hth_st_num, "_ST.rds")))


scenario_labels <- c("Baseline", "1 excl.", "2 excl.", "3 excl.", "3 incl.", "2 incl.")

ln_map <- c(
  rm0  = "Baseline",
  rm1  = "1 excl.",
  rm2  = "2 excl.",
  rm3  = "3 excl.",
  rm10 = "3 incl.",
  rm11 = "2 incl."
)

hth_map <- c(
  rm0  = "Baseline",
  rm1  = "1 excl.",
  rm2  = "2 excl.",
  rm3  = "3 excl.",
  rm11 = "3 incl.",
  rm12 = "2 incl."
)


### Helper functions
## Mean metric per scenario x method
build_metric_matrix <- function(metric_lists, scn_map, methods_, scenario_labels) {
  out <- matrix(
    NA_real_,
    nrow = length(scenario_labels),
    ncol = length(methods_),
    dimnames = list(scenario_labels, methods_)
  )
  
  for (nm in names(scn_map)) {
    if (nm %in% names(metric_lists)) {
      x <- metric_lists[[nm]]
      common_methods <- intersect(methods_, colnames(x))
      out[scn_map[[nm]], common_methods] <- colMeans(x[, common_methods, drop = FALSE], na.rm = TRUE)
    }
  }
  
  out[is.nan(out)] <- NA_real_
  out
}

## Rank within each scenario, within each dataset
## lower metric = better rank
## then convert to a score where best = 8, worst = 1
rank_metric_matrix <- function(mat, n_methods) {
  rank_mat <- matrix(
    NA_real_,
    nrow = nrow(mat),
    ncol = ncol(mat),
    dimnames = dimnames(mat)
  )
  
  for (i in seq_len(nrow(mat))) {
    x <- mat[i, ]
    if (!all(is.na(x))) {
      x_rank <- x
      x_rank[is.na(x_rank)] <- Inf
      ranks <- rank(x_rank)
      score <- n_methods + 1 - ranks
      rank_mat[i, ] <- score
    }
  }
  
  rank_mat
}

## Average LN + HTH ranks
mean_rank_mats <- function(mat1, mat2) {
  out <- matrix(
    NA_real_,
    nrow = nrow(mat1),
    ncol = ncol(mat1),
    dimnames = dimnames(mat1)
  )
  
  for (i in seq_len(nrow(mat1))) {
    for (j in seq_len(ncol(mat1))) {
      out[i, j] <- mean(c(mat1[i, j], mat2[i, j]), na.rm = TRUE)
    }
  }
  
  out[is.nan(out)] <- NA_real_
  out
}


### Build raw metric matrices
ln_jsd_mat   <- build_metric_matrix(ln_jsd_lists,  ln_map,  methods_, scenario_labels)
ln_rmse_mat  <- build_metric_matrix(ln_rmse_lists, ln_map,  methods_, scenario_labels)
hth_jsd_mat  <- build_metric_matrix(hth_jsd_lists, hth_map, methods_, scenario_labels)
hth_rmse_mat <- build_metric_matrix(hth_rmse_lists, hth_map, methods_, scenario_labels)

### Rank within each dataset first
ln_jsd_rank   <- rank_metric_matrix(ln_jsd_mat, n_methods)
ln_rmse_rank  <- rank_metric_matrix(ln_rmse_mat, n_methods)
hth_jsd_rank  <- rank_metric_matrix(hth_jsd_mat, n_methods)
hth_rmse_rank <- rank_metric_matrix(hth_rmse_mat, n_methods)

### Average ranks across datasets
combined_jsd_rank  <- mean_rank_mats(ln_jsd_rank,  hth_jsd_rank)
combined_rmse_rank <- mean_rank_mats(ln_rmse_rank, hth_rmse_rank)

### Build combined ranking table
combined_rank <- rbind(
  `blj`    = combined_jsd_rank["Baseline", ],
  `blr`    = combined_rmse_rank["Baseline", ],
  `m1j`    = combined_jsd_rank["1 excl.", ],
  `m1r`    = combined_rmse_rank["1 excl.", ],
  `m2j`    = combined_jsd_rank["2 excl.", ],
  `m2r`    = combined_rmse_rank["2 excl.", ],
  `m3j`    = combined_jsd_rank["3 excl.", ],
  `m3r`    = combined_rmse_rank["3 excl.", ],
  `k3j`    = combined_jsd_rank["3 incl.", ],
  `k3r`    = combined_rmse_rank["3 incl.", ],
  `k2j`    = combined_jsd_rank["2 incl.", ],
  `k2r`    = combined_rmse_rank["2 incl.", ]
)

tmp <- as.data.frame(t(combined_rank), check.names = FALSE)

## Overall score = mean of the scenario-level ranking scores
overall.rank <- as.data.frame(rowMeans(tmp, na.rm = TRUE))
colnames(overall.rank) <- "overall.rank"

overall.rank <- overall.rank[order(-overall.rank$overall.rank), , drop = FALSE]
tmp <- tmp[rownames(overall.rank), , drop = FALSE]

final_df <- cbind(tmp, overall.rank)
final_df <- tibble::rownames_to_column(final_df, "id")


### Scale for plotting
scale_input <- final_df[, setdiff(colnames(final_df), "id"), drop = FALSE]
scale_process <- caret::preProcess(scale_input, method = c("range"))
scale_output <- predict(scale_process, scale_input)
final_df_scaled <- cbind(id = final_df$id, scale_output)


### Plot annotations
column_info <- tidyr::tribble(
  ~id,           ~group,      ~name,   ~geom,      ~options,
  "id",          "Methods",   "",      "text",      list(palette = "methods", hjust = 0, width = 6, fontface = "italic", size = 5),
  "overall.rank","Overall",   "",      "bar",       list(palette = "ranks", width = 4.5),
  
  "blj",         "Baseline",  "JSD",   "bar",       list(palette = "accuracy", width = 3),
  "blr",         "Baseline",  "RMSE",  "bar",       list(palette = "accuracy", width = 3),
  
  "m1j",         "1 excl.",     "JSD",   "funkyrect", list(palette = "rm", width = 1.2),
  "m1r",         "1 excl.",     "RMSE",  "funkyrect", list(palette = "rm", width = 1.2),
  "m2j",         "2 excl.",     "JSD",   "funkyrect", list(palette = "rm", width = 1.2),
  "m2r",         "2 excl.",     "RMSE",  "funkyrect", list(palette = "rm", width = 1.2),
  "m3j",         "3 excl.",     "JSD",   "funkyrect", list(palette = "rm", width = 1.2),
  "m3r",         "3 excl.",     "RMSE",  "funkyrect", list(palette = "rm", width = 1.2),
  "k3j",         "3 incl.",     "JSD",   "funkyrect", list(palette = "rm", width = 1.2),
  "k3r",         "3 incl.",     "RMSE",  "funkyrect", list(palette = "rm", width = 1.2),
  "k2j",         "2 incl.",     "JSD",   "funkyrect", list(palette = "rm", width = 1.2),
  "k2r",         "2 incl.",     "RMSE",  "funkyrect", list(palette = "rm", width = 1.2)
)

column_groups <- tibble::tibble(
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
  Category = c(
    "",
    "",
    "Baseline",
    "1 excl.",
    "2 excl.",
    "3 excl.",
    "3 incl.",
    "2 incl."
  ),
  group = c(
    "Methods",
    "Overall",
    "Baseline",
    "1 excl.",
    "2 excl.",
    "3 excl.",
    "3 incl.",
    "2 incl."
  ),
  palette = c(
    "methods",
    "ranks",
    "accuracy",
    "rm",
    "rm",
    "rm",
    "rm",
    "rm"
  )
)

palettes <- list(
  methods  = "Greys",
  ranks    = RColorBrewer::brewer.pal(9, "Blues"),
  accuracy = RColorBrewer::brewer.pal(9, "Greens"),
  rm       = RColorBrewer::brewer.pal(9, "Reds")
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
  data = as.data.frame(final_df_scaled),
  column_info = column_info,
  column_groups = column_groups,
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

jpeg(
  file = file.path(
    Results,
    paste0("Fig_funky_rank_combined_meanRanks_LN", ln_st_num, "_HTH", hth_st_num, "1.jpg")
  ),
  res = 450,
  width = 10.8,
  height = 7.2,
  units = "in"
)
print(funky)
dev.off()

# utils::write.csv(
#   final_df,
#   file.path(
#     Results,
#     paste0("Combined_funky_rank_meanRanks_table_LN", ln_st_num, "_HTH", hth_st_num, ".csv")
#   ),
#   row.names = FALSE
# )