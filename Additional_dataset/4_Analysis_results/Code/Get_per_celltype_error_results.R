###############################################################################
# Get_per_celltype_error_results.R
###############################################################################

source("helpers.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- as.integer(args[1])

if (length(args) <= 1) {
  methods_ <- methods_default
} else {
  methods_ <- strsplit(args[2], ",")[[1]]
}

truth_df <- read_truth(st_num)
r <- read_results_bundle(st_num = st_num, ref_idx = 1, scenario = "rm0", methods_ = methods_)

rmse_mat <- matrix(NA_real_, nrow = ncol(truth_df), ncol = length(methods_))
rownames(rmse_mat) <- colnames(truth_df)
colnames(rmse_mat) <- methods_

for (m in methods_) {
  met <- calc_per_celltype_metrics(truth_df, r[[m]])
  rmse_mat[, m] <- met$rmse
}

saveRDS(as.data.frame(rmse_mat, check.names = FALSE),
        file.path(Results, paste0("PerCellType_RMSE.rm0.", st_num, "_ST.rds")))