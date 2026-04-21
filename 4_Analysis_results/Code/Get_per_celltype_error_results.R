###############################################################################
# Get_per_celltype_error_results.R
# Lymph node dataset
# Calculate per-cell-type RMSE only for rm0, for ST1, ST2, and ST3
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) == 0) {
  st_nums <- c(1, 2, 3)
} else {
  st_nums <- as.integer(args)
}

methods_ <- c(
  "cell2location", "RCTD", "CARD", "SCDC",
  "MuSiC", "Stereoscope", "Seurat", "SPOTlight"
)

read_truth <- function(st_num) {
  x <- readRDS(file.path("../../2_Simulating_ST_data/Results/Spatial_Data",
                         paste0("metadata.", st_num, ".rds")))
  x <- as.data.frame(x, check.names = FALSE)
  x
}

read_pred <- function(method, st_num) {
  if (method == "cell2location") {
    f <- file.path("../../3_ST_methods/Results/rm0/Cell2Location",
                   paste0("Cell2Location.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    x <- utils::read.csv(f, row.names = 1, check.names = FALSE)
    colnames(x) <- sub("q05cell_abundance_w_sf_", "", colnames(x))
    x <- dplyr::mutate_all(x, ~ . / rowSums(x))
    return(x)
  }
  
  if (method == "RCTD") {
    f <- file.path("../../3_ST_methods/Results/rm0/RCTD",
                   paste0("results.RCTD.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "CARD") {
    f <- file.path("../../3_ST_methods/Results/rm0/CARD",
                   paste0("results.CARD.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "SCDC") {
    f <- file.path("../../3_ST_methods/Results/rm0/SCDC",
                   paste0("results.SCDC.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "MuSiC") {
    f <- file.path("../../3_ST_methods/Results/rm0/MuSiC",
                   paste0("results.MuSiC.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "Stereoscope") {
    f <- file.path("../../3_ST_methods/Results/rm0/Stereoscope",
                   paste0("Stereoscope_result.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "Seurat") {
    f <- file.path("../../3_ST_methods/Results/rm0/Seurat",
                   paste0("results.Seurat.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    x <- utils::read.csv(f, row.names = 1, check.names = FALSE)
    colnames(x) <- gsub("\\.", "_", colnames(x))
    return(x)
  }
  
  if (method == "SPOTlight") {
    f <- file.path("../../3_ST_methods/Results/rm0/SPOTlight",
                   paste0("results.SPOTlight.", st_num, "-1.csv"))
    if (!file.exists(f)) {
      out <- matrix(NA_real_, nrow = nrow(read_truth(st_num)), ncol = 13)
      out <- as.data.frame(out, check.names = FALSE)
      return(out)
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  stop("Unsupported method: ", method)
}

for (st_num in st_nums) {
  truth_df <- read_truth(st_num)
  
  rmse_mat <- matrix(NA_real_, nrow = ncol(truth_df), ncol = length(methods_))
  rownames(rmse_mat) <- colnames(truth_df)
  colnames(rmse_mat) <- methods_
  
  for (m in methods_) {
    pred_df <- read_pred(m, st_num)
    
    missing.ct <- setdiff(colnames(truth_df), colnames(pred_df))
    common.ct <- intersect(colnames(truth_df), colnames(pred_df))
    
    pred_df <- pred_df[, common.ct, drop = FALSE]
    
    if (length(missing.ct) > 0) {
      for (ct in missing.ct) {
        pred_df[[ct]] <- 0
      }
    }
    
    pred_df <- pred_df[, colnames(truth_df), drop = FALSE]
    
    for (ct in colnames(truth_df)) {
      truth_ <- truth_df[, ct]
      pred_ <- pred_df[, ct]
      
      if (any(is.na(pred_))) {
        rmse_mat[ct, m] <- NA_real_
      } else {
        rmse_mat[ct, m] <- sqrt(mean((pred_ - truth_)^2))
      }
    }
  }
  
  saveRDS(
    as.data.frame(rmse_mat, check.names = FALSE),
    file.path(Results, paste0("PerCellType_RMSE.rm0.", st_num, "_ST.rds"))
  )
}
