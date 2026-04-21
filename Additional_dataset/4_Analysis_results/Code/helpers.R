###############################################################################
# helpers.R
###############################################################################

source("Init_env.R")

methods_default <- c(
  "cell2location", "RCTD", "CARD", "SCDC",
  "MuSiC", "Stereoscope", "Seurat", "SPOTlight"
)

get_removed_celltypes <- function(scenario, ref_idx) {
  if (scenario == "rm0") return(character(0))
  if (scenario == "rm1") return(all_celltypes[ref_idx])
  if (scenario == "rm2") return(rm2_pairs[[ref_idx]])
  if (scenario == "rm3") return(rm3_triplets[[ref_idx]])
  if (scenario == "rm12") return(setdiff(all_celltypes, rm2_pairs[[ref_idx]]))
  if (scenario == "rm11") return(setdiff(all_celltypes, rm3_triplets[[ref_idx]]))
  stop("Unsupported scenario: ", scenario)
}

method_file_path <- function(method, scenario, st_num, ref_idx) {
  base_dir <- file.path(decon_root, scenario)
  
  if (method == "cell2location") {
    file.path(base_dir, "Cell2Location", paste0("Cell2Location.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "RCTD") {
    file.path(base_dir, "RCTD", paste0("results.RCTD.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "CARD") {
    file.path(base_dir, "CARD", paste0("results.CARD.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "SCDC") {
    file.path(base_dir, "SCDC", paste0("results.SCDC.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "MuSiC") {
    file.path(base_dir, "MuSiC", paste0("results.MuSiC.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "Stereoscope") {
    file.path(base_dir, "Stereoscope", paste0("Stereoscope_result.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "Seurat") {
    file.path(base_dir, "Seurat", paste0("results.Seurat.", st_num, "-", ref_idx, ".csv"))
  } else if (method == "SPOTlight") {
    file.path(base_dir, "SPOTlight", paste0("results.SPOTlight.", st_num, "-", ref_idx, ".csv"))
  } else {
    stop("Unsupported method: ", method)
  }
}

read_truth <- function(st_num) {
  x <- readRDS(file.path(st_root, paste0("metadata.", st_num, ".rds")))
  x <- as.data.frame(x, check.names = FALSE)
  x[, order(colnames(x)), drop = FALSE]
}

make_na_matrix_like_truth <- function(truth_df, keep_ncol = NULL) {
  if (is.null(keep_ncol)) keep_ncol <- ncol(truth_df)
  out <- matrix(NA_real_, nrow = nrow(truth_df), ncol = keep_ncol)
  out <- as.data.frame(out, check.names = FALSE)
  rownames(out) <- rownames(truth_df)
  out
}

normalize_cell2loc <- function(df) {
  rs <- rowSums(df)
  df <- dplyr::mutate_all(df, ~ . / rs)
  df
}

align_to_truth <- function(pred_df, truth_df) {
  missing.ct <- setdiff(colnames(truth_df), colnames(pred_df))
  common.ct  <- intersect(colnames(truth_df), colnames(pred_df))
  
  pred_df <- pred_df[, common.ct, drop = FALSE]
  
  if (length(missing.ct) != 0) {
    for (i in seq_along(missing.ct)) {
      pred_df <- cbind(pred_df, "_" = rep(0, nrow(truth_df)))
    }
  }
  
  colnames(pred_df) <- c(common.ct, missing.ct)
  pred_df <- pred_df[, order(colnames(pred_df)), drop = FALSE]
  truth_df <- truth_df[, order(colnames(truth_df)), drop = FALSE]
  
  list(pred = pred_df, truth = truth_df)
}

read_one_method_result <- function(method, scenario, st_num, ref_idx, truth_df) {
  f <- method_file_path(method, scenario, st_num, ref_idx)
  
  if (!file.exists(f)) {
    message("Missing file for method=", method, ", scenario=", scenario,
            ", ST=", st_num, ", ref=", ref_idx)
    
    out <- make_na_matrix_like_truth(truth_df)
    colnames(out) <- colnames(truth_df)
    return(out)
  }
  
  x <- utils::read.csv(f, row.names = 1, check.names = FALSE)
  
  if (method == "cell2location") {
    colnames(x) <- sub("q05cell_abundance_w_sf_", "", colnames(x))
    x <- normalize_cell2loc(x)
  }
  
  if (method == "Seurat") {
    colnames(x) <- gsub("\\.", "_", colnames(x))
  }
  
  aligned <- align_to_truth(x, truth_df)
  aligned$pred
}

read_results_bundle <- function(st_num, ref_idx, scenario, methods_) {
  truth_df <- read_truth(st_num)
  out <- list()
  
  for (m in methods_) {
    out[[m]] <- read_one_method_result(m, scenario, st_num, ref_idx, truth_df)
  }
  
  out[["truth"]] <- truth_df
  out
}

calc_jsd_vector <- function(pred_df, truth_df) {
  out <- rep(NA_real_, nrow(truth_df))
  
  for (i in seq_len(nrow(truth_df))) {
    pred_i  <- as.numeric(pred_df[i, ])
    truth_i <- as.numeric(truth_df[i, ])
    
    if (any(is.na(pred_i))) {
      out[i] <- NA_real_
    } else {
      out[i] <- suppressMessages(philentropy::JSD(rbind(truth_i, pred_i), unit = "log2"))
    }
  }
  
  out
}

calc_rmse_vector <- function(pred_df, truth_df) {
  out <- rep(NA_real_, nrow(truth_df))
  
  for (i in seq_len(nrow(truth_df))) {
    pred_i  <- as.numeric(pred_df[i, ])
    truth_i <- as.numeric(truth_df[i, ])
    
    if (any(is.na(pred_i))) {
      out[i] <- NA_real_
    } else {
      out[i] <- sqrt(mean((truth_i - pred_i)^2))
    }
  }
  
  out
}

calc_per_celltype_metrics <- function(truth_df, pred_df) {
  celltypes <- colnames(truth_df)
  
  rmse_vec <- sapply(celltypes, function(ct) {
    truth_ <- truth_df[, ct]
    pred_  <- pred_df[, ct]
    if (any(is.na(pred_))) NA_real_ else sqrt(mean((pred_ - truth_)^2))
  })
  
  list(rmse = rmse_vec)
}