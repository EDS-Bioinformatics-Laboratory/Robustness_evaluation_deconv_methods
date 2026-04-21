###############################################################################
# Get_celltype_assignment_results.R
# Additional dataset
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- as.integer(args[1])

if (length(args) <= 1) {
  rm_scenarios <- c("rm1", "rm2", "rm3")
} else {
  rm_scenarios <- strsplit(args[2], ",")[[1]]
}

if (length(args) <= 2) {
  methods_ <- c(
    "cell2location", "RCTD", "CARD", "SCDC",
    "MuSiC", "Stereoscope", "Seurat", "SPOTlight"
  )
} else {
  methods_ <- strsplit(args[3], ",")[[1]]
}

truth_df <- readRDS(
  file.path("../../2_Simulating_ST_data/Results/Spatial_Data",
            paste0("metadata.", st_num, ".rds"))
)
truth_df <- as.data.frame(truth_df, check.names = FALSE)

all_ct <- colnames(truth_df)

b_Method_Res <- "../../3_ST_methods/Results/rm0/"
decon_results <- "../../3_ST_methods/Results/"

scenario_ref_counts <- c(
  rm1 = 14,
  rm2 = 3,
  rm3 = 2
)

get_removed_celltypes <- function(scenario, ref_idx) {
  if (scenario == "rm1") return(all_ct[ref_idx])
  if (scenario == "rm2") return(rm2_pairs[[ref_idx]])
  if (scenario == "rm3") return(rm3_triplets[[ref_idx]])
  stop("Unsupported scenario: ", scenario)
}

normalize_rows <- function(df) {
  rs <- rowSums(df)
  df <- dplyr::mutate_all(df, ~ . / rs)
  df
}

make_missing_df <- function(colnames_keep, nspots = nrow(truth_df)) {
  out <- matrix(NA_real_, nrow = nspots, ncol = length(colnames_keep))
  out <- as.data.frame(out, check.names = FALSE)
  colnames(out) <- colnames_keep
  rownames(out) <- rownames(truth_df)
  out
}

read_method_result_raw <- function(method, method_res_path, z, y, expected_cols) {
  if (method == "cell2location") {
    f <- paste0(method_res_path, "Cell2Location/Cell2Location.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing cell2location ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    x <- utils::read.csv(f, row.names = 1, check.names = FALSE)
    colnames(x) <- sub("q05cell_abundance_w_sf_", "", colnames(x))
    x <- normalize_rows(x)
    return(x)
  }
  
  if (method == "RCTD") {
    f <- paste0(method_res_path, "RCTD/results.RCTD.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing RCTD ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "CARD") {
    f <- paste0(method_res_path, "CARD/results.CARD.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing CARD ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "SCDC") {
    f <- paste0(method_res_path, "SCDC/results.SCDC.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing SCDC ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "MuSiC") {
    f <- paste0(method_res_path, "MuSiC/results.MuSiC.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing MuSiC ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "Stereoscope") {
    f <- paste0(method_res_path, "Stereoscope/Stereoscope_result.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing Stereoscope ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  if (method == "Seurat") {
    f <- paste0(method_res_path, "Seurat/results.Seurat.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing Seurat ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    x <- utils::read.csv(f, row.names = 1, check.names = FALSE)
    colnames(x) <- gsub("\\.", "_", colnames(x))
    return(x)
  }
  
  if (method == "SPOTlight") {
    f <- paste0(method_res_path, "SPOTlight/results.SPOTlight.", z, "-", y, ".csv")
    if (!file.exists(f)) {
      message("Missing SPOTlight ", z, "-", y)
      return(make_missing_df(expected_cols))
    }
    return(utils::read.csv(f, row.names = 1, check.names = FALSE))
  }
  
  stop("Unsupported method: ", method)
}

get_celltype_reassignment <- function(base_, pred_) {
  missing.ct <- setdiff(colnames(base_), colnames(pred_))
  common.ct <- intersect(colnames(base_), colnames(pred_))
  
  pred_work <- pred_
  
  for (q in seq_len(nrow(base_))) {
    for (s in common.ct) {
      pred_work[q, s] <- pred_work[q, s] - base_[q, s]
    }
  }
  
  # baseline mass of removed cell type(s)
  denom <- sum(colSums(base_)[missing.ct], na.rm = TRUE)
  
  # # if removed cell type(s) have zero baseline abundance, use raw signed change
  # if (is.na(denom) || denom == 0) {
  #   reassignment_vals <- colSums(pred_work, na.rm = TRUE)
  #   print(missing.ct)
  # } else {
  #   reassignment_vals <- colSums(pred_work, na.rm = TRUE) / denom
  # }
  reassignment_vals <- colSums(pred_work, na.rm = TRUE) / denom
  
  d <- data.frame(value = reassignment_vals, check.names = FALSE)
  d <- tibble::rownames_to_column(d, "celltype")
  rownames(d) <- d$celltype
  
  for (ct in missing.ct) {
    if (!ct %in% rownames(d)) {
      d[ct, "celltype"] <- ct
    }
  }
  
  d <- d[all_ct, , drop = FALSE]
  
  out <- d$value
  names(out) <- rownames(d)
  out
}

get_result_array <- function(scenario, n_refs) {
  arr <- array(
    NA_real_,
    dim = c(n_refs, length(all_ct), length(methods_)),
    dimnames = list(NULL, all_ct, methods_)
  )
  
  row_labels <- character(n_refs)
  
  for (y in seq_len(n_refs)) {
    removed_ct <- get_removed_celltypes(scenario, y)
    kept_ct <- setdiff(all_ct, removed_ct)
    row_labels[y] <- paste(removed_ct, collapse = " + ")
    
    for (m in methods_) {
      pred_ <- read_method_result_raw(
        method = m,
        method_res_path = paste0(decon_results, scenario, "/"),
        z = st_num,
        y = y,
        expected_cols = kept_ct
      )
      
      base_ <- read_method_result_raw(
        method = m,
        method_res_path = b_Method_Res,
        z = st_num,
        y = 1,
        expected_cols = all_ct
      )
      
      if (all(is.na(pred_)) || all(is.na(base_))) {
        vec <- rep(NA_real_, length(all_ct))
        names(vec) <- all_ct
      } else {
        vec <- get_celltype_reassignment(base_, pred_)
      }
      
      arr[y, , m] <- vec[all_ct]
    }
  }
  
  dimnames(arr)[[1]] <- row_labels
  arr
}

for (scn in rm_scenarios) {
  message("Processing reassignment for ", scn, " ...")
  arr <- get_result_array(scn, scenario_ref_counts[[scn]])
  saveRDS(
    arr,
    file = file.path(Results, paste0("CT_assign_", scn, ".", st_num, "_ST.rds"))
  )
}
