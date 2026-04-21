###############################################################################
# Get_RMSE_results.R
###############################################################################

source("helpers.R")

args <- commandArgs(trailingOnly = TRUE)
st_num <- as.integer(args[1])

if (length(args) <= 1) {
  rm_scenarios <- c("rm1", "rm2", "rm3", "rm11", "rm12")
} else {
  rm_scenarios <- strsplit(args[2], ",")[[1]]
}

if (length(args) <= 2) {
  methods_ <- methods_default
} else {
  methods_ <- strsplit(args[3], ",")[[1]]
}

calculate_scenario_rmse <- function(scenario) {
  n_refs <- scenario_ref_counts[[scenario]]
  per_ref <- vector("list", n_refs)
  
  ## track if a method is complete across all reference datasets
  method_complete <- stats::setNames(rep(TRUE, length(methods_)), methods_)
  
  for (ref_idx in seq_len(n_refs)) {
    r <- read_results_bundle(
      st_num = st_num,
      ref_idx = ref_idx,
      scenario = scenario,
      methods_ = methods_
    )
    truth_df <- r[["truth"]]
    
    mat <- matrix(NA_real_, nrow = nrow(truth_df), ncol = length(methods_))
    rownames(mat) <- rownames(truth_df)
    colnames(mat) <- methods_
    
    for (m in methods_) {
      ## if this reference result is completely missing, invalidate whole method for scenario
      if (all(is.na(as.matrix(r[[m]])))) {
        method_complete[m] <- FALSE
        mat[, m] <- NA_real_
      } else {
        mat[, m] <- calc_rmse_vector(r[[m]], truth_df)
      }
    }
    
    per_ref[[ref_idx]] <- mat
  }
  
  if (length(per_ref) == 1) {
    out <- as.data.frame(per_ref[[1]], check.names = FALSE)
  } else {
    arr <- abind::abind(per_ref, along = 3)
    out <- apply(arr, c(1, 2), mean, na.rm = TRUE)
    out <- as.data.frame(out, check.names = FALSE)
    rownames(out) <- rownames(per_ref[[1]])
  }
  
  ## if one result is missing for a method in this scenario, remove whole method for this scenario
  incomplete_methods <- names(method_complete)[!method_complete]
  if (length(incomplete_methods) > 0) {
    out[, incomplete_methods] <- NA_real_
  }
  
  out
}

rmse_results <- list(rm0 = calculate_scenario_rmse("rm0"))

for (scn in rm_scenarios) {
  rmse_results[[scn]] <- calculate_scenario_rmse(scn)
}

saveRDS(rmse_results, file.path(Results, paste0("RMSE.mean.", st_num, "_ST.rds")))