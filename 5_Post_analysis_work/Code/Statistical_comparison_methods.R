###############################################################################
# Statistical_comparison_methods.R
#
# Uses:
# - baseline rm0 JSD/RMSE
# - delta JSD/RMSE for mismatch scenarios relative to rm0
#
# Tests:
# - Friedman test across methods
# - Nemenyi post-hoc test
#
# Outputs:
# - CSV summaries
###############################################################################

source("Init_env.R")

st_nums <- c(1, 2, 3)

analysis_results <- normalizePath(
  file.path(getwd(), "..", "..", "4_Analysis_results", "Results"),
  winslash = "/",
  mustWork = TRUE
)

lapply(st_nums, function(st_num){
  
  jsd_file <- file.path(analysis_results, paste0("JSD.means.", st_num, "_ST.rds"))
  rmse_file <- file.path(analysis_results, paste0("RMSE.means.", st_num, "_ST.rds"))
  
  jsd_list <- readRDS(jsd_file)
  rmse_list <- readRDS(rmse_file)
  
  scenario_levels <- c("rm0", "rm1", "rm2", "rm3", "rm5", "rm10", "rm11")
  
  names(jsd_list) <- scenario_levels
  names(rmse_list) <- scenario_levels
  
  run_friedman_nemenyi <- function(mat) {
    mat <- as.data.frame(mat, check.names = FALSE)
    
    keep_methods <- colSums(!is.na(mat)) > 0
    mat <- mat[, keep_methods, drop = FALSE]
    
    mat_complete <- mat[stats::complete.cases(mat), , drop = FALSE]
    
    if (ncol(mat_complete) < 3 || nrow(mat_complete) < 2) {
      return(list(
        friedman = data.frame(
          n_spots = nrow(mat_complete),
          n_methods = ncol(mat_complete),
          statistic = NA_real_,
          df = NA_real_,
          p_value = NA_real_,
          stringsAsFactors = FALSE
        ),
        nemenyi = data.frame()
      ))
    }
    
    fr <- stats::friedman.test(as.matrix(mat_complete))
    nm <- PMCMRplus::frdAllPairsNemenyiTest(as.matrix(mat_complete))
    pmat <- as.data.frame(as.matrix(nm$p.value), check.names = FALSE)
    
    friedman_df <- data.frame(
      n_spots = nrow(mat_complete),
      n_methods = ncol(mat_complete),
      statistic = unname(fr$statistic),
      df = unname(fr$parameter),
      p_value = fr$p.value,
      stringsAsFactors = FALSE
    )
    
    list(
      friedman = friedman_df,
      nemenyi = pmat
    )
  }
  
  all_friedman <- list()
  all_nemenyi <- list()
  
  ## Baseline
  res_jsd_base <- run_friedman_nemenyi(jsd_list[["rm0"]])
  all_friedman[[length(all_friedman) + 1]] <- list(
    metric = "JSD",
    scenario = "rm0",
    table = res_jsd_base$friedman
  )
  all_nemenyi[[length(all_nemenyi) + 1]] <- list(
    metric = "JSD",
    scenario = "rm0",
    table = res_jsd_base$nemenyi
  )
  
  res_rmse_base <- run_friedman_nemenyi(rmse_list[["rm0"]])
  all_friedman[[length(all_friedman) + 1]] <- list(
    metric = "RMSE",
    scenario = "rm0",
    table = res_rmse_base$friedman
  )
  all_nemenyi[[length(all_nemenyi) + 1]] <- list(
    metric = "RMSE",
    scenario = "rm0",
    table = res_rmse_base$nemenyi
  )
  
  ## Delta mismatch scenarios
  mismatch_scenarios <- setdiff(scenario_levels, "rm0")
  
  for (scn in mismatch_scenarios) {
    delta_jsd <- jsd_list[[scn]] - jsd_list[["rm0"]]
    res_delta_jsd <- run_friedman_nemenyi(delta_jsd)
    all_friedman[[length(all_friedman) + 1]] <- list(
      metric = "delta_JSD",
      scenario = scn,
      table = res_delta_jsd$friedman
    )
    all_nemenyi[[length(all_nemenyi) + 1]] <- list(
      metric = "delta_JSD",
      scenario = scn,
      table = res_delta_jsd$nemenyi
    )
    
    delta_rmse <- rmse_list[[scn]] - rmse_list[["rm0"]]
    res_delta_rmse <- run_friedman_nemenyi(delta_rmse)
    all_friedman[[length(all_friedman) + 1]] <- list(
      metric = "delta_RMSE",
      scenario = scn,
      table = res_delta_rmse$friedman
    )
    all_nemenyi[[length(all_nemenyi) + 1]] <- list(
      metric = "delta_RMSE",
      scenario = scn,
      table = res_delta_rmse$nemenyi
    )
  }
  
  
  ## Write Friedman tables sequentially to one CSV
  friedman_csv <- file.path(Results, paste0("Friedman_results_ST", st_num, ".csv"))
  if (file.exists(friedman_csv)) file.remove(friedman_csv)
  
  for (i in seq_along(all_friedman)) {
    meta_df <- data.frame(
      metric = all_friedman[[i]]$metric,
      scenario = all_friedman[[i]]$scenario,
      stringsAsFactors = FALSE
    )
    
    write.table(
      meta_df,
      file = friedman_csv,
      sep = ",",
      row.names = FALSE,
      col.names = TRUE,
      quote = FALSE,
      append = i != 1
    )
    
    write.table(
      all_friedman[[i]]$table,
      file = friedman_csv,
      sep = ",",
      row.names = FALSE,
      col.names = TRUE,
      quote = FALSE,
      append = TRUE
    )
    
    cat("\n", file = friedman_csv, append = TRUE)
  }
  
  ## Write Nemenyi matrices sequentially to one CSV
  nemenyi_csv <- file.path(Results, paste0("Nemenyi_results_ST", st_num, ".csv"))
  if (file.exists(nemenyi_csv)) file.remove(nemenyi_csv)
  
  for (i in seq_along(all_nemenyi)) {
    meta_df <- data.frame(
      metric = all_nemenyi[[i]]$metric,
      scenario = all_nemenyi[[i]]$scenario,
      stringsAsFactors = FALSE
    )
    
    write.table(
      meta_df,
      file = nemenyi_csv,
      sep = ",",
      row.names = FALSE,
      col.names = TRUE,
      quote = FALSE,
      append = i != 1
    )
    
    if (nrow(all_nemenyi[[i]]$table) > 0 && ncol(all_nemenyi[[i]]$table) > 0) {
      write.table(
        cbind(method = rownames(all_nemenyi[[i]]$table), all_nemenyi[[i]]$table),
        file = nemenyi_csv,
        sep = ",",
        row.names = FALSE,
        col.names = TRUE,
        quote = FALSE,
        append = TRUE
      )
    } else {
      write.table(
        data.frame(note = "Nemenyi test not computed due to insufficient complete data"),
        file = nemenyi_csv,
        sep = ",",
        row.names = FALSE,
        col.names = TRUE,
        quote = FALSE,
        append = TRUE
      )
    }
    
    cat("\n", file = nemenyi_csv, append = TRUE)
  }
  
})

