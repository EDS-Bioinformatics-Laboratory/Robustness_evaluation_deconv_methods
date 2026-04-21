###############################################################################
# Generate_ST_data.R
# Additional dataset - one ST dataset only
#
# Usage:
# Rscript Generate_ST_data.R 4 8 10 15 1
###############################################################################

source("Init_env.R")

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 5) {
  stop("Expected 5 arguments: min_ct max_ct min_cells max_cells dataset_index")
}

min_ct <- as.integer(args[1])
max_ct <- as.integer(args[2])
min_cells <- as.integer(args[3])
max_cells <- as.integer(args[4])
dataset_index <- as.integer(args[5])


set.seed(1234)

sc_ref_path <- file.path("..", "..", "1_Generate_sc_ref_data", "Results", "rm0", "sc.ref.data.1.rds")
sc.ref.data <- readRDS(sc_ref_path)
Seurat::Idents(sc.ref.data) <- "supercluster_term"

celltypes <- sort(unique(sc.ref.data$supercluster_term))
n.spots <- 1600

sample_one_spot <- function() {
  n_types <- sample(min_ct:max_ct, size = 1)
  chosen_types <- sample(celltypes, size = n_types, replace = FALSE)
  n_cells <- sample(min_cells:max_cells, size = 1)
  
  per_type <- rep(1, n_types)
  remaining <- n_cells - n_types
  if (remaining > 0) {
    add_counts <- as.vector(stats::rmultinom(1, size = remaining, prob = rep(1, n_types)))
    per_type <- per_type + add_counts
  }
  
  cell_ids <- unlist(
    lapply(seq_along(chosen_types), function(i) {
      Seurat::WhichCells(sc.ref.data, idents = chosen_types[i], downsample = per_type[i], seed = sample.int(1e6, 1))
    }),
    use.names = FALSE
  )
  
  cell_ids
}

spot_cells <- lapply(seq_len(n.spots), function(i) sample_one_spot())

all_genes <- rownames(sc.ref.data)
spatial.count.matrix <- matrix(
  0,
  nrow = length(all_genes),
  ncol = n.spots,
  dimnames = list(all_genes, paste0("spot_", seq_len(n.spots)))
)

spots.metadata.count <- matrix(
  0,
  nrow = n.spots,
  ncol = length(celltypes),
  dimnames = list(paste0("spot_", seq_len(n.spots)), celltypes)
)

spots.metadata.prob <- spots.metadata.count

for (i in seq_len(n.spots)) {
  cells_i <- spot_cells[[i]]
  counts_i <- Matrix::rowSums(sc.ref.data@assays$RNA@counts[, cells_i, drop = FALSE])
  spatial.count.matrix[, i] <- as.numeric(counts_i)
  
  tab_i <- table(sc.ref.data$supercluster_term[cells_i])
  spots.metadata.count[i, names(tab_i)] <- as.numeric(tab_i)
  spots.metadata.prob[i, ] <- spots.metadata.count[i, ] / sum(spots.metadata.count[i, ])
}

spatial.count.matrix <- methods::as(spatial.count.matrix, "matrix")
spatial.count.matrix <- Matrix::Matrix(spatial.count.matrix, sparse = TRUE)

row_col <- function(n.spots) {
  c_ <- as.integer(n.spots^0.5 + 0.5)
  while ((n.spots %% c_) != 0) {
    c_ <- c_ - 1
  }
  c(c_, n.spots / c_)
}

r_c <- row_col(n.spots)

x.coords <- sample(x = r_c[1] * 2, size = n.spots, replace = TRUE)
y.coords <- sample(x = r_c[2] * 2, size = n.spots, replace = TRUE)

spatial.coord <- data.frame(x = x.coords,
                            y = y.coords,
                            row.names = colnames(spatial.count.matrix))

saveRDS(spatial.count.matrix, file.path(Spatial_Data, paste0("count.matrix.", dataset_index, ".rds")))
saveRDS(as.data.frame(spots.metadata.prob), file.path(Spatial_Data, paste0("metadata.", dataset_index, ".rds")))
saveRDS(spatial.coord, file.path(Spatial_Data, paste0("coord.", dataset_index, ".rds")))

reticulate::use_condaenv("py3.9", required = TRUE)
reticulate::py_config()

py$save_h5ad_path <- file.path(Spatial_Data, paste0("spatial_data.", dataset_index, ".h5ad"))
py$counts_mat <- as.matrix(Matrix::t(spatial.count.matrix))
py$obs_df <- as.data.frame(spots.metadata.prob, check.names = FALSE)
py$var_df <- data.frame(features = rownames(spatial.count.matrix), row.names = rownames(spatial.count.matrix), check.names = FALSE)

reticulate::py_run_string("
import anndata as ad
import scipy.sparse as sp
import numpy as np
import pandas as pd

adata_out = ad.AnnData(
    X = sp.csr_matrix(counts_mat),
    obs = obs_df.copy(),
    var = var_df.copy()
)
adata_out.write_h5ad(save_h5ad_path)
")