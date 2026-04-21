###############################################################################
# SC_ref_data_scenarios.R
# Additional dataset - create rm0, rm1, rm2, rm3, rm11, rm12
# 
# Implemented by Utkarsh Mahamune
# Bioinformatics Laboratory | Amsterdam UMC (Location AMC)
###############################################################################

source("Init_env.R")

reticulate::use_condaenv("py3.9", required = TRUE)
reticulate::py_config()

all_celltypes <- c(
  "Amygdala excitatory",
  "Astrocyte",
  "CGE interneuron",
  "Committed oligodendrocyte precursor",
  "Deep-layer corticothalamic and 6b",
  "Deep-layer intratelencephalic",
  "Eccentric medium spiny neuron",
  "LAMP5-LHX6 and Chandelier",
  "Medium spiny neuron",
  "MGE interneuron",
  "Oligodendrocyte",
  "Oligodendrocyte precursor",
  "Splatter",
  "Upper-layer intratelencephalic"
)

rm2_pairs <- list(
  c("Oligodendrocyte", "Committed oligodendrocyte precursor"),
  c("Medium spiny neuron", "Eccentric medium spiny neuron"),
  c("Upper-layer intratelencephalic", "Deep-layer intratelencephalic")
)

rm3_triplets <- list(
  c("Upper-layer intratelencephalic", "Deep-layer intratelencephalic", "Amygdala excitatory"),
  c("Eccentric medium spiny neuron", "Medium spiny neuron", "Splatter")
)

save_seurat_and_h5ad <- function(obj, out_prefix) {
  saveRDS(obj, paste0(out_prefix, ".rds"))
  
  py$save_h5ad_path <- paste0(out_prefix, ".h5ad")
  py$counts_mat <- Matrix::t(obj@assays$RNA@counts)
  py$obs_df <- obj@meta.data
  py$var_df <- data.frame(features = rownames(obj), row.names = rownames(obj))
  
  reticulate::py_run_string("
import anndata as ad
import scipy.sparse as sp

adata_out = ad.AnnData(
    X = sp.csr_matrix(counts_mat),
    obs = obs_df.copy(),
    var = var_df.copy()
)
adata_out.write_h5ad(save_h5ad_path)
")
}

rebuild_sc_ref <- function(sc.ref.data, keep_types) {
  Seurat::Idents(sc.ref.data) <- "supercluster_term"
  obj <- subset(sc.ref.data, idents = keep_types)
  
  obj <- Seurat::DietSeurat(obj, dimreducs = NULL, graphs = NULL) %>%
    Seurat::NormalizeData(verbose = FALSE) %>%
    Seurat::FindVariableFeatures(selection.method = "vst", nfeatures = 3000, verbose = FALSE) %>%
    Seurat::ScaleData(verbose = FALSE) %>%
    Seurat::RunPCA(npcs = 30, verbose = FALSE) %>%
    Seurat::RunUMAP(reduction = "pca", dims = 1:30, verbose = FALSE)
  
  obj
}

sc.ref.full <- readRDS(file.path(Results, "rm0", "sc.ref.data.1.rds"))

## rm0 already exists from SC_ref_data.R

## rm1: remove one cell type sequentially
for (i in seq_along(all_celltypes)) {
  keep_types <- setdiff(all_celltypes, all_celltypes[i])
  obj <- rebuild_sc_ref(sc.ref.full, keep_types)
  save_seurat_and_h5ad(obj, file.path(Results, "rm1", paste0("sc.ref.data.", i)))
}

## rm2: remove selected pairs
for (i in seq_along(rm2_pairs)) {
  keep_types <- setdiff(all_celltypes, rm2_pairs[[i]])
  obj <- rebuild_sc_ref(sc.ref.full, keep_types)
  save_seurat_and_h5ad(obj, file.path(Results, "rm2", paste0("sc.ref.data.", i)))
}

## rm3: remove selected triplets
for (i in seq_along(rm3_triplets)) {
  keep_types <- setdiff(all_celltypes, rm3_triplets[[i]])
  obj <- rebuild_sc_ref(sc.ref.full, keep_types)
  save_seurat_and_h5ad(obj, file.path(Results, "rm3", paste0("sc.ref.data.", i)))
}

## rm11: complement of rm3 -> keep only triplets
for (i in seq_along(rm3_triplets)) {
  keep_types <- rm3_triplets[[i]]
  obj <- rebuild_sc_ref(sc.ref.full, keep_types)
  save_seurat_and_h5ad(obj, file.path(Results, "rm11", paste0("sc.ref.data.", i)))
}

## rm12: complement of rm2 -> keep only pairs
for (i in seq_along(rm2_pairs)) {
  keep_types <- rm2_pairs[[i]]
  obj <- rebuild_sc_ref(sc.ref.full, keep_types)
  save_seurat_and_h5ad(obj, file.path(Results, "rm12", paste0("sc.ref.data.", i)))
}