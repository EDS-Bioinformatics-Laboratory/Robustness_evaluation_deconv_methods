###############################################################################
# SC_ref_data.R
# Additional dataset - create full reference dataset
# 
# Implemented by Utkarsh Mahamune
# Bioinformatics Laboratory | Amsterdam UMC (Location AMC)
###############################################################################

source("Init_env.R")

# Use the conda Python environment before any Python call
reticulate::use_condaenv("py3.9", required = TRUE)
reticulate::py_config()

# 1. Read .h5ad into Seurat
h5ad_file <- file.path(Data, "brain_hypo.h5ad")
py$h5ad_file <- normalizePath(h5ad_file, mustWork = TRUE)

reticulate::py_run_string("
import anndata as ad
import pandas as pd
import scipy.sparse as sp

adata = ad.read_h5ad(h5ad_file)

# Expression matrix
X = adata.X
if sp.issparse(X):
    X = X.tocsc()
else:
    X = sp.csc_matrix(X)

# Cell metadata
obs = adata.obs.copy()

# Make metadata safe for R data.frame conversion
for col in obs.columns:
    dt = str(obs[col].dtype)
    if dt in ['category', 'object', 'string', 'boolean']:
        obs[col] = obs[col].astype(str)

# Matrix pieces for R reconstruction
var_names = adata.var_names.astype(str).tolist()
obs_names = adata.obs_names.astype(str).tolist()
X_data = X.data
X_indices = X.indices
X_indptr = X.indptr
X_shape = X.shape
")

# Reconstruct sparse matrix in R
mat <- methods::new(
  Class = "dgCMatrix",
  Dim = as.integer(reticulate::py$X_shape),
  p = as.integer(reticulate::py$X_indptr),
  i = as.integer(reticulate::py$X_indices),
  x = as.numeric(reticulate::py$X_data)
)

# .h5ad is typically cells x genes; Seurat expects genes x cells
mat <- Matrix::t(mat)
rownames(mat) <- reticulate::py$var_names
colnames(mat) <- reticulate::py$obs_names

# Metadata
meta <- as.data.frame(reticulate::py$obs, stringsAsFactors = FALSE)
rownames(meta) <- reticulate::py$obs_names

# Create and save Seurat object
sc.data <- Seurat::CreateSeuratObject(
  counts = mat,
  meta.data = meta,
  assay = "RNA",
  project = "brain_hypo"
)

saveRDS(sc.data, file.path(Results, "sc.data.rds"))

# 2. Reload object for EDA
sc.data <- readRDS(file.path(Results, "sc.data.rds"))

# 3. Convert Ensembl IDs to gene symbols
counts <- Seurat::GetAssayData(sc.data, assay = "RNA", slot = "counts")
meta   <- sc.data@meta.data

old_ids <- rownames(counts)
old_ids_clean <- sub("\\..*$", "", old_ids)  # remove version suffix if present

gene_symbols <- AnnotationDbi::mapIds(
  x = org.Hs.eg.db,
  keys = old_ids_clean,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

new_gene_names <- ifelse(is.na(gene_symbols) | gene_symbols == "", old_ids, gene_symbols)
new_gene_names <- make.unique(new_gene_names)

rownames(counts) <- new_gene_names

sc.data <- Seurat::CreateSeuratObject(
  counts = counts,
  meta.data = meta,
  assay = "RNA",
  project = "brain_hypo"
)

cat("First 10 renamed features:\n")
print(head(rownames(sc.data), 10))

cat("\nNumber of input features:", length(old_ids), "\n")
cat("Number mapped to symbols:", sum(!is.na(gene_symbols) & gene_symbols != ""), "\n")
cat("Number kept as Ensembl IDs:", sum(is.na(gene_symbols) | gene_symbols == ""), "\n")

# 4. QC metrics
sc.data[["percent.ribo"]] <- Seurat::PercentageFeatureSet(sc.data, pattern = "^RPS|^RPL")

cat("\nObject dimensions:\n")
print(dim(sc.data))

cat("\nSummary: nFeature_RNA\n")
print(summary(sc.data$nFeature_RNA))

cat("\nSummary: nCount_RNA\n")
print(summary(sc.data$nCount_RNA))

cat("\nSummary: percent.mt\n")
print(summary(sc.data$fraction_mitochondrial))

cat("\nSummary: percent.ribo\n")
print(summary(sc.data$percent.ribo))

cat("\nTop metadata columns:\n")
print(colnames(sc.data@meta.data))

# 5. Plot helpers
plot_histogram <- function(df, var, title, bins = 100) {
  ggplot2::ggplot(df, ggplot2::aes(x = .data[[var]])) +
    ggplot2::geom_histogram(bins = bins) +
    ggplot2::theme_classic() +
    ggplot2::ggtitle(title)
}

plot_cluster_bar <- function(df, x_col, y_col, x_lab, y_lab) {
  ggplot2::ggplot(df, ggplot2::aes(x = reorder(.data[[x_col]], .data[[y_col]]), y = .data[[y_col]])) +
    ggplot2::geom_col() +
    ggplot2::coord_flip() +
    ggplot2::geom_text(ggplot2::aes(label = .data[[y_col]]), hjust = 0, size = 3.5) +
    ggplot2::theme_classic() +
    ggplot2::labs(x = x_lab, y = y_lab)
}

get_pallete <- function(n) {
  # https://stackoverflow.com/questions/15282580/how-to-generate-a-number-of-most-distinctive-colors-in-r
  # Maximum distinct colors you can get is 28
  library(RColorBrewer)
  qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual' &
                                    brewer.pal.info$colorblind == T,]
  col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors,
                             rownames(qual_col_pals)))
  return(col_vector[1:n])
}

# 6. EDA plots
pdf(file.path(Results, "brain_hypo_EDA.pdf"), width = 14.4, height = 8.4)

# QC violin plots
p1 <- Seurat::VlnPlot(
  sc.data,
  features = c("nFeature_RNA", "nCount_RNA", "fraction_mitochondrial"),
  ncol = 3,
  pt.size = 0
)
print(p1)

# QC scatter plots
p2 <- Seurat::FeatureScatter(sc.data, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
print(p2)
p3 <- Seurat::FeatureScatter(sc.data, feature1 = "nCount_RNA", feature2 = "fraction_mitochondrial")
print(p3)
p4 <- Seurat::FeatureScatter(sc.data, feature1 = "nFeature_RNA", feature2 = "fraction_mitochondrial")
print(p4)

# Histograms
p5 <- plot_histogram(sc.data@meta.data, "nFeature_RNA", "Distribution of nFeature_RNA")
print(p5)
p6 <- plot_histogram(sc.data@meta.data, "nCount_RNA", "Distribution of nCount_RNA")
print(p6)
p7<- plot_histogram(sc.data@meta.data, "fraction_mitochondrial", "Distribution of fraction_mitochondrial")
print(p7)

# Top expressed genes
gene_counts <- Matrix::rowSums(Seurat::GetAssayData(sc.data, assay = "RNA", slot = "counts"))
top_genes <- sort(gene_counts, decreasing = TRUE)[1:min(25, length(gene_counts))]
top_df <- data.frame(
  gene = factor(names(top_genes), levels = rev(names(top_genes))),
  counts = as.numeric(top_genes)
)

p8 <- ggplot2::ggplot(top_df, ggplot2::aes(x = gene, y = counts)) +
  ggplot2::geom_col() +
  ggplot2::coord_flip() +
  ggplot2::theme_classic() +
  ggplot2::ggtitle("Top expressed genes")
print(p8)

# Number of cells expressing each gene
cells_per_gene <- Matrix::rowSums(Seurat::GetAssayData(sc.data, assay = "RNA", slot = "counts") > 0)
p9 <- plot_histogram(
  data.frame(cells_per_gene = cells_per_gene),
  "cells_per_gene",
  "Number of cells expressing each gene"
)
print(p9)

# 7. Standard Seurat workflow
sc.data <- Seurat::NormalizeData(sc.data, verbose = FALSE)

p10 <- Seurat::VlnPlot(
  sc.data,
  features = c("nFeature_RNA", "nCount_RNA", "fraction_mitochondrial"),
  ncol = 3,
  pt.size = 0
)
print(p10)

sc.data <- Seurat::FindVariableFeatures(
  sc.data,
  selection.method = "vst",
  nfeatures = 3000,
  verbose = FALSE
)

p11 <- Seurat::VariableFeaturePlot(sc.data)
print(p11)

top25 <- head(Seurat::VariableFeatures(sc.data), 25)
p12 <- Seurat::LabelPoints(
  plot = Seurat::VariableFeaturePlot(sc.data),
  points = top25,
  repel = TRUE,
  xnudge = 0,
  ynudge = 0
)
print(p12)

sc.data <- Seurat::ScaleData(sc.data, verbose = FALSE)
sc.data <- Seurat::RunPCA(sc.data, npcs = 50, verbose = FALSE)

p13 <- Seurat::ElbowPlot(sc.data, ndims = 50)
print(p13)

# Based on elbow plot
dims_use <- 1:30

sc.data <- Seurat::FindNeighbors(sc.data, dims = dims_use, verbose = FALSE)

for (r in seq(0.1, 0.9, by = 0.1)) {
  sc.data <- Seurat::FindClusters(sc.data, resolution = r, verbose = FALSE)
}
p14 <- clustree::clustree(sc.data, prefix = "RNA_snn_res.")
print(p14)

sc.data <- Seurat::RunUMAP(sc.data, dims = dims_use, verbose = FALSE)

# Cluster counts by provided annotation
cluster_df <- as.data.frame(table(sc.data$supercluster_term))
colnames(cluster_df) <- c("supercluster_term", "Freq")
print(plot_cluster_bar(cluster_df, "supercluster_term", "Freq", "Supercluster", "Number of cells"))

# UMAPs
p15 <- Seurat::DimPlot(
  sc.data,
  reduction = "umap",
  label = TRUE,
  label.box = TRUE,
  group.by = "RNA_snn_res.0.3"
) + Seurat::NoLegend()

p16 <- Seurat::DimPlot(
  sc.data,
  reduction = "umap",
  cols = get_pallete(length(unique(sc.data$supercluster_term))),
  label = TRUE,
  repel = TRUE,
  label.box = TRUE,
  label.size = 2,
  group.by = "supercluster_term"
) +
  ggplot2::ggtitle("Supraoptic region of Hypothalamus - full dataset") +
  Seurat::NoLegend()

print(p15 + p16)

# QC metrics on UMAP
p17 <- Seurat::FeaturePlot(
  sc.data,
  features = c("nCount_RNA", "nFeature_RNA", "fraction_mitochondrial")
)
print(p17)

# 8. Downstream processing / downsampling
cat("Number of cells per celltype cluster\n")
print(table(sc.data$supercluster_term))

# Keep cell types with enough cells
nr_cells_cutoff <- 250
idents.use <- data.frame(sort(table(sc.data$supercluster_term))) %>%
  dplyr::filter(Freq >= nr_cells_cutoff) %>%
  dplyr::pull(Var1)

Seurat::Idents(sc.data) <- "supercluster_term"
sc.data.subset <- subset(sc.data, idents = idents.use)

# Downsample cells per cell type
cell.lists <- Seurat::WhichCells(sc.data.subset, downsample = 300, seed = 15)
sc.data.subset <- sc.data.subset[, cell.lists]

print(table(sc.data.subset$supercluster_term))

p18 <- Seurat::DimPlot(
  sc.data.subset,
  reduction = "umap",
  cols = get_pallete(length(unique(sc.data$supercluster_term))),
  label = TRUE,
  repel = TRUE,
  label.box = TRUE,
  label.size = 2,
  group.by = "supercluster_term"
) +
  ggplot2::ggtitle("Supraoptic region of Hypothalamus - downsampled dataset") +
  Seurat::NoLegend()
print(p18)

cluster_df <- as.data.frame(table(sc.data.subset$supercluster_term))
colnames(cluster_df) <- c("supercluster_term", "Freq")
p19 <- plot_cluster_bar(cluster_df, "supercluster_term", "Freq", "Supercluster", "Number of cells")
print(p19)

saveRDS(sc.data.subset, file.path(Results, "sc.data.subset.rds"))

# 9. Downsample on features
counts <- sc.data.subset@assays$RNA@counts

# Percent of cells expressing each gene
gene.percent.exp <- rowMeans(counts > 0) * 100

genes.filter.1 <- names(gene.percent.exp[gene.percent.exp > 3])

genes.filter.2 <- names(
  gene.percent.exp[gene.percent.exp < 3 & gene.percent.exp > 0.01]
)

# Mean expression among non-zero cells
nonz.mean <- rowSums(counts) / rowSums(counts > 0)
genes.filter.3 <- names(nonz.mean[nonz.mean > 2])

genes.filter <- union(genes.filter.1, intersect(genes.filter.2, genes.filter.3))

sc.data.ref <- Seurat::CreateSeuratObject(
  counts = sc.data.subset@assays$RNA@counts[genes.filter, ],
  meta.data = sc.data.subset@meta.data
)

sc.data.ref <- sc.data.ref %>%
  Seurat::FindVariableFeatures(selection.method = "vst", nfeatures = 3000, verbose = FALSE) %>%
  Seurat::ScaleData(verbose = FALSE) %>%
  Seurat::RunPCA(npcs = 30, verbose = FALSE) %>%
  Seurat::RunUMAP(reduction = "pca", dims = 1:30, verbose = FALSE)

saveRDS(sc.data.ref, file.path(Results, "rm0", "sc.ref.data.1.rds"))

py$save_h5ad_path <- file.path(Results, "rm0", "sc.ref.data.1.h5ad")
py$counts_mat <- Matrix::t(sc.data.ref@assays$RNA@counts)
py$obs_df <- sc.data.ref@meta.data
py$var_df <- data.frame(features = rownames(sc.data.ref), row.names = rownames(sc.data.ref))

reticulate::py_run_string("
import anndata as ad
import pandas as pd
import scipy.sparse as sp

adata_out = ad.AnnData(
    X = sp.csr_matrix(counts_mat),
    obs = obs_df.copy(),
    var = var_df.copy()
)
adata_out.write_h5ad(save_h5ad_path)
")

dev.off()

# 10. Saving manuscript-ready plots
png(file = file.path(Results, "suppl_fig_1a.png"), res = 450,
    width = 7.2, height = 4.8, units = "in")
print(p16)
dev.off()

png(file = file.path(Results, "suppl_fig_1b.png"), res = 450,
    width = 7.2, height = 4.8, units = "in")
print(p18)
dev.off()
