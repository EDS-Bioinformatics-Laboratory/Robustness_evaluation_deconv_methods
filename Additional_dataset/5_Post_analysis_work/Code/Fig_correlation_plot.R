

source("Init_env.R")

sc.data <- readRDS(file.path("../../1_Generate_sc_ref_data/Results/", "sc.data.rds"))


# get RNA expression matrix once
expr_mat <- Seurat::GetAssayData(
  object = sc.data,
  assay  = "RNA",
  slot   = "data"
)

# keep only celltypes that are actually present in the final reference data
celltypes <- sort(unique(sc.data$supercluster_term))
celltypes_present <- celltypes[table(sc.data$supercluster_term) > 250]

# average expression per celltype
gene.exp <- sapply(celltypes_present, function(ct) {
  cellnames <- rownames(sc.data@meta.data)[sc.data$supercluster_term == ct]
  
  if (length(cellnames) == 1) {
    as.vector(expr_mat[, cellnames])
  } else {
    Matrix::rowMeans(expr_mat[, cellnames, drop = FALSE])
  }
})

# make sure result is a matrix/data.frame with correct rownames/colnames
gene.exp <- as.data.frame(gene.exp)
rownames(gene.exp) <- rownames(expr_mat)
colnames(gene.exp) <- celltypes_present

# correlation matrix
heatmap.corr <- cor(as.matrix(gene.exp), method = "pearson")
write.csv(heatmap.corr, file = file.path(Results, "Correlation_matrix.csv"))

# reshape for plotting
heatmap.corr.mat <- reshape2::melt(heatmap.corr, na.rm = TRUE)

# round only correlation values
heatmap.corr.mat$value <- round(heatmap.corr.mat$value, 2)

# diagonal mask
heatmap.corr.mat$diagonal <- ifelse(
  heatmap.corr.mat$Var1 == heatmap.corr.mat$Var2,
  "diagonal",
  "non-diagonal"
)

# plot
corr.plot <- ggplot(heatmap.corr.mat, aes(x = Var2, y = forcats::fct_rev(Var1), fill = value)) +
  geom_tile(color = "white") +
  geom_text(aes(label = value), color = "black", size = 3) +
  geom_tile(
    data = subset(heatmap.corr.mat, diagonal == "diagonal"),
    fill = "gray40",
    color = "white"
  ) +
  scale_fill_gradient(low = "white", high = "deepskyblue4") +
  scale_x_discrete(labels = celltype_labels) +
  scale_y_discrete(labels = celltype_labels) +
  theme(
    legend.title = element_text(size = 8, color = "dodgerblue4"),
    legend.text = element_text(size = 6),
    legend.key.size = unit(0.5, "cm"),
    legend.box.margin = margin(2, 2, 2, 2),
    plot.title = element_text(size = 8, hjust = 0, color = "dodgerblue4"),
    panel.background = element_rect(fill = "white"),
    axis.text.x = element_text(size = 8, color = "black", angle = 45, hjust = 1, vjust = 1),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey100", linewidth = 0.1)
  ) +
  labs(
    # title = "with RNA assay",
    fill = "Correlation"
  ) +
  guides(color = guide_legend(override.aes = list(size = 5)))

corr.plot

png(file = file.path(Results, "Fig_Celltype_corr.jpg"),
    res = 450, width = 7.2, height = 4.8, units = "in")
print(corr.plot)
dev.off()