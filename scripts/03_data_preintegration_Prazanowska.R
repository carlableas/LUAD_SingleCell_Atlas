# ======================================================
# 03. Preprocesamiento preintegración del dataset Prazanowska et al (2023)
# (Optimizado para Seurat v5)
# ======================================================

library(Seurat)
library(harmony)
library(dplyr)
library(ggplot2)

# 1. Definir rutas
path_processed <- "data/processed/"
path_figures <- "results/figures/prazanowska"

input_file <- file.path(path_processed, "LUAD_rawcounts_filtered.rds")
output_file <- file.path(path_processed, "LUAD_preprocessed.rds")

# 2. Cargar el objeto LUAD
luad_obj <- readRDS(input_file)
DefaultAssay(luad_obj) <- "RNA"

# 3. % mitocondriales
luad_obj[["Percent_mt"]] <- PercentageFeatureSet(luad_obj, pattern = "^MT-")

# 4. QC BEFORE FILTER (guardar figura)
pdf(file.path(path_figures, "LUAD_QC_before_filter.pdf"), width = 10, height = 4)
VlnPlot(luad_obj, features = c("nFeature_RNA", "nCount_RNA", "Percent_mt"),
        ncol = 3, pt.size = 0)
dev.off()

# 5. Filtrado de células (ajusta límites si lo necesitas)
luad_obj <- subset(luad_obj,
                   subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & Percent_mt < 20)

# 6. QC AFTER FILTER
pdf(file.path(path_figures, "LUAD_QC_after_filter.pdf"), width = 10, height = 4)
VlnPlot(luad_obj, features = c("nFeature_RNA", "nCount_RNA", "Percent_mt"),
        ncol = 3, pt.size = 0)
dev.off()

# 7. Normalización (crea la capa "data" en Seurat v5)
luad_obj <- NormalizeData(luad_obj, normalization.method = "LogNormalize", verbose = FALSE)

# 8. Detectar HVGs
luad_obj <- FindVariableFeatures(luad_obj, selection.method = "vst", nfeatures = 3000, verbose = FALSE)
hvg <- VariableFeatures(luad_obj)
message("HVGs found: ", length(hvg))

# 9. Visualizar HVGs (top10)
top10 <- head(hvg, 10)
plot1 <- VariableFeaturePlot(luad_obj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
pdf(file.path(path_figures, "LUAD_HVGs.pdf"), width = 7, height = 5)
print(plot2)
dev.off()

# 10. Escalar SOLO las HVGs en la capa "data" (Seurat v5)
# layer = "data" es importante en v5 si el objeto inicialmente solo tiene counts
luad_obj <- ScaleData(luad_obj, features = hvg, layer = "data", verbose = FALSE)

# 11. PCA (usar las HVGs)
luad_obj <- RunPCA(luad_obj, features = hvg, npcs = 50, verbose = FALSE)

# PCA plot (guardar)
pdf(file.path(path_figures, "LUAD_PCA_plot.pdf"), width = 6, height = 5)
DimPlot(luad_obj, reduction = "pca") + theme_bw()
dev.off()

# 12. ElbowPlot (diagnóstico para elegir PCs)
pdf(file.path(path_figures, "LUAD_Elbow_plot.pdf"), width = 6, height = 5)
ElbowPlot(luad_obj, ndims = 50)
dev.off()

# 13. Harmony (corrección por batch; group.by.vars debe existir en metadata)
# Asegúrate de que "Study" es la columna correcta; si no, cambia por "orig.ident" o "sample"
if (! "Study" %in% colnames(luad_obj@meta.data)) {
  stop("'Study' no es una columna de metadata. Cambia group.by.vars al nombre correcto (ej. 'orig.ident' o 'sample').")
}
luad_obj <- RunHarmony(luad_obj, group.by.vars = "Study", assay.use = "RNA", verbose = TRUE)

# 14. UMAP + vecinos + clustering (usa 1:40 PCs, ajusta si ElbowPlot sugiere menos)
n_pcs <- 20
luad_obj <- RunUMAP(luad_obj, reduction = "harmony", dims = 1:n_pcs, verbose = FALSE)
luad_obj <- FindNeighbors(luad_obj, reduction = "harmony", dims = 1:n_pcs, verbose = FALSE)
luad_obj <- FindClusters(luad_obj, resolution = 0.5, verbose = FALSE)

# 15. Guardar UMAP y QC plots
pdf(file.path(path_figures, "LUAD_UMAP_clusters.pdf"), width = 6, height = 5)
DimPlot(luad_obj, reduction = "umap", label = TRUE, pt.size = 0.5) + theme_bw()
dev.off()

pdf(file.path(path_figures, "LUAD_UMAP_Study.pdf"), width = 6, height = 5)
print(DimPlot(luad_obj, reduction = "umap", group.by = "Study", pt.size = 0.5) + theme_bw())
dev.off()

pdf(file.path(path_figures, "LUAD_UMAP_Percent_mt.pdf"), width = 6, height = 5)
FeaturePlot(luad_obj, features = "Percent_mt")
dev.off()

# 16. Guardar objeto preprocesado final
saveRDS(luad_obj, output_file)

# (Opcional) guardar en h5Seurat si se quiere interoperabilidad
# library(SeuratDisk)
# SaveH5Seurat(luad_obj, filename = file.path(path_processed, "LUAD_preprocessed.h5seurat"), overwrite = TRUE)
