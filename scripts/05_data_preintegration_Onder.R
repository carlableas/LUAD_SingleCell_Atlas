# ======================================================
# 05.Procesamiento de preintegración del dataset de Onder et al (2025)
# ======================================================

#Paquetes necesarios
library(Seurat)
library(dplyr)
library(ggplot2)

# 1. Definir rutas
path_processed <- "data/processed/"
path_figures <- "results/figures/Onder"
input_file <- file.path(path_processed, "Onder_LUAD_clean.rds")
output_file <- file.path(path_processed, "Onder_LUAD_preprocessed.rds")


# 3. Cargar el dataset Onder et al. (2025)
onder <- readRDS(input_file)
DefaultAssay(onder) <- "RNA"

# 4. Calcular % de genes mitocondriales
onder[["Percent_mt"]] <- PercentageFeatureSet(onder, pattern = "^MT-")

# 5. Visualizar QC inicial
VlnPlot(onder, features = c("nFeature_RNA", "nCount_RNA", "Percent_mt"),
        ncol = 3, pt.size = 0)

# 6. Filtrado de células de baja calidad
onder <- subset(onder, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & Percent_mt < 20)

# 7. Normalizar datos

onder <- NormalizeData(onder, normalization.method = "LogNormalize", 
                       verbose = FALSE)

# 8. Identificar genes altamente variables
onder <- FindVariableFeatures(onder, selection.method = "vst",
                              nfeatures = 3000)

# Visualizar genes variables
top10 <- head(VariableFeatures(onder), 10)
plot1 <- VariableFeaturePlot(onder)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
plot2

# 9. Escalar datos
hvg <- VariableFeatures(onder)
onder <- ScaleData(onder, features = hvg)

# 10. PCA
onder <- RunPCA(onder, features = hvg)

# Visualizar resultados
DimPlot(onder, reduction = "pca") + theme_bw()
DimHeatmap(onder, dims = 1:5, cells = 500, balanced = TRUE)

# Determinar número óptimo de PCs
ElbowPlot(onder, ndims = 50)

# 11. Clustering
onder <- FindNeighbors(onder, dims = 1:20)
onder <- FindClusters(onder, resolution = 0.5)

# 12. UMAP 
onder <- RunUMAP(onder, dims = 1:20)
DimPlot(onder, reduction = "umap", label = TRUE)

# 13. Visualización
DimPlot(onder, reduction = "umap", label = TRUE, pt.size = 0.5) + theme_bw()
FeaturePlot(onder, features = "Percent_mt", cols = c("green", "blue"))

# 11. Guardar objeto preprocesado e imagenes

# --- QC inicial ---
pdf(file.path(path_figures, "Onder_QC_before_filter.pdf"), width = 10, height = 4)
VlnPlot(onder, features = c("nFeature_RNA", "nCount_RNA", "Percent_mt"),
        ncol = 3, pt.size = 0)
dev.off()

# --- QC después del filtrado ---
pdf(file.path(path_figures, "Onder_QC_after_filter.pdf"), width = 10, height = 4)
VlnPlot(subset(onder, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & Percent_mt < 20),
        features = c("nFeature_RNA", "nCount_RNA", "Percent_mt"), ncol = 3, pt.size = 0)
dev.off()

# --- PCA plot ---
pdf(file.path(path_figures, "Onder_PCA_plot.pdf"), width = 6, height = 5)
DimPlot(onder, reduction = "pca") + theme_bw()
dev.off()

# --- Elbow plot (selección de PCs) ---
pdf(file.path(path_figures, "Onder_Elbow_plot.pdf"), width = 6, height = 5)
ElbowPlot(onder)
dev.off()

# --- UMAP clusters ---
pdf(file.path(path_figures, "Onder_UMAP_clusters.pdf"), width = 6, height = 5)
DimPlot(onder, reduction = "umap", label = TRUE, pt.size = 0.5) + theme_bw()
dev.off()

# --- UMAP Percent_mt (opcional) ---
pdf(file.path(path_figures, "Onder_UMAP_Percent_mt.pdf"), width = 6, height = 5)
FeaturePlot(onder, features = "Percent_mt", cols = c("green", "blue"))
dev.off()

# --- Guardar objeto preprocesado ---
saveRDS(onder, output_file)

# 12. Liberar memoria
#rm(onder)
#gc()