# ======================================================
# 09. Procesamiento de preintegración del dataset de Zuani et al. (2024)
# ======================================================

library(Seurat)
library(ggplot2)

path_processed <- "data/processed/"
path_figures <- "results/figures/DeZuani"

blocks <- c("DeZuani_block1", "DeZuani_block2")
processed_blocks <- list()

for (b in blocks) {
  
  message("Procesando: ", b)
  
  # 1. Cargar solo este bloque
  seu <- readRDS(file.path(path_processed, paste0(b, ".rds")))
  
  # 2. % mt
  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  
  # 3. QC
  seu <- subset(seu,
                subset = nFeature_RNA > 200 &
                  nFeature_RNA < 6000 &
                  percent.mt < 20)
  
  # 4. 
  
  seu <- NormalizeData(seu)
  
  # 5. HVGs
  seu <- FindVariableFeatures(seu)
  
  # 6. Guardar bloque ya procesado en disco
  saveRDS(seu, file.path(path_processed, paste0(b, "_processed.rds")))
  
  # 7. Agregar solo el nombre (para luego cargarlos)
  processed_blocks[[b]] <- paste0(b, "_processed.rds")
  
  # 8. Liberar memoria
  rm(seu)
  gc()
}

#Solo se proceso el bloque_1 por falta de memoria ##


# ======================================================
# Continuar SOLO con el bloque 1 (SIN MERGE)
# ======================================================

# Cargar el bloque procesado
deZuani <- readRDS(file.path(path_processed, "DeZuani_block1_processed.rds"))

# HVGs del bloque (ya calculados)
hvg <- VariableFeatures(deZuani)

# Escalado
deZuani <- ScaleData(deZuani, features = hvg)

# PCA
deZuani <- RunPCA(deZuani, features = hvg, npcs = 30)

# PCA plot (guardar)
png(file.path(path_figures, "deZuani_PCA_plot.png"), width = 6, height = 5, units = "in", res = 300)
DimPlot(deZuani, reduction = "pca") + theme_bw()
dev.off()


# Vecinos, Clustering y UMAP
deZuani <- FindNeighbors(deZuani, dims = 1:20)
deZuani <- FindClusters(deZuani, resolution = 0.5)
deZuani <- RunUMAP(deZuani, dims = 1:20)


# 15. Guardar UMAP y QC plots
png(file.path(path_figures, "deZuani_UMAP_clusters.png"), width = 6, height = 5, units = "in", res = 300)
DimPlot(deZuani, reduction = "umap", label = TRUE, pt.size = 0.5) + theme_bw()
dev.off()

png(file.path(path_figures, "deZuani_UMAP_sample.png"), width = 6, height = 5, units = "in", res = 300)
print(
  DimPlot(deZuani, reduction = "umap", group.by = "sample", pt.size = 0.5) +
    theme_bw()
)
dev.off()

png(file.path(path_figures, "deZuani_UMAP_Percent_mt.png"), width = 6, height = 5, units = "in", res = 300)
FeaturePlot(deZuani, features = "percent.mt")
dev.off()


# Guardar objeto final SOLO del bloque 1
saveRDS(deZuani, file.path(path_processed, "DeZuani_block1_final.rds"))


gc()
