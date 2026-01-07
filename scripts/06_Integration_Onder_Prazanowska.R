# ======================================================

# 06. Integración del dataset de Onder et al (2025) y Prazanowska et al (2023)

# Optimizado para Seurat v5 y bajo consumo de RAM

# ======================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(stringr)

path_processed <- "data/processed/"
path_figures <- "results/figures/integration/"

# Archivos de entrada

ref_file <- file.path(path_processed, "LUAD_preprocessed.rds")
new_file <- file.path(path_processed, "Onder_LUAD_preprocessed.rds")

# Archivo de salida

output_file <- file.path(path_processed, "LUAD_integrated_with_Onder.rds")

# 1. Cargar datasets

ref <- readRDS(ref_file)
onder <- readRDS(new_file)

# 2. Asegurarse de que ambos usan RNA

DefaultAssay(ref) <- "RNA"
DefaultAssay(onder) <- "RNA"

# 3. Convertir genes de Ensembl a HGNC en Onder y eliminar duplicados

counts_mat <- GetAssayData(onder, assay = "RNA", layer = "counts")
gene_symbols <- str_split_fixed(rownames(counts_mat), "\\.", 2)[,2]

keep_idx <- !duplicated(gene_symbols)
counts_mat <- counts_mat[keep_idx, ]
rownames(counts_mat) <- gene_symbols[keep_idx]

# Reemplazar assay limpio

onder[["RNA"]] <- NULL
onder[["RNA"]] <- CreateAssayObject(counts = counts_mat)

# Liberar memoria

gc()

# 4. Submuestreo opcional si dataset muy grande (ejemplo: 20000 células)

if(ncol(ref) > 20000){
  set.seed(123)
  ref_subset <- subset(ref, cells = sample(colnames(ref), 20000))
} else {
  ref_subset <- ref
}

if(ncol(onder) > 20000){
  set.seed(123)
  onder_subset <- subset(onder, cells = sample(colnames(onder), 20000))
} else {
  onder_subset <- onder
}

# 5. Encontrar HVGs sobre capa "data" (ahorra memoria)

ref_subset <- FindVariableFeatures(ref_subset, selection.method = "vst", nfeatures = 1500, assay = "RNA", layer = "data")
onder_subset <- FindVariableFeatures(onder_subset, selection.method = "vst", nfeatures = 1500, assay = "RNA", layer = "data")

# 6. Mantener solo genes comunes

common_genes <- intersect(VariableFeatures(ref_subset), VariableFeatures(onder_subset))
VariableFeatures(ref_subset) <- common_genes
VariableFeatures(onder_subset) <- common_genes

# 7. Lista de objetos a integrar

objects_list <- list(ref_subset, onder_subset)

# 8. Selección de features y anclajes
features <- common_genes

anchors <- FindIntegrationAnchors(
  object.list = objects_list,
  anchor.features = features,
  dims = 1:30
)

# 9. Integrar datasets

combined <- IntegrateData(anchorset = anchors, dims = 1:20)

# 10. Post-integración

DefaultAssay(combined) <- "integrated"
combined <- ScaleData(combined, features = VariableFeatures(combined), verbose = FALSE)
combined <- RunPCA(combined, npcs = 30, verbose = FALSE)

# 11. UMAP + vecinos + clustering

combined <- RunUMAP(combined, dims = 1:30, verbose = FALSE)
combined <- FindNeighbors(combined, dims = 1:30, verbose = FALSE)
combined <- FindClusters(combined, resolution = 0.5, verbose = FALSE)

# 12. Metadata por defecto si no existe

if(!"orig.ident" %in% colnames(combined@meta.data)){
  combined$orig.ident <- "Dataset"
}

# 13. Guardar figuras

ggsave(file.path(path_figures, "integration_PCA.png"),
       DimPlot(combined, reduction = "pca") + theme_bw(), width = 6, height = 5)
ggsave(file.path(path_figures, "integration_UMAP_clusters.png"),
       DimPlot(combined, reduction = "umap", label = TRUE, repel = TRUE) + theme_bw(), width = 6, height = 5)
ggsave(file.path(path_figures, "integration_UMAP_study.png"),
       DimPlot(combined, reduction = "umap", group.by = "orig.ident") + theme_bw(), width = 6, height = 5)

# 14. Guardar objeto integrado

saveRDS(combined, output_file)

# 15. Limpiar memoria

rm(ref, onder, ref_subset, onder_subset, combined, counts_mat)
gc()
