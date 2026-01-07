# ======================================================
# 10. Anotación celular a nivel 1 del atlas LUAD
# ======================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(stringr)

path_processed <- "data/processed/"
path_figures <- "results/figures/annotation_nivel1/"
path_tables <- "results/tables/annotation_nivel1"

# Archivos de entrada
ref_file <- file.path(path_processed, "LUAD_integrated_with_Onder.rds")

# Cargar objeto integrado
combined <- readRDS(ref_file)

#Verificamos el objeto
combined
ncol(combined)      # número de células
nrow(combined)      # número de genes
table(combined$Study)   #variable de los datasets usados

#Fijamos identidades de los clusters
Idents(combined) <- "seurat_clusters"
table(Idents(combined))

#Usamos RNA para encontrar marcadores
DefaultAssay(combined) <- "RNA"

# Unir capas del assay RNA (OBLIGATORIO en Seurat v5)
combined <- JoinLayers(combined, assay = "RNA")

#Identificar genes marcadores por cluster
markers_all <- FindAllMarkers(
  combined,
  only.pos = TRUE,
  min.pct = 0.3,
  logfc.threshold = 0.5
)

#Guardamos resultados
write.csv(
  markers_all,
  file = file.path(path_tables, "LUAD_all_cluster_markers.csv"),
  row.names = FALSE
)

#Top marcadores por cluster
top10_markers <- markers_all %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 10)

write.csv(
  top10_markers,
  file = file.path(path_tables, "LUAD_top10_markers_per_cluster.csv"),
  row.names = FALSE
)

#Visualización de marcadores canónicos
FeaturePlot(
  combined,
  features = c("EPCAM", "KRT19", "COL1A1", "VWF", "PTPRC", "CD3D"),
  reduction = "umap",
  ncol = 3
)
#Guardar figuras
ggsave(
  filename = file.path(path_figures, "canonical_markers_umap.png"),
  width = 10, height = 8
)

#DotPlot
DotPlot(
  combined,
  features = c(
    "EPCAM","KRT19",
    "PTPRC","CD3D",
    "COL1A1","DCN",
    "VWF","PECAM1"
  )
) + RotatedAxis()

ggsave(
  filename = file.path(path_figures, "canonical_markers_dotplot.png"),
  width = 10, height = 8
)

#Crear anotaciones manuales - Nivel 1
celltype_lvl1 <- c(
  "0"  = "Tumor_Epithelial",
  "1"  = "Immune",
  "2"  = "Fibroblast",
  "3"  = "Immune",
  "4"  = "Endothelial",
  "5"  = "Immune",
  "6"  = "Fibroblast",
  "7"  = "Immune",
  "8"  = "Tumor_Epithelial",
  "9"  = "Immune",
  "10" = "Immune",
  "11" = "Endothelial",
  "12" = "Fibroblast",
  "13" = "Immune",
  "14" = "Tumor_Epithelial",
  "15" = "Immune",
  "16" = "Fibroblast",
  "17" = "Immune",
  "18" = "Immune",
  "19" = "Endothelial",
  "20" = "Immune",
  "21" = "Tumor_Epithelial",
  "22" = "Immune"
)

Idents(combined) <- "seurat_clusters"
combined$Cell_Cluster_level1 <- unname(celltype_lvl1[as.character(Idents(combined))])
#Verificamos
table(combined$Cell_Cluster_level1)

#Visualizamos
p_lvl1 <- DimPlot(
  combined,
  group.by = "Cell_Cluster_level1",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) + theme_bw()

ggsave(
  filename = file.path(path_figures, "LUAD_UMAP_celltype_level1.png"),
  plot = p_lvl1,
  width = 10,
  height = 8,
  dpi = 300
)

#Guardamos
saveRDS(
  combined,
  file = file.path(path_processed, "LUAD_integrated_annotated.rds")
)

