# ======================================================
# 11. Anotación celular a nivel 2 del atlas LUAD
# ======================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(stringr)

path_processed <- "data/processed/"
path_figures <- "results/figures/annotation_nivel2/"
path_tables <- "results/tables/annotation_nivel2/"

# Archivos de entrada
ref_file <- file.path(path_processed, "LUAD_integrated_annotated.rds")

#Cargamos objeto anotado
combined <- readRDS(ref_file)

# inicializar una sola vez
combined$Cell_Cluster_level2 <- NA


# Verificación
table(combined$Cell_Cluster_level1)

###################################
##Subsetting por nivel 1 - Inmune##
immune <- subset(combined,subset = Cell_Cluster_level1 == "Immune")
immune

#Preparamos marcadores en RNA
Idents(immune) <- "seurat_clusters"
DefaultAssay(immune) <- "RNA"
immune <- JoinLayers(immune, assay = "RNA")

#Marcadores para subclustering inmune
markers_immune <- FindAllMarkers(
  immune,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  markers_immune,
  file = file.path(path_tables, "immune_level2_markers.csv"),
  row.names = FALSE
)

#Visualizar marcadores canónicos
FeaturePlot(
  immune,
  features = c(
    "CD3D", "CD3E",     # T cells
    "MS4A1", "CD79A",   # B cells
    "LYZ", "LGALS3",   # Myeloid
    "NKG7", "GNLY"     # NK
  ),
  reduction = "umap",
  ncol = 4
)
ggsave(
  filename = file.path(path_figures, "canonical_markers_immune_umap.png"),
  width = 10, height = 8
)

DotPlot(
  immune,
  features = c(
    "CD3D", "CD3E",
    "MS4A1", "CD79A",
    "LYZ", "LGALS3",
    "NKG7", "GNLY"
  )
) + RotatedAxis()

ggsave(
  filename = file.path(path_figures, "canonical_markers_immune_dotplot.png"),
  width = 10, height = 8
)

#Vemos cluster disponibles
levels(Idents(immune))

#Anotación nivel 2 - Inmune
celltype_immune_lvl2 <- c(
  "1"  = "T_cells",
  "3"  = "B_cells",
  "5"  = "T_cells",
  "7"  = "T_cells",
  "9"  = "B_cells",
  "10" = "NK_cells",
  "13" = "Myeloid",
  "15" = "T_cells",
  "17" = "T_cells",
  "18" = "NK_cells",
  "20" = "Myeloid",
  "22" = "Myeloid"
)

immune$Cell_Cluster_level2 <- unname(
  celltype_immune_lvl2[as.character(Idents(immune))]
)

table(immune$Cell_Cluster_level2)

#Integramos en el objeto completo
combined$Cell_Cluster_level2[colnames(immune)] <- immune$Cell_Cluster_level2

#UMAP final nivel 2
DimPlot(
  combined,
  group.by = "Cell_Cluster_level2",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) + theme_bw()


ggsave(
  filename = file.path(path_figures, "Cell_Cluster_level2_immume.png"),
  width = 10, height = 8
)


#######################################
##Subsetting por nivel 1 - Fibroblast##
fibro <- subset(combined,subset = Cell_Cluster_level1 == "Fibroblast")
fibro

#Preparamos marcadores en RNA
Idents(fibro) <- "seurat_clusters"
DefaultAssay(fibro) <- "RNA"
fibro <- JoinLayers(fibro, assay = "RNA")

#Marcadores para subclustering fibro
markers_fibro <- FindAllMarkers(
  fibro,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  markers_fibro,
  file = file.path(path_tables, "fibro_level2_markers.csv"),
  row.names = FALSE
)

#Visualizar marcadores canónicos
FeaturePlot(
  fibro,
  features = c(
    "COL1A1", "COL1A2",
    "DCN", "LUM",
    "ACTA2", "TAGLN"   # CAF / myofibroblast
  ),
  reduction = "umap",
  ncol = 4
)
ggsave(
  filename = file.path(path_figures, "canonical_markers_fibro_umap.png"),
  width = 10, height = 8
)

DotPlot(
  fibro,
  features = c(
    "COL1A1", "COL1A2",
    "DCN", "LUM",
    "ACTA2", "TAGLN"   # CAF / myofibroblast
  )
) + RotatedAxis()

ggsave(
  filename = file.path(path_figures, "canonical_markers_fibro_dotplot.png"),
  width = 10, height = 8
)

#Vemos cluster disponibles
levels(Idents(fibro))

#Anotación nivel 2 - fibro
celltype_fibro_lvl2 <- c(
  "2"  = "Fibroblast",
  "6"  = "Myofibroblast",
  "12" = "Fibroblast",
  "16" = "Myofibroblast"
)

fibro$Cell_Cluster_level2 <- unname(
  celltype_fibro_lvl2[as.character(Idents(fibro))]
)

table(fibro$Cell_Cluster_level2)

#Integramos en el objeto completo
combined$Cell_Cluster_level2[colnames(fibro)] <- fibro$Cell_Cluster_level2

#UMAP final nivel 2
DimPlot(
  combined,
  group.by = "Cell_Cluster_level2",
  label = TRUE,
  repel = TRUE
) + theme_bw()

ggsave(
  filename = file.path(path_figures, "Cell_Cluster_level2_fibro.png"),
  width = 10, height = 8
)

########################################
##Subsetting por nivel 1 - Endothelial##
endo <- subset(combined,subset = Cell_Cluster_level1 == "Endothelial")
endo

#Preparamos marcadores en RNA
Idents(endo) <- "seurat_clusters"
DefaultAssay(endo) <- "RNA"
endo <- JoinLayers(endo, assay = "RNA")

#Marcadores para subclustering fibro
markers_endo <- FindAllMarkers(
  endo,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  markers_endo,
  file = file.path(path_tables, "endo_level2_markers.csv"),
  row.names = FALSE
)

#Visualizar marcadores canónicos
FeaturePlot(
  endo,
  features = c(
    "PECAM1", "VWF",
    "KDR", "ESAM",
    "EMCN"
  ),
  reduction = "umap",
  ncol = 4
)
ggsave(
  filename = file.path(path_figures, "canonical_markers_endo_umap.png"),
  width = 10, height = 8
)

DotPlot(
  endo,
  features = c(
    "PECAM1", "VWF",
    "KDR", "ESAM",
    "EMCN"
  )
) + RotatedAxis()

ggsave(
  filename = file.path(path_figures, "canonical_markers_endo_dotplot.png"),
  width = 10, height = 8
)

#Vemos cluster disponibles
levels(Idents(endo))

#Anotación nivel 2 - endo
celltype_endo_lvl2 <- c(
  "4"  = "Endothelial_capillary",
  "11" = "Endothelial_vascular",
  "19" = "Endothelial_vascular"
)

endo$Cell_Cluster_level2 <- unname(
  celltype_endo_lvl2[as.character(Idents(endo))]
)

table(endo$Cell_Cluster_level2)

#Integramos en el objeto completo
combined$Cell_Cluster_level2[colnames(endo)] <- endo$Cell_Cluster_level2

#UMAP final nivel 2
DimPlot(
  combined,
  group.by = "Cell_Cluster_level2",
  label = TRUE,
  repel = TRUE
) + theme_bw()

ggsave(
  filename = file.path(path_figures, "Cell_Cluster_level2_endo.png"),
  width = 10, height = 8
)


########################################
##Subsetting por nivel 1 - Tumor_Epithelial##
tumor <- subset(combined,subset = Cell_Cluster_level1 == "Tumor_Epithelial")
tumor

#Preparamos marcadores en RNA
Idents(tumor) <- "seurat_clusters"
DefaultAssay(tumor) <- "RNA"
tumor <- JoinLayers(tumor, assay = "RNA")

#Marcadores para subclustering tumor
markers_tumor <- FindAllMarkers(
  tumor,
  only.pos = TRUE,
  min.pct = 0.25,
  logfc.threshold = 0.25
)

write.csv(
  markers_tumor,
  file = file.path(path_tables, "tumor_level2_markers.csv"),
  row.names = FALSE
)

#Visualizar marcadores canónicos
FeaturePlot(
  tumor,
  features = c(
    "EPCAM", "KRT19", "KRT8", "KRT18",
    "MKI67", "TOP2A",        # proliferación
    "SOX2", "TP63",
    "CXCL8", "CXCL1"
  ),
  reduction = "umap",
  ncol = 4
)
ggsave(
  filename = file.path(path_figures, "canonical_markers_tumor_umap.png"),
  width = 10, height = 8
)

DotPlot(
  tumor,
  features = c(
    "EPCAM", "KRT19", "KRT8", "KRT18",
    "MKI67", "TOP2A",        # proliferación
    "SOX2", "TP63",
    "CXCL8", "CXCL1"
  )
) + RotatedAxis()

ggsave(
  filename = file.path(path_figures, "canonical_markers_tumor_dotplot.png"),
  width = 10, height = 8
)

#Vemos cluster disponibles
levels(Idents(tumor))

#Anotación nivel 2 - tumor
celltype_tumor_lvl2 <- c(
  "0"  = "Tumor_Epithelial",
  "8"  = "Tumor_Epithelial",
  "14" = "Tumor_Basal_like",
  "21" = "Tumor_Inflammatory"
)

tumor$Cell_Cluster_level2 <- unname(
  celltype_tumor_lvl2[as.character(Idents(tumor))]
)

table(tumor$Cell_Cluster_level2)

#Integramos en el objeto completo
combined$Cell_Cluster_level2[colnames(tumor)] <- tumor$Cell_Cluster_level2

#UMAP final nivel 2
DimPlot(
  combined,
  group.by = "Cell_Cluster_level2",
  label = TRUE,
  repel = TRUE
) + theme_bw()

ggsave(
  filename = file.path(path_figures, "Cell_Cluster_level2_tumor.png"),
  width = 10, height = 8
)

#Verificación final
table(combined$Cell_Cluster_level2, combined$Cell_Cluster_level1)

#UMAP FINAL DEL ATLAS
p_final <- DimPlot(
  combined,
  group.by = "Cell_Cluster_level2",
  label = TRUE,
  repel = TRUE,
  raster = FALSE
) + theme_bw()

ggsave(
  file.path(path_figures, "LUAD_UMAP_celltype_level2_final.png"),
  p_final,
  width = 10,
  height = 8,
  dpi = 300
)

#Tabla resumen final
cell_counts <- combined@meta.data %>%
  count(Cell_Cluster_level1, Cell_Cluster_level2)

write.csv(
  cell_counts,
  file = file.path(path_tables, "LUAD_celltype_level2_counts.csv"),
  row.names = FALSE
)

#Guardamos objeto final
saveRDS(
  combined,
  file = file.path(path_processed, "LUAD_integrated_annotated_level2.rds")
)
