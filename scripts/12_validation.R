# ======================================================
# 12. Validación del atlas LUAD
# ======================================================

library(Seurat)
library(ggplot2)
library(dplyr)
library(stringr)

path_processed <- "data/processed/"
path_figures <- "results/figures/validation/"
path_tables <- "results/tables/validation/"

# Archivos de entrada
ref_file <- file.path(path_processed, "LUAD_integrated_annotated_level2.rds")
val_file <- file.path(path_processed, "DeZuani_block1_final.rds")

# Carga de objetos
reference <- readRDS(ref_file)
validation <- readRDS(val_file)

#Recalcular el UMAP del ATLAS
reference <- RunUMAP(
  reference,
  reduction = "pca",
  dims = 1:30,
  return.model = TRUE   
)

saveRDS(
  reference,
  "data/processed/LUAD_integrated_annotated_level2_umap_model.rds"
)

# Assay activo
DefaultAssay(reference) <- "RNA"
DefaultAssay(validation) <- "RNA"

# Unión de capas (Seurat v5)
reference <- JoinLayers(reference, assay = "RNA")
validation <- JoinLayers(validation, assay = "RNA")

# Verificación de anotaciones disponibles en la referencia
table(reference$Cell_Cluster_level1)
table(reference$Cell_Cluster_level2)

#Identificación de anclajes de transferencia
anchors <- FindTransferAnchors(
  reference = reference,
  query = validation,
  normalization.method = "LogNormalize",
  dims = 1:30,
  reference.assay = "RNA",
  query.assay = "RNA",
  reference.reduction = "pca"
)


#Transferencia de anotaciones de nivel 1 y nivel 2
validation <- MapQuery(
  anchorset = anchors,
  query = validation,
  reference = reference,
  refdata = list(
    Cell_Cluster_level1 = "Cell_Cluster_level1",
    Cell_Cluster_level2 = "Cell_Cluster_level2"
  ),
  reference.reduction = "pca",
  reduction.model = "umap"
)

#Evaluación visual de la transferencia
#UMAP por anotación predicha (nivel 2)
p_umap_lvl2 <- DimPlot(
  validation,
  reduction = "ref.umap",
  group.by = "predicted.Cell_Cluster_level2",
  label = TRUE,
  repel = TRUE
) + theme_bw()

ggsave(
  filename = file.path(path_figures, "validation_umap_predicted_level2.png"),
  plot = p_umap_lvl2,
  width = 10,
  height = 8
)

#Evaluación de scores de predicción
# Distribución de scores nivel 2
p_scores_lvl2 <- VlnPlot(
  validation,
  features = "predicted.Cell_Cluster_level2.score",
  group.by = "predicted.Cell_Cluster_level2",
  pt.size = 0
) + theme_bw() + RotatedAxis()

ggsave(
  filename = file.path(path_figures, "validation_prediction_scores_level2.png"),
  plot = p_scores_lvl2,
  width = 10,
  height = 8
)


#Filtrado por confianza de anotación
validation_highconf <- subset(
  validation,
  subset =
    predicted.Cell_Cluster_level1.score > 0.5 &
    predicted.Cell_Cluster_level2.score > 0.5
)

# Resumen de células retenidas
nrow(validation@meta.data)
nrow(validation_highconf@meta.data)

#Verificación biológica mediante marcadores canónicos
#se puede ajustar
# Verificación biológica mediante marcadores canónicos
p_markers_validation <- FeaturePlot(
  validation_highconf,
  reduction = "ref.umap",
  features = c(
    "EPCAM", "KRT19",      # Epiteliales
    "PTPRC", "CD3D",      # Inmunes
    "COL1A1", "DCN",      # Fibroblastos
    "PECAM1", "VWF"       # Endoteliales
  ),
  ncol = 4
)

ggsave(
  filename = file.path(
    path_figures,
    "validation_featureplot_canonical_markers_level2.png"
  ),
  plot = p_markers_validation,
  width = 12,
  height = 10
)

# DotPlot de marcadores canónicos por subtipo celular (nivel 2)
p_dot_validation <- DotPlot(
  validation_highconf,
  features = c(
    "EPCAM", "KRT19",      # Epiteliales
    "PTPRC", "CD3D",      # Inmunes
    "COL1A1", "DCN",      # Fibroblastos
    "PECAM1", "VWF"       # Endoteliales
  ),
  group.by = "predicted.Cell_Cluster_level2"
) + 
  RotatedAxis() + 
  theme_bw()

ggsave(
  filename = file.path(
    path_figures,
    "validation_dotplot_canonical_markers_level2.png"
  ),
  plot = p_dot_validation,
  width = 12,
  height = 6
)


#Tablas de resumen y concordancia
# Conteo por subtipo nivel 2
table_lvl2 <- as.data.frame(
  table(validation_highconf$predicted.Cell_Cluster_level2)
)
colnames(table_lvl2) <- c("Cell_Cluster_level2", "Cell_count")

write.csv(
  table_lvl2,
  file = file.path(path_tables, "validation_celltype_counts_level2.csv"),
  row.names = FALSE
)


#Guardado del objeto validado
saveRDS(
  validation_highconf,
  file = file.path(path_processed, "DeZuani_validated_level2_highconf.rds")
)

saveRDS(
  validation,
  file = file.path(path_processed, "DeZuani_validated_level2_full.rds")
)
