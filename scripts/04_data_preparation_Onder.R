# ===============================
# 04_data_preparation_Onder.R
# Preparación del dataset de Onder et al. 2025
# ===============================

# 1. Paquetes necesarios
library(Seurat)
library(dplyr)

# 2. Definir rutas
path_data <- "data/raw/"
path_processed <- "data/processed/"

# 3. Leer archivo .rds
obj_stroma <- readRDS(file.path(path_data, "NSCLC_stroma_total.rds")) 
obj_tils <- readRDS(file.path(path_data, "NSCLC_TILs.rds"))
obj_frcs <- readRDS(file.path(path_data, "NSCLC_CCL19_FRCs_CAFs.rds"))

# 4. Revisar tipo de objeto y metadatos
class(obj_stroma)
colnames(obj_stroma@meta.data)
table(obj_stroma$Disease)

# 5. Filtrar adenocarcinomas (LUAD)
# Importante: usar `subset()` para mantener el objeto Seurat
obj_stroma_luad <- subset(obj_stroma, subset = grepl("adenocarcinoma", Disease, ignore.case = TRUE))
obj_tils_luad   <- subset(obj_tils, subset = grepl("adenocarcinoma", Disease, ignore.case = TRUE))
obj_frcs_luad   <- subset(obj_frcs, subset = grepl("adenocarcinoma", Disease, ignore.case = TRUE))

# 6. Comprobar resultado
table(obj_stroma_luad$Disease)
table(obj_tils_luad$Disease)
table(obj_frcs_luad$Disease)

# 7. Unir los tres objetos LUAD
obj_onder_luad <- merge(
  x = obj_stroma_luad,
  y = list(obj_tils_luad, obj_frcs_luad),
  add.cell.ids = c("Stroma", "TILs", "FRCs"),
  project = "Onder_LUAD"
)

# 8. Revisar el resultado(objeto combinado)
obj_onder_luad
table(obj_onder_luad$Disease)
table(obj_onder_luad$dataset)
table(obj_onder_luad$patient)
table(obj_onder_luad$cell_type)

#9. Estandarizar el nombre
obj_onder_luad$dataset <- "Onder_2025"

# 10. Guardar objeto filtrado
saveRDS(obj_onder_luad, file.path(path_processed, "Onder_LUAD_filtered.rds"))


##########################
#Verificación si tiene la matriz de conteos crudos (counts)
# Verificamos qué ensayos (assays) tiene el objeto
Assays(cd)

# Revisamos qué slots existen dentro del assay principal
DefaultAssay(cd)
slotNames(cd[["RNA"]])

#########################
#Extracción de la matrix cruda y creación de un nuevo objeto
# Extraer solo la matriz de conteos
counts_onder <- GetAssayData(cd, layer = "counts")

# Crear un nuevo objeto Seurat desde cero
cd_new <- CreateSeuratObject(counts = counts_onder)

# Añadir metadatos básicos que se van a conservar
cd_new$Study <- "EMTAB13710"
cd_new$Subtype <- "adenocarcinoma"
cd_new$Patient <- cd@meta.data$patient

#Guardamos
saveRDS(cd_new, file.path(path_processed,"Onder_LUAD_clean.rds"))
