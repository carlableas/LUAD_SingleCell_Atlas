# ===============================
# 07_data_preparation_DeZuani.R
# Preparación del dataset de DeZuani et al. 2024
# ===============================
# Paquetes necesarios
library(Seurat)
library(dplyr)

## 1. Definir rutas
path_data <- "data/raw/E-MTAB-13526/"
path_processed <- "data/processed/"

# 2. Listar carpetas de muestras
sample_dirs <- list.dirs(path_data, full.names = TRUE, recursive = FALSE)

# 3. Inicializar objeto final
DeZuani_LUAD <- NULL

# 4. Procesar muestras una por una
for (dir in sample_dirs) {
  sample_name <- basename(dir)
  message("Procesando muestra: ", sample_name)
  
  counts <- Read10X(data.dir = dir, gene.column = 2)
  obj <- CreateSeuratObject(counts = counts, project = sample_name)
  obj$dataset <- "DeZuani_2024"
  obj$sample <- sample_name
  
  # Guardar cada muestra por separado (opcional para seguridad)
  saveRDS(obj,
          file.path(path_processed, paste0("DeZuani_", sample_name, ".rds")),
          compress = "xz")
  
  # Unir progresivamente
  if (is.null(DeZuani_LUAD)) {
    DeZuani_LUAD <- obj
  } else {
    DeZuani_LUAD <- merge(DeZuani_LUAD, obj)
  }
  
  # Liberar memoria del objeto temporal
  rm(obj)
  gc()
}

# 5. Revisar resultado
DeZuani_LUAD
table(DeZuani_LUAD$sample)

# 6. Guardar objeto final completo
saveRDS(DeZuani_LUAD,
        file.path(path_processed, "DeZuani_LUAD_raw.rds"),
        compress = "xz")
