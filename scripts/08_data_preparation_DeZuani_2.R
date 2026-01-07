# ===============================
# 08_data_preparation_DeZuani.R
# Preparación del dataset de DeZuani et al. 2024
# ===============================
#En el script anterior solo se procesaron 8 muestras por ello, 
#se decide trabajar una por una y no de corrido.
#Nota: Al final el merge quedo en dos bloques, cada uno con 7 muestras.

library(Seurat)
library(dplyr)

#Se procesará las 6 muestras faltantes de manera individual
#Ejemplo con la muestra P5_T1

counts <- Read10X("data/raw/E-MTAB-13526/P5_T1", gene.column = 2)
obj <- CreateSeuratObject(counts, project = "P5_T1")
obj$dataset <- "DeZuani_2024"
obj$sample <- "P5_T1"

# Guardar individualmente en D
saveRDS(obj, "data/processed/DeZuani_P5_T1.rds", compress = "xz")

rm(obj)
gc()

###Unimos las muestras###
#########################
# Listar todos los archivos RDS de DeZuani
rds_files <- list.files("data/processed/", pattern = "DeZuani_.*\\.rds$", full.names = TRUE)

# ---- BLOQUE 1 ----
block1_files <- rds_files[1:7]
block1_list <- lapply(block1_files, readRDS)
block1 <- merge(x = block1_list[[1]], y = block1_list[-1])
block1$dataset <- "DeZuani_2024"
saveRDS(block1, "data/processed/DeZuani_block1.rds", compress = "xz")

rm(block1_list, block1_files, block1)
gc()

# ---- BLOQUE 2 ----
block2_files <- rds_files[8:14]
block2_list <- lapply(block2_files, readRDS)
block2 <- merge(x = block2_list[[1]], y = block2_list[-1])
block2$dataset <- "DeZuani_2024"
saveRDS(block2, "data/processed/DeZuani_block2.rds", compress = "xz")

rm(block2_list, block2_files, block2)
gc()

# Unimos los bloques (No se pudo ejecutar)

block1 <- readRDS("data/processed/DeZuani_block1.rds")
block2 <- readRDS("data/processed/DeZuani_block2.rds")

dezuani_all <- merge(block1, y = block2)

saveRDS(dezuani_all, "data/processed/DeZuani_all.rds", compress = "gzip")

rm(block1, block2, dezuani_all)
gc()
