# ===============================
# 02_data_preparation.R
# Preparación y filtrado del dataset base desde counts (paper Prazanowska)
# ===============================

# Paquetes necesarios
library(Seurat)
library(dplyr)

### Paso 1: Crear objeto Seurat desde raw counts

## 1. Definir rutas
path_raw <- "data/raw/"
path_processed <- "data/processed/"
path_metadata <- "data/raw/metadata.csv"
ref_counts_file <- file.path(path_raw, "RNA_rawcounts_matrix.rds")
output_file <- file.path(path_processed, "LUAD_rawcounts_filtered.rds")

# 2. Cargar counts
raw_counts <- readRDS(ref_counts_file)

# 3. Crear objeto Seurat
ref <- CreateSeuratObject(counts = raw_counts)
DefaultAssay(ref) <- "RNA"

# 3. Cargar metadata

metadata <- read.csv(path_metadata, row.names = 1)  # asegurarse que la primera columna sea IDs de células
head(metadata)

# 4. Agregar metadata al objeto Seurat

ref <- AddMetaData(ref, metadata = metadata)

# 5. Filtrar solo células adenocarcinoma (LUAD)
luad_cells <- rownames(metadata)[metadata$Subtype == "adenocarcinoma"]
luad_obj <- subset(ref, cells = luad_cells)

# 6. Guardar objeto filtrado

saveRDS(luad_obj, output_file)






