# ===============================
# 01_setup.R
# Preparación de carpetas
# ===============================

# Lista de carpetas a crear
carpetas <- c(
  "data/raw",
  "data/processed",
  "scripts",
  "results/figures/prazanowska",
  "results/figures/Onder",
  "results/figures/DeZuani",
  "results/figures/integration",
  "results/figures/annotation_nivel1",
  "results/figures/annotation_nivel2",
  "results/figures/validation",
  "results/tables/annotation_nivel1",
  "results/tables/annotation_nivel1",
  "results/tables/validation"
)

# Crear carpetas (si no existen)
for (carpeta in carpetas) {
  if (!dir.exists(carpeta)) {
    dir.create(carpeta, recursive = TRUE)
    cat("Carpeta creada:", carpeta, "\n")
  } else {
    cat("Carpeta ya existe:", carpeta, "\n")
  }
}

