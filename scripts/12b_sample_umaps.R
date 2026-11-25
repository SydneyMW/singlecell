# =============================================================================
# 12b_sample_umaps.R -- collect the authors' stored UMAP of each atlas file, for display only
# In:  raw Seurat files on the shared drive (read only): dir_atlas_raw/GSE226097_*.rds
#      data/intermediate/atlas/atlas_normalized.rds (which organ|stage|cell type columns are kept)
# Out: data/final/sample_umaps.rds  (data.frame: UMAP_1, UMAP_2, raw_label, cell_type, analysed, context, file)
#
# Every nucleus is kept, with the deposited UMAP coordinates (fitted per file by the authors).
# cell_type is the harmonized label; analysed = TRUE if its organ|stage|cell type column is kept
# in the analysis (>= 50 nuclei, not Unannotated, suspect-column policy). Not used by any score.
# =============================================================================
source(here::here("config.R"))
suppressPackageStartupMessages({ library(Seurat) })

output_path <- file.path(dir_final, "sample_umaps.rds")
require_inputs(paths$atlas_normalized)
atlas_normalized <- readRDS(paths$atlas_normalized)
kept_columns     <- with(atlas_normalized, column_metadata[column_metadata$keep, ])

atlas_files <- list_atlas_files()
if (length(atlas_files) == 0) stop("No GSE226097_*.rds files in ", dir_atlas_raw)

umaps <- lapply(atlas_files, function(file_path) {
  info <- parse_name(file_path)
  seurat_object <- readRDS(file_path)
  stopifnot("umap" %in% Reductions(seurat_object))
  coordinates <- Embeddings(seurat_object, "umap")
  raw_label   <- trimws(as.character(seurat_object@meta.data[rownames(coordinates), LABEL_COLUMN]))
  cell_type   <- harmonize_label_vector(raw_label, label_map)
  kept_here   <- kept_columns$celltype[kept_columns$organ == info$organ & kept_columns$stage == info$stage]
  out <- data.frame(UMAP_1 = coordinates[, 1], UMAP_2 = coordinates[, 2], raw_label = raw_label, cell_type = cell_type,
                    analysed = cell_type %in% kept_here, context = paste(info$organ, info$stage, sep = "|"),
                    file = basename(file_path), row.names = NULL)
  message(basename(file_path), ": ", nrow(out), " nuclei, ", sum(out$analysed), " in analysed columns")
  rm(seurat_object); gc()
  out
})
save_output(do.call(rbind, umaps), output_path)
