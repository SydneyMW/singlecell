# =============================================================================
# 12_combined_tsne.R -- one tSNE of nuclei from all 10 atlas files, for display only
# In:  raw Seurat files on the shared drive (read only): dir_atlas_raw/GSE226097_*.rds
#      data/intermediate/atlas/atlas_normalized.rds (which organ|stage|cell type columns are kept)
#      data/final/stage_a_results.rds (the analysed cell types)
# Out: data/final/combined_tsne.rds  (data.frame: tSNE_1, tSNE_2, cell_type, context, file)
#
# Subsamples up to tsne_nuclei_per_file nuclei per file (kept columns of the analysed cell types only),
# merges raw counts on shared genes, then Seurat log-normalization, 2,000 variable genes, 30 PCs and tSNE.
# No batch integration: organ|stage differences will shape the layout. Not used by any score.
# =============================================================================
source(here::here("config.R"))
suppressPackageStartupMessages({ library(Seurat) })

tsne_nuclei_per_file <- 5000
tsne_seed            <- 1
output_path <- file.path(dir_final, "combined_tsne.rds")
require_inputs(paths$atlas_normalized, paths$stage_a)

atlas_normalized <- readRDS(paths$atlas_normalized)
kept_columns     <- with(atlas_normalized, column_metadata[column_metadata$keep, ])
analysed_types   <- readRDS(paths$stage_a)[[stage_a_policy]]$table$cell_type

atlas_files <- list_atlas_files()
if (length(atlas_files) == 0) stop("No GSE226097_*.rds files in ", dir_atlas_raw)
set.seed(tsne_seed)

subsamples <- lapply(atlas_files, function(file_path) {
  info   <- parse_name(file_path)
  loaded <- read_seurat_counts(file_path)
  labels <- harmonize_label_vector(loaded$seurat_object@meta.data[[LABEL_COLUMN]], label_map)
  kept_here <- kept_columns$celltype[kept_columns$organ == info$organ & kept_columns$stage == info$stage]
  eligible  <- which(labels %in% intersect(kept_here, analysed_types))
  chosen    <- if (length(eligible) > tsne_nuclei_per_file) sort(sample(eligible, tsne_nuclei_per_file)) else eligible
  message(basename(file_path), ": ", length(chosen), " of ", length(eligible), " eligible nuclei")
  out <- list(counts = loaded$counts[, chosen, drop = FALSE],
              meta = data.frame(cell_type = labels[chosen], context = paste(info$organ, info$stage, sep = "|"),
                                file = basename(file_path)))
  rm(loaded); gc()
  out
})

shared_genes <- Reduce(intersect, lapply(subsamples, function(s) rownames(s$counts)))
counts <- do.call(cbind, lapply(subsamples, function(s) s$counts[shared_genes, ]))
meta   <- do.call(rbind, lapply(subsamples, `[[`, "meta"))
colnames(counts) <- rownames(meta) <- make.unique(colnames(counts))
message(ncol(counts), " nuclei, ", length(shared_genes), " shared genes")
rm(subsamples); gc()

combined <- CreateSeuratObject(counts = counts, meta.data = meta)
combined <- NormalizeData(combined, verbose = FALSE)
combined <- FindVariableFeatures(combined, nfeatures = 2000, verbose = FALSE)
combined <- ScaleData(combined, verbose = FALSE)
combined <- RunPCA(combined, npcs = 30, verbose = FALSE, seed.use = tsne_seed)
combined <- RunTSNE(combined, dims = 1:30, seed.use = tsne_seed, check_duplicates = FALSE, num_threads = 8)

tsne <- cbind(as.data.frame(Embeddings(combined, "tsne")), combined@meta.data[, c("cell_type", "context", "file")])
save_output(tsne, output_path)
