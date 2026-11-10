# =============================================================================
# 01_pseudobulk.R -- pseudobulk each raw Seurat file by deposited cell-type label
# In:  raw Seurat files on the shared drive (read only): dir_atlas_raw/GSE226097_*.rds
# Out: data/intermediate/pseudobulk/GSE226097_<organ>_<stage>_<release>_pb.rds (one per file)
#
# Raw RNA counts are summed per label with a sparse indicator matrix, so only one file is in memory
# at a time. No per-individual stratification: the deposited objects have no sample column.
# Skips files whose output exists unless rebuild_pseudobulk <- TRUE in config.R.
# =============================================================================
source(here::here("config.R"))

atlas_files <- list_atlas_files()
if (length(atlas_files) == 0) stop("No GSE226097_*.rds files in ", dir_atlas_raw, " (is the shared drive mounted?)")
message(length(atlas_files), " atlas files")   # 10

output_path_for <- function(file_path) {
  info <- parse_name(file_path)
  file.path(paths$pseudobulk_dir,
            paste0("GSE226097_", info$organ, "_", info$stage, "_", info$release, "_pb.rds"))   # stage always in the name
}

pseudobulk_one <- function(file_path) {
  file_info <- parse_name(file_path)
  loaded <- read_seurat_counts(file_path)
  seurat_object <- loaded$seurat_object
  counts <- loaded$counts
  stopifnot(LABEL_COLUMN %in% colnames(seurat_object@meta.data))

  # Counts must be integer-valued
  sampled_values <- counts@x[seq_len(min(1e5, length(counts@x)))]
  if (any(sampled_values != round(sampled_values))) warning(basename(file_path), ": counts are not integers, check the assay")

  labels <- as.character(seurat_object@meta.data[[LABEL_COLUMN]])
  cells_per_label <- table(labels)

  # Memory-light sum per group: counts %*% sparse indicator matrix.
  # Assumes the cell order of meta.data equals the column order of counts (checked here and in 02_atlas_qc.Rmd).
  stopifnot(identical(rownames(seurat_object@meta.data), colnames(counts)))
  label_factor <- factor(labels)
  indicator <- sparseMatrix(i = seq_along(label_factor), j = as.integer(label_factor), x = 1,
                            dims = c(length(label_factor), nlevels(label_factor)),
                            dimnames = list(colnames(counts), levels(label_factor)))
  pseudobulk_counts <- counts %*% indicator
  colnames(pseudobulk_counts) <- paste(file_info$organ, file_info$stage, levels(label_factor), sep = "|")

  result <- list(
    pb     = pseudobulk_counts,
    ncells = setNames(as.integer(cells_per_label[levels(label_factor)]), colnames(pseudobulk_counts)),
    info   = file_info,
    genes  = rownames(counts),
    labels = sort(unique(labels))
  )
  rm(seurat_object, counts, indicator); gc()
  result
}

for (file_path in atlas_files) {
  output_path <- output_path_for(file_path)
  if (file.exists(output_path) && !rebuild_pseudobulk) {
    message("exists, skipped: ", basename(output_path))
    next
  }
  pseudobulk_result <- pseudobulk_one(file_path)
  save_output(pseudobulk_result, output_path)
  message("Labels in ", basename(file_path), ": ", paste0(pseudobulk_result$labels, collapse = "; "))
}

# Raw labels per file (used to design label_map in config.R):
# GSE226097_flower_250805      Anther; Developing ovule; Epidermal; Gynoecium and developing ovule; Male meiocyte; Pollen; Tapetum; Unknown; Vascular
# GSE226097_rosette_21d_230221 Epidermal; Guard; Meristematic; Stele; Unannotated
# GSE226097_rosette_30d_230221 Epidermal; Guard; Meristematic; Mesophyll; Stele; Unannotated
# GSE226097_seed_0d_230221     Epidermal; Guard; Meristematic; Seed_coat; Stele; Unannotated
# GSE226097_seed_125d_250805   Dividing; Embryo radicle ; Embryo, abaxial leaf primordia; Epidermal; Mesophyll; Mesophyll (seed cotyledons); Phloem; Root stele; Seed coat; Unknown; Vascular
# GSE226097_seedling_12d_230221 Epidermal; Guard; Mesophyll; Stele; Unannotated
# GSE226097_seedling_3d_250805 Dividing; Epidermis; Mesophyll; Phloem; Phloem parenchyma; Trichoblast; Unknown; Vascular
# GSE226097_seedling_6d_230221 Epidermal; Guard; Meristematic; Mesophyll; Stele
# GSE226097_silique_230221     Epidermal; Guard; Mature_silique; Meristematic; Seed_(silique); Stele; Young_silique
# GSE226097_stem_250805        Cambium; Epidermal; Guard; Phloem; Trichome; Unknown; Vascular; Xylem
