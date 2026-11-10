# =============================================================================
# 02_harmonize_normalize.R -- harmonize labels, unify genes, combine, normalize, filter, pool
# In:  data/intermediate/pseudobulk/*_pb.rds (01), Araport11 GTF
# Out: data/intermediate/atlas/atlas_pseudobulk_all_{union,intersect}.rds  raw counts, ncells, libsize per column
#      data/intermediate/atlas/gene_annotation.rds   gene_length (merged exon bp) + gene_table (coordinates)
#      data/intermediate/atlas/atlas_normalized.rds  column_metadata, CPM/TPM, kept + pooled matrices, gene filters
#
# Order: normalize all columns, then filter (>= minimum_cells_per_column nuclei, not Unannotated, and the
# suspect-column policy), then pool by cell type (unweighted mean of columns).
# The combined atlas is rebuilt only if missing or rebuild_atlas <- TRUE.
# =============================================================================
source(here::here("config.R"))

pseudobulk_files <- list.files(paths$pseudobulk_dir, pattern = "_pb\\.rds$", full.names = TRUE)
if (length(pseudobulk_files) == 0) stop("No *_pb.rds files in ", paths$pseudobulk_dir, "; run scripts/01_pseudobulk.R")
require_inputs(paths$gtf)

# ---- 1. Harmonize labels, unify genes, combine (raw counts) ----------------------------
harmonize_labels <- function(pseudobulk_result, label_map) {
  pseudobulk_counts <- pseudobulk_result$pb
  name_parts <- strsplit(colnames(pseudobulk_counts), "|", fixed = TRUE)        # organ | stage | celltype
  prefix   <- vapply(name_parts, function(p) paste(p[1:2], collapse = "|"), "")
  celltype <- harmonize_label_vector(vapply(name_parts, function(p) paste(p[-(1:2)], collapse = "|"), ""), label_map)

  new_names <- paste(prefix, celltype, sep = "|")
  new_group <- factor(new_names, levels = unique(new_names))

  # Sum counts and cell numbers for columns that now share a name
  indicator <- sparseMatrix(i = seq_along(new_group), j = as.integer(new_group), x = 1,
                            dims = c(length(new_group), nlevels(new_group)),
                            dimnames = list(colnames(pseudobulk_counts), levels(new_group)))
  old_cell_counts <- pseudobulk_result$ncells[colnames(pseudobulk_counts)]

  pseudobulk_result$pb     <- pseudobulk_counts %*% indicator
  pseudobulk_result$ncells <- setNames(as.integer(tapply(old_cell_counts, new_group, sum)), levels(new_group))
  pseudobulk_result$labels <- sort(unique(celltype))
  pseudobulk_result
}

combine_atlas <- function(pseudobulk_list) {
  combined_counts <- do.call(cbind, unname(lapply(pseudobulk_list, `[[`, "pb")))
  cell_counts     <- unlist(unname(lapply(pseudobulk_list, `[[`, "ncells")))
  library_sizes   <- unlist(unname(lapply(pseudobulk_list, `[[`, "libsize")))
  stopifnot(identical(names(cell_counts),   colnames(combined_counts)),
            identical(names(library_sizes), colnames(combined_counts)),
            !anyDuplicated(colnames(combined_counts)))
  list(pb = combined_counts, ncells = cell_counts, libsize = library_sizes)
}

if (rebuild_atlas || !file.exists(paths$atlas_union) || !file.exists(paths$atlas_intersect)) {
  pseudobulk_results <- lapply(pseudobulk_files, readRDS)
  print(sort(unique(unlist(lapply(pseudobulk_results, `[[`, "labels")))))   # raw labels, to design the map

  pseudobulk_harmonized <- lapply(pseudobulk_results, harmonize_labels, label_map = label_map)
  names(pseudobulk_harmonized) <- sub("_pb\\.rds$", "", basename(pseudobulk_files))
  print(sort(unique(unlist(lapply(pseudobulk_harmonized, `[[`, "labels")))))   # recheck labels

  # Gene sets differ across files: intersection (shared by all) and union (zero-filled)
  gene_sets <- lapply(pseudobulk_harmonized, `[[`, "genes")
  shared_genes <- Reduce(intersect, gene_sets)
  all_genes    <- Reduce(union, gene_sets)
  message(length(shared_genes), " shared genes, ", length(all_genes), " genes in any file")   # 17,942 / 27,522

  pseudobulk_intersect <- lapply(pseudobulk_harmonized, function(pseudobulk_result) {
    stopifnot(all(shared_genes %in% rownames(pseudobulk_result$pb)))
    pseudobulk_result$pb    <- pseudobulk_result$pb[shared_genes, , drop = FALSE]
    pseudobulk_result$genes <- shared_genes
    pseudobulk_result$libsize <- Matrix::colSums(pseudobulk_result$pb)
    pseudobulk_result
  })

  pseudobulk_union <- lapply(pseudobulk_harmonized, function(pseudobulk_result) {
    file_genes <- rownames(pseudobulk_result$pb)
    stopifnot(!anyDuplicated(file_genes))                 # duplicated ids would be summed below
    # all_genes x file_genes selector: row i has a 1 where all_genes[i] is this file's gene j
    selector <- sparseMatrix(i = match(file_genes, all_genes), j = seq_along(file_genes), x = 1,
                             dims = c(length(all_genes), length(file_genes)))
    full_counts <- selector %*% pseudobulk_result$pb      # genes absent from this file become all-zero rows
    rownames(full_counts) <- all_genes
    colnames(full_counts) <- colnames(pseudobulk_result$pb)
    pseudobulk_result$pb    <- full_counts
    pseudobulk_result$genes <- all_genes
    pseudobulk_result$libsize <- Matrix::colSums(full_counts)   # library size before any gene subsetting
    pseudobulk_result
  })

  save_output(combine_atlas(pseudobulk_intersect), paths$atlas_intersect)
  save_output(combine_atlas(pseudobulk_union),     paths$atlas_union)
}

# ---- 2. Column metadata and the single column filter ------------------------------------
atlas <- readRDS(switch(atlas_choice, union = paths$atlas_union, intersect = paths$atlas_intersect))
pseudobulk_counts <- atlas$pb

column_metadata <- data.frame(
  column_name  = colnames(pseudobulk_counts),
  organ        = sub("\\|.*", "", colnames(pseudobulk_counts)),
  stage        = sub("^[^|]*\\|([^|]*)\\|.*", "\\1", colnames(pseudobulk_counts)),
  celltype     = sub("^[^|]*\\|[^|]*\\|", "", colnames(pseudobulk_counts)),
  n_cells      = atlas$ncells[colnames(pseudobulk_counts)],
  library_size = atlas$libsize[colnames(pseudobulk_counts)],
  row.names    = NULL
)
column_metadata$context <- paste(column_metadata$organ, column_metadata$stage, sep = "|")   # organ|stage

# Release per context, from the pseudobulk file names (each organ|stage is exactly one file)
file_info <- lapply(pseudobulk_files, parse_name)
release_by_context <- setNames(vapply(file_info, `[[`, "", "release"),
                               vapply(file_info, function(i) paste(i$organ, i$stage, sep = "|"), ""))
column_metadata$release <- unname(release_by_context[column_metadata$context])

missing_suspects <- setdiff(suspect_column_names, column_metadata$column_name)
if (length(missing_suspects) > 0) stop("suspect_column_names not in the atlas: ", paste(missing_suspects, collapse = ", "))
column_metadata$is_suspect <- column_metadata$column_name %in% suspect_column_names
column_metadata$base_keep  <- column_metadata$celltype != "Unannotated" & column_metadata$n_cells >= minimum_cells_per_column
column_metadata$keep       <- column_metadata$base_keep & !(suspect_columns_policy == "exclude" & column_metadata$is_suspect)
print(table(base_keep = column_metadata$base_keep, suspect = column_metadata$is_suspect))
column_metadata_kept <- column_metadata[column_metadata$keep, ]

# ---- 3. CPM and TPM (all columns) --------------------------------------------------
counts_per_million <- t(t(as.matrix(pseudobulk_counts)) / atlas$libsize[colnames(pseudobulk_counts)]) * 1e6
stopifnot(all(abs(colSums(counts_per_million) - 1e6) < 1e-3))

# Gene length = merged exon length per gene (Araport11 GTF; the GFF3 version failed to open)
suppressPackageStartupMessages({ library(GenomicFeatures); library(txdbmaker) })
gene_annotation_db <- suppressWarnings(suppressMessages(makeTxDbFromGFF(paths$gtf, format = "gtf")))
gene_length <- sum(width(reduce(exonsBy(gene_annotation_db, by = "gene"))))    # named by gene id
stopifnot(all(rownames(pseudobulk_counts) %in% names(gene_length)))

# Gene coordinates (used by stage 07 for the SNP-to-gene join)
gene_table <- as.data.table(as.data.frame(GenomicFeatures::genes(gene_annotation_db)))
gene_table <- gene_table[, .(gene_id, chromosome = sub("^[Cc]hr", "", as.character(seqnames)),
                             gene_start = as.integer(start), gene_end = as.integer(end))]
gene_table <- gene_table[chromosome %in% as.character(1:5)]
save_output(list(gene_length = gene_length, gene_table = gene_table), paths$gene_annotation)

transcripts_per_million <- counts_to_tpm(pseudobulk_counts, gene_length)
stopifnot(identical(colnames(transcripts_per_million), column_metadata$column_name))

# ---- 4. Filter columns and pool by cell type ----------------------------------------------
cpm_kept <- counts_per_million[, column_metadata$keep]
tpm_kept <- transcripts_per_million[, column_metadata$keep]
stopifnot(identical(colnames(tpm_kept), column_metadata_kept$column_name))
cpm_pooled <- pool_columns_by_group(cpm_kept, column_metadata_kept$celltype)   # genes x cell types
tpm_pooled <- pool_columns_by_group(tpm_kept, column_metadata_kept$celltype)

normalized_kept   <- switch(normalization, tpm = tpm_kept,   cpm = cpm_kept)     # per organ|stage|celltype column
normalized_pooled <- switch(normalization, tpm = tpm_pooled, cpm = cpm_pooled)   # per cell type

# ---- 5. Gene expression filters (on the kept, normalized columns) --------------------------
# A filter requiring expression in 2+ columns removes cell-type-specific genes, so 1+ columns is the default.
gene_filters <- data.frame(
  expressed_in_one_or_more_columns = rowSums(normalized_kept >= 1)   >= 1,
  expressed_in_two_or_more_columns = rowSums(normalized_kept >= 1)   >= 2,
  low_threshold_one_or_more        = rowSums(normalized_kept >= 0.1) >= 1,
  low_threshold_two_or_more        = rowSums(normalized_kept >= 0.1) >= 2,
  row.names = rownames(normalized_kept)
)
print(colSums(gene_filters))
gene_expression_filter <- gene_filters$expressed_in_one_or_more_columns
names(gene_expression_filter) <- rownames(gene_filters)

save_output(list(
  settings = list(atlas_choice = atlas_choice, normalization = normalization,
                  suspect_columns_policy = suspect_columns_policy, minimum_cells_per_column = minimum_cells_per_column),
  column_metadata        = column_metadata,          # all columns, with is_suspect / base_keep / keep flags
  cpm                    = counts_per_million,        # all columns
  tpm                    = transcripts_per_million,   # all columns
  cpm_pooled             = cpm_pooled,
  tpm_pooled             = tpm_pooled,
  normalized_kept        = normalized_kept,
  normalized_pooled      = normalized_pooled,
  gene_filters           = gene_filters,
  gene_expression_filter = gene_expression_filter
), paths$atlas_normalized)
