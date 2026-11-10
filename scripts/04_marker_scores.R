# =============================================================================
# 04_marker_scores.R -- known-marker (Supplementary Table 1) scores per atlas column, for label validation
# In:  data/intermediate/atlas/atlas_normalized.rds (02), data/external/markers/marker_sets_atlas_labels.csv
# Out: data/intermediate/labels/marker_scores.rds
#   marker_sets             genes per harmonized label (genes assigned to exactly one label)
#   zscores_within_context  log2 expression z-scored across the columns of each gene's own organ|stage
#   marker_scores           columns x sets: mean within-context z over the set's detected genes (>= 3 genes)
#   marker_scores_by_set    sets x columns (transpose)
#   column_context, column_label   metadata of the kept columns, for the permutation tests
#
# Run with suspect_columns_policy <- "include": the checks test the suspect columns themselves.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$atlas_normalized, paths$marker_csv)
if (suspect_columns_policy != "include") warning("Label checks should be run with suspect_columns_policy = \"include\"")

atlas_normalized <- readRDS(paths$atlas_normalized)
column_metadata_kept <- with(atlas_normalized, column_metadata[column_metadata$keep, ])
log2_normalized <- log2(atlas_normalized$normalized_kept + 1)

# Align Table S1 label names with the harmonized atlas labels
align_marker_labels <- function(labels) {
  dplyr::case_when(
    labels == "Young_silique"     ~ "Young silique",
    labels == "Mature_silique"    ~ "Mature silique",
    labels == "Phloem parenchyma" ~ "Phloem",
    labels == "Root stele"        ~ "Stele",
    TRUE ~ labels)
}

raw_marker_table <- read.csv(paths$marker_csv, stringsAsFactors = FALSE)
raw_marker_table <- raw_marker_table[grepl("^AT[1-5CM]G[0-9]{5}$", raw_marker_table$gene), ]   # drops 2 malformed ids
marker_table <- raw_marker_table
marker_table$atlas_label <- align_marker_labels(marker_table$atlas_label)

# Keep only genes assigned to exactly one atlas label.
# NOTE: a gene listed twice under the same merged label is counted as two rows and dropped too
# (see the duplicate-gene QC in 04_label_validation.Rmd before changing this).
labels_per_gene <- table(marker_table$gene)
marker_table <- marker_table[marker_table$gene %in% names(labels_per_gene)[labels_per_gene == 1], ]
marker_sets <- split(marker_table$gene, marker_table$atlas_label)

# z-score each gene across the columns of ITS OWN organ|stage, so organ background is removed
log2_expressed <- log2_normalized[atlas_normalized$gene_expression_filter, ]
zscores_within_context <- log2_expressed
for (column_indices in split(seq_len(ncol(log2_expressed)), column_metadata_kept$context)) {
  context_matrix <- log2_expressed[, column_indices, drop = FALSE]
  gene_sd <- apply(context_matrix, 1, sd)
  gene_sd[gene_sd == 0] <- NA
  zscores_within_context[, column_indices] <- (context_matrix - rowMeans(context_matrix)) / gene_sd
}

# Score = mean within-context z over the set's detected genes (needs >= 3 genes). Rows = columns, cols = sets.
marker_genes_detected <- sapply(marker_sets, function(genes) length(intersect(genes, rownames(zscores_within_context))))
marker_scores <- sapply(marker_sets, function(genes) {
  genes <- intersect(genes, rownames(zscores_within_context))
  if (length(genes) < 3) return(rep(NA_real_, ncol(zscores_within_context)))
  colMeans(zscores_within_context[genes, , drop = FALSE], na.rm = TRUE)
})
rownames(marker_scores) <- colnames(zscores_within_context)
marker_scores_by_set <- t(marker_scores)   # sets x columns
stopifnot(identical(colnames(marker_scores_by_set), colnames(zscores_within_context)))
print(marker_genes_detected)

save_output(list(raw_marker_table = raw_marker_table, marker_sets = marker_sets,
                 marker_genes_detected = marker_genes_detected,
                 zscores_within_context = zscores_within_context,
                 marker_scores = marker_scores, marker_scores_by_set = marker_scores_by_set,
                 column_context = column_metadata_kept$context, column_label = column_metadata_kept$celltype),
            paths$marker_scores)
