# =============================================================================
# 06_celltype_weights.R -- cell-type profiles, tau and gene weights for every policy x pooling variant
# In:  data/intermediate/atlas/atlas_normalized.rds, atlas_pseudobulk_all_<atlas_choice>.rds, gene_annotation.rds (02)
# Out: data/intermediate/weights/weight_variants.rds   list of 4 variants (include/exclude x mean_tpm/summed_counts)
#      data/intermediate/weights/celltype_weights_<policy>_<pooling>_<weight>.rds   the selected variant
#
# Each variant: policy, pooling, columns, profile (genes x cell types, TPM), tau, weights, gene_ok, top_celltype.
# W_gc = tau_g * x_gc / sum_c' x_gc'  (share x tau; sum_c W_gc = tau_g), or the hard rule.
# A gene gets no weight unless it reaches minimum_expression_tpm in some cell type; cell types with fewer than
# minimum_cells_per_celltype nuclei are dropped before tau is computed.
# =============================================================================
source(here::here("config.R"))
atlas_path <- switch(atlas_choice, union = paths$atlas_union, intersect = paths$atlas_intersect)
require_inputs(paths$atlas_normalized, atlas_path, paths$gene_annotation)

atlas_normalized <- readRDS(paths$atlas_normalized)
atlas            <- readRDS(atlas_path)
gene_length      <- readRDS(paths$gene_annotation)$gene_length

variant_grid <- expand.grid(policy = c("include", "exclude"), pooling = c("mean_tpm", "summed_counts"),
                            stringsAsFactors = FALSE)
variant_names <- paste(variant_grid$policy, variant_grid$pooling, sep = "_")
weight_variants <- setNames(lapply(seq_len(nrow(variant_grid)), function(row_index) {
  build_cell_type_weights(variant_grid$policy[row_index], variant_grid$pooling[row_index],
                          column_metadata = atlas_normalized$column_metadata, tpm = atlas_normalized$tpm,
                          raw_counts = atlas$pb, gene_length = gene_length)
}), variant_names)

print(sapply(weight_variants, function(v) c(cell_types = ncol(v$profile), genes_with_weight = sum(v$gene_ok))))

save_output(weight_variants, paths$weight_variants)
selected_variant_name <- paste(suspect_columns_policy, pooling_choice, sep = "_")
save_output(weight_variants[[selected_variant_name]],
            file.path(dirname(paths$weight_variants),
                      paste0("celltype_weights_", selected_variant_name, "_", weight_definition, ".rds")))
