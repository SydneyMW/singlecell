# =============================================================================
# 03_tau.R -- tau per gene (pooled by cell type) and tau variants
# In:  data/intermediate/atlas/atlas_normalized.rds (02)
# Out: data/intermediate/tau/tau.rds
#   tau_cpm, tau_tpm     pooled tau on log2(x + 1) of the CPM / TPM pooled profiles
#   tau_celltype         the one selected by `normalization` in config.R
#   tau_within_context   tau inside each organ|stage (contexts with >= 4 cell types), averaged over contexts
#   n_contexts_expressed contexts in which a gene's mean normalized expression is >= 1 (organ-breadth covariate)
#
# Tau (Yanai 2005): y = log2(x + 1); tau_g = sum_c (1 - y_gc / max_c y_gc) / (n_ci - 1); NA if max = 0.
# Pooled tau mixes cell-type specificity with organ/stage breadth; the variants address breadth.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$atlas_normalized)
atlas_normalized <- readRDS(paths$atlas_normalized)
column_metadata_kept <- with(atlas_normalized, column_metadata[column_metadata$keep, ])

tau_cpm <- apply(log2(atlas_normalized$cpm_pooled + 1), 1, calculate_tau)
tau_tpm <- apply(log2(atlas_normalized$tpm_pooled + 1), 1, calculate_tau)
tau_celltype <- switch(normalization, tpm = tau_tpm, cpm = tau_cpm)

# Within-context tau (only contexts with at least 4 cell types; tau is too coarse with fewer)
log2_normalized <- log2(atlas_normalized$normalized_kept + 1)
context_column_groups <- split(seq_len(ncol(log2_normalized)), column_metadata_kept$context)
context_column_groups <- context_column_groups[sapply(context_column_groups, length) >= 4]
tau_by_context <- sapply(context_column_groups, function(column_indices) {
  apply(log2_normalized[, column_indices, drop = FALSE], 1, calculate_tau)
})
tau_within_context <- rowMeans(tau_by_context, na.rm = TRUE)
tau_within_context[is.nan(tau_within_context)] <- NA_real_

# Organ-breadth covariate
n_contexts_expressed <- rowSums(sapply(split(seq_len(ncol(atlas_normalized$normalized_kept)), column_metadata_kept$context),
                                       function(column_indices) rowMeans(atlas_normalized$normalized_kept[, column_indices, drop = FALSE]) >= 1))

print(c(genes = length(tau_celltype), na = sum(is.na(tau_celltype)), median_tau = median(tau_celltype, na.rm = TRUE)))

save_output(list(settings = atlas_normalized$settings,
                 tau_cpm = tau_cpm, tau_tpm = tau_tpm, tau_celltype = tau_celltype,
                 tau_by_context = tau_by_context, tau_within_context = tau_within_context,
                 n_contexts_expressed = n_contexts_expressed),
            paths$tau)
