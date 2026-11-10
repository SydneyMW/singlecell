# =============================================================================
# 10_stage_b_scores.R -- Stage B: signed per-plot polygenic climate score for the selected cell types
# In:  data/final/stage_a_results.rds (08), data/intermediate/gene_snp/gene_stat.rds (07),
#      data/intermediate/grene/gea_calibrated.rds, analysed_samples.rds (05),
#      data/intermediate/deltas/lfmm_allele_freq_lead_snps.csv (09c), founder_allele_freq.csv (09a)
# Out: data/final/stage_b_scores_<policy>.rds        selection, scores per rule, cell-type-specific scores,
#                                                   genome-wide reference, plot and site summaries, settings
#      data/final/stage_b_plot_summary_<policy>.csv   one row per plot
#      data/final/stage_b_site_summary_<policy>.csv   one row per site
#
# PS(j, c) = sum_g W(g,c) z(g) dp(j,g) / sum_g W(g,c),   dp(j,g) = p(j,g) - p0(g)
#   W: Stage A weights (x block weight when one_lead_snp_per_block); z: signed calibrated z of the lead SNP.
# Three selection rules: all; significant (q <= significant_q under both nulls); relaxed (q <= relaxed_q).
# Per-plot summary = mean (not sum) over the selected cell types. Scores track site BIO1 by construction.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$stage_a, paths$gene_stat, paths$gea_calibrated, paths$analysed_samples,
               paths$lead_snp_freq, paths$founder_freq)
stopifnot(stage_a_policy %in% c("include", "exclude"))

stage_a_result   <- readRDS(paths$stage_a)[[stage_a_policy]]
gene_stat        <- readRDS(paths$gene_stat)
gea              <- readRDS(paths$gea_calibrated)$gea
analysed_samples <- readRDS(paths$analysed_samples)

# ---- 1. Which cell types does each rule keep? ------------------------------------------------
stage_a_table <- stage_a_result$table
stage_a_table$worst_q <- pmax(stage_a_table$q_matched, stage_a_table$q_circular)   # must clear both nulls
stage_a_table$tier <- ifelse(stage_a_table$worst_q <= significant_q, "significant",
                      ifelse(stage_a_table$worst_q <= relaxed_q, "relaxed", "not supported"))
selected_cell_types <- list(
  all         = stage_a_table$cell_type,
  significant = stage_a_table$cell_type[stage_a_table$worst_q <= significant_q],
  relaxed     = stage_a_table$cell_type[stage_a_table$worst_q <= relaxed_q]
)
print(sapply(selected_cell_types, length))
selected_cell_types <- selected_cell_types[lengths(selected_cell_types) > 0]        # drop a rule that keeps nothing

# ---- 2. One lead SNP per gene (or per LD block) -----------------------------------------------
# Neighboring genes in one block can share a lead SNP; with one_lead_snp_per_block every gene in a block uses
# the block's strongest lead SNP and the block's weight is split equally across its genes.
snp_table <- data.table(gene_id = stage_a_result$genes)
snp_table[, `:=`(snp = gene_stat$lead_snp[match(gene_id, gene_stat$gene_id)],
                 z   = gene_stat$lead_z[match(gene_id, gene_stat$gene_id)])]
snp_table[, block := as.character(gea$block[match(snp, gea$snp_id)])]
snp_table[is.na(block), block := paste0("no_block_", snp)]       # a SNP without a block is its own block
if (one_lead_snp_per_block) {
  snp_table <- snp_table[order(-abs(z))]
  snp_table[, `:=`(snp = snp[1], z = z[1]), by = block]
  snp_table[, block_weight := 1 / .N, by = block]
} else {
  snp_table[, block_weight := 1]
}
snp_table <- snp_table[match(stage_a_result$genes, gene_id)]     # back to the Stage A gene order
print(c(genes = nrow(snp_table), distinct_lead_snps = uniqueN(snp_table$snp), distinct_blocks = uniqueN(snp_table$block)))

# ---- 3. Plot allele frequencies and the change from the founders ------------------------------
allele_freq <- fread(paths$lead_snp_freq)
plot_samples    <- analysed_samples$sample_name
missing_samples <- setdiff(plot_samples, names(allele_freq))
if (length(missing_samples) > 0) warning(length(missing_samples), " analysed plots are not in the frequency file: ",
                                         paste(head(missing_samples), collapse = ", "))
plot_samples <- intersect(plot_samples, names(allele_freq))

frequency_matrix <- t(as.matrix(allele_freq[, ..plot_samples]))     # plots x SNPs
colnames(frequency_matrix) <- allele_freq$snp_id
keep_snps <- intersect(snp_table$snp, colnames(frequency_matrix))
print(c(plots = nrow(frequency_matrix), snps_in_file = ncol(frequency_matrix),
        lead_snps_needed = uniqueN(snp_table$snp), lead_snps_found = length(keep_snps)))

if (allele_freq_is_delta) {
  delta_p <- frequency_matrix[, keep_snps, drop = FALSE]
} else {
  founder <- fread(paths$founder_freq)                             # columns: snp_id, founder_freq
  stopifnot(all(keep_snps %in% founder$snp_id))
  delta_p <- sweep(frequency_matrix[, keep_snps, drop = FALSE], 2, founder$founder_freq[match(keep_snps, founder$snp_id)], "-")
}

# ---- 4. Scores -------------------------------------------------------------------------------
snp_used      <- snp_table[snp %in% colnames(delta_p)]
gene_weights  <- stage_a_result$weights[snp_used$gene_id, , drop = FALSE] * snp_used$block_weight   # genes x cell types
delta_p_genes <- delta_p[, snp_used$snp, drop = FALSE]                          # plots x genes

score_cell_types <- function(cell_types) {
  w   <- gene_weights[, cell_types, drop = FALSE]
  raw <- delta_p_genes %*% (snp_used$z * w)                                     # plots x cell types
  sweep(raw, 2, colSums(w), "/")
}
stage_b_scores <- lapply(selected_cell_types, score_cell_types)

# Genome-wide reference: all cell types together (for share x tau weights, the tau-weighted whole-genome score)
reference_weights <- rowSums(gene_weights)
genomewide_score  <- as.vector(delta_p_genes %*% (snp_used$z * reference_weights)) / sum(reference_weights)
names(genomewide_score) <- rownames(delta_p)
stage_b_specific <- lapply(stage_b_scores, function(score_matrix) score_matrix - genomewide_score)   # compare these

plot_summary <- analysed_samples[match(rownames(delta_p), analysed_samples$sample_name), c("sample_name", "site", "generation", "bio1")]
for (rule in names(stage_b_scores)) plot_summary[[paste0("mean_", rule)]] <- rowMeans(stage_b_scores[[rule]])
plot_summary$genomewide <- genomewide_score
score_columns <- grep("^mean_|^genomewide$", names(plot_summary), value = TRUE)
site_summary  <- aggregate(plot_summary[, score_columns, drop = FALSE],
                           by = list(site = plot_summary$site, bio1 = plot_summary$bio1), FUN = mean)
print(head(plot_summary))

save_output(list(selected_cell_types = selected_cell_types, stage_a_table = stage_a_table, snp_table = snp_table,
                 scores = stage_b_scores, specific = stage_b_specific, genomewide = genomewide_score,
                 plot_summary = plot_summary, site_summary = site_summary, score_columns = score_columns,
                 settings = list(stage_a_policy = stage_a_policy, significant_q = significant_q, relaxed_q = relaxed_q,
                                 one_lead_snp_per_block = one_lead_snp_per_block, pooling_choice = pooling_choice,
                                 weight_definition = weight_definition)),
            paste0(paths$stage_b_prefix, "_scores_", stage_a_policy, ".rds"))
save_output(plot_summary, paste0(paths$stage_b_prefix, "_plot_summary_", stage_a_policy, ".csv"))
save_output(site_summary, paste0(paths$stage_b_prefix, "_site_summary_", stage_a_policy, ".csv"))
