# =============================================================================
# 07b_gene_stat_window.R -- alternative S_g: percentile within a sliding SNP-count window (no decile edges)
# In:  data/intermediate/gene_snp/gene_stat.rds (07)
# Out: data/intermediate/gene_snp/gene_stat_window.rds  = gene_stat plus window_lo_snps, window_hi_snps,
#                                                         association_percentile_window
#
# Genes are ordered by SNP count (ties in random order, fixed seed). Each gene's lead-SNP strength L_g is ranked
# among the snp_window_genes genes nearest to it in that order (centred; clamped at the two ends):
#   S_g(window) = (#{L_j < L_g} + (#{L_j = L_g} + 1) / 2) / snp_window_genes,   j in the gene's window
# Same rank convention as the decile S_g. The decile version in gene_stat.rds is not changed.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$gene_stat)

gene_stat <- copy(readRDS(paths$gene_stat))
set.seed(stage_a_seed)
n_genes <- nrow(gene_stat)
k       <- min(snp_window_genes, n_genes)
ordering <- order(gene_stat$snps, runif(n_genes))       # SNP count, random tie-break
strength <- gene_stat$lead_abs_z[ordering]
snps     <- gene_stat$snps[ordering]
half     <- floor(k / 2)

window_start <- pmin(pmax(seq_len(n_genes) - half, 1), n_genes - k + 1)
percentile <- vapply(seq_len(n_genes), function(i) {
  window <- strength[window_start[i]:(window_start[i] + k - 1)]
  (sum(window < strength[i]) + (sum(window == strength[i]) + 1) / 2) / k
}, numeric(1))

gene_stat[ordering, `:=`(window_lo_snps = snps[window_start], window_hi_snps = snps[window_start + k - 1],
                         association_percentile_window = percentile)]
print(summary(gene_stat$association_percentile_window))
print(cor(gene_stat$association_percentile, gene_stat$association_percentile_window, method = "spearman"))
save_output(gene_stat, paths$gene_stat_window)
