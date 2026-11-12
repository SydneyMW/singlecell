# =============================================================================
# 08b_celltype_direction.R -- signed cell-type summary of the BIO1 scan (the grant's per-cell-type score)
# In:  data/intermediate/weights/weight_variants.rds (06), data/intermediate/gene_snp/gene_stat.rds (07),
#      data/intermediate/atlas/gene_annotation.rds (02), data/external/hapfire/average_seedmix_p0.txt
# Out: data/final/celltype_direction.rds   list(include, exclude), each list(table, genes);
#      plus `minor_share` (share of lead SNPs whose tracked allele is the minor allele in the founders)
#
# A_c = sum_g W_gc z_g / sum_g W_gc     (no delta p: one number per cell type, not per plot)
#   z_g: signed calibrated z of gene g's lead SNP. Primary version orients every lead SNP to its MINOR allele
#        in the founders (z_minor = z if p0 < 0.5, else -z), so A_c > 0 means the rarer alleles in cell type c's
#        genes rise at warmer sites. The as-tracked version (z as given) is kept as a secondary column.
# Same genes, weights and nulls as Stage A (08): matched = shuffle z within expression quartiles; circular = rotate
# along genome-ordered genes. Signed, so the test is two-sided around the null mean:
#   p = (1 + #{|A^(b) - mean(A^(b))| >= |A_c - mean(A^(b))|}) / (B + 1); BH per null.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$weight_variants, paths$gene_stat, paths$gene_annotation, paths$hapfire_p0)

weight_variants <- readRDS(paths$weight_variants)
gene_stat       <- readRDS(paths$gene_stat)
gene_table      <- readRDS(paths$gene_annotation)$gene_table
p0 <- fread(paths$hapfire_p0, header = FALSE, col.names = c("chr", "pos", "founder_freq"))
p0[, snp_id := paste0(chr, "_", pos)]

gene_stat[, founder_freq := p0$founder_freq[match(lead_snp, p0$snp_id)]]
gene_stat[, z_minor := ifelse(founder_freq < 0.5, lead_z, -lead_z)]          # oriented to the founder minor allele
minor_share <- mean(gene_stat$founder_freq < 0.5, na.rm = TRUE)
message(sprintf("Tracked allele is the founder minor allele at %.1f%% of lead SNPs", 100 * minor_share))
stopifnot(!anyNA(gene_stat$z_minor))
set.seed(stage_a_seed)

run_direction <- function(variant) {
  genes_use <- intersect(rownames(variant$weights)[variant$gene_ok], gene_stat$gene_id)
  gene_rows <- match(genes_use, gene_table$gene_id)
  genes_use <- genes_use[order(as.integer(gene_table$chromosome[gene_rows]), gene_table$gene_start[gene_rows])]  # genome order
  weights   <- variant$weights[genes_use, , drop = FALSE]
  weights   <- weights[, colSums(weights) > 0, drop = FALSE]
  weight_sum <- colSums(weights)
  n_genes   <- length(genes_use)
  rows      <- match(genes_use, gene_stat$gene_id)
  z_minor   <- gene_stat$z_minor[rows]
  z_tracked <- gene_stat$lead_z[rows]
  summary_of <- function(z) as.vector(crossprod(weights, z)) / weight_sum

  expression_max <- apply(variant$profile[genes_use, , drop = FALSE], 1, max)
  expression_bin <- cut(expression_max, quantile(expression_max, 0:4 / 4), include.lowest = TRUE, labels = FALSE)
  strata <- split(seq_len(n_genes), expression_bin)

  observed <- summary_of(z_minor)
  null_matched  <- matrix(NA_real_, n_permutations, ncol(weights), dimnames = list(NULL, colnames(weights)))
  null_circular <- null_matched
  for (b in seq_len(n_permutations)) {
    shuffled <- z_minor
    for (idx in strata) shuffled[idx] <- z_minor[idx[sample.int(length(idx))]]
    null_matched[b, ] <- summary_of(shuffled)
    shift <- sample.int(n_genes - 1, 1)
    null_circular[b, ] <- summary_of(z_minor[(seq_len(n_genes) + shift - 1) %% n_genes + 1])
  }
  p_two_sided <- function(null_matrix) {
    centre <- colMeans(null_matrix)
    (1 + colSums(sweep(abs(sweep(null_matrix, 2, centre)), 2, abs(observed - centre), ">="))) / (n_permutations + 1)
  }
  z_score <- function(null_matrix) (observed - colMeans(null_matrix)) / apply(null_matrix, 2, sd)

  result <- data.frame(cell_type = colnames(weights),
                       effective_genes = round(weight_sum^2 / colSums(weights^2)),
                       A_minor = observed, A_tracked = summary_of(z_tracked),
                       null_mean = colMeans(null_circular),          # genome-wide weighted baseline
                       null_lo = apply(null_circular, 2, quantile, 0.025), null_hi = apply(null_circular, 2, quantile, 0.975),
                       z_matched = z_score(null_matched), p_matched = p_two_sided(null_matched),
                       z_circular = z_score(null_circular), p_circular = p_two_sided(null_circular))
  result$q_matched  <- p.adjust(result$p_matched, "BH")
  result$q_circular <- p.adjust(result$p_circular, "BH")
  result$passes     <- result$q_matched <= significant_q & result$q_circular <= significant_q
  result$genomewide_A <- sum(z_minor * rowSums(weights)) / sum(weights)   # all cell types' weights together
  list(table = result[order(-result$z_circular), ], genes = genes_use)
}

celltype_direction <- lapply(c(include = "include", exclude = "exclude"), function(policy) {
  message("Cell-type direction, policy ", policy, " (", n_permutations, " permutations)")
  run_direction(weight_variants[[paste(policy, pooling_choice, sep = "_")]])
})
celltype_direction$minor_share <- minor_share
print(celltype_direction$include$table, digits = 3)
print(celltype_direction$exclude$table, digits = 3)
save_output(celltype_direction, paths$celltype_direction)
