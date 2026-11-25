# =============================================================================
# 08_stage_a_enrichment.R -- Stage A: unsigned enrichment of scan signal per cell type (the gate for Stage B)
# In:  data/intermediate/weights/weight_variants.rds (06), data/intermediate/gene_snp/gene_stat.rds (07),
#      data/intermediate/atlas/gene_annotation.rds (02)
# Out: data/final/stage_a_results.rds   list(include, exclude), each list(table, genes, weights, passing)
#
# CCE_c = sum_g W_gc S_g / sum_g W_gc  (0.5 = no enrichment). Two nulls, n_permutations each:
#   matched  = shuffle S_g within expression quartiles;  circular = rotate S_g along genome-ordered genes.
# One-sided p = (1 + #{null >= obs}) / (B + 1); BH across cell types per null; pass = q <= 0.05 under BOTH.
# Runs for both suspect-column policies with the pooling_choice set in config.R.
# Alternative gene statistic: STAGE_A_STAT=window Rscript scripts/08_stage_a_enrichment.R uses the sliding-window
# S_g from 07b and writes data/final/stage_a_results_window.rds instead (same seed and permutations otherwise).
# =============================================================================
source(here::here("config.R"))
stage_a_stat <- Sys.getenv("STAGE_A_STAT", "decile")   # "decile" (default) or "window"
stopifnot(stage_a_stat %in% c("decile", "window"))
gene_stat_path <- if (stage_a_stat == "window") paths$gene_stat_window else paths$gene_stat
output_path    <- if (stage_a_stat == "window") paths$stage_a_window   else paths$stage_a
stat_column    <- if (stage_a_stat == "window") "association_percentile_window" else "association_percentile"
require_inputs(paths$weight_variants, gene_stat_path, paths$gene_annotation)
message("Stage A gene statistic: ", stat_column)

weight_variants <- readRDS(paths$weight_variants)
gene_stat       <- readRDS(gene_stat_path)
gene_table      <- readRDS(paths$gene_annotation)$gene_table
set.seed(stage_a_seed)

run_stage_a <- function(variant) {
  genes_use <- intersect(rownames(variant$weights)[variant$gene_ok], gene_stat$gene_id)
  gene_rows <- match(genes_use, gene_table$gene_id)
  genes_use <- genes_use[order(as.integer(gene_table$chromosome[gene_rows]), gene_table$gene_start[gene_rows])]  # genome order
  weights   <- variant$weights[genes_use, , drop = FALSE]
  weights   <- weights[, colSums(weights) > 0, drop = FALSE]
  weight_sum <- colSums(weights)
  stat      <- gene_stat[[stat_column]][match(genes_use, gene_stat$gene_id)]
  n_genes   <- length(genes_use)
  enrichment <- function(s) as.vector(crossprod(weights, s)) / weight_sum      # CCE_c for every cell type

  expression_max <- apply(variant$profile[genes_use, , drop = FALSE], 1, max)
  expression_bin <- cut(expression_max, quantile(expression_max, 0:4 / 4), include.lowest = TRUE, labels = FALSE)
  strata <- split(seq_len(n_genes), expression_bin)

  observed <- enrichment(stat)
  null_matched  <- matrix(NA_real_, n_permutations, ncol(weights), dimnames = list(NULL, colnames(weights)))
  null_circular <- null_matched
  for (b in seq_len(n_permutations)) {
    shuffled <- stat
    for (idx in strata) shuffled[idx] <- stat[idx[sample.int(length(idx))]]       # matched null
    null_matched[b, ] <- enrichment(shuffled)
    shift <- sample.int(n_genes - 1, 1)                                          # circular null
    null_circular[b, ] <- enrichment(stat[(seq_len(n_genes) + shift - 1) %% n_genes + 1])
  }
  p_upper <- function(null_matrix) (1 + colSums(sweep(null_matrix, 2, observed, ">="))) / (n_permutations + 1)
  z_score <- function(null_matrix) (observed - colMeans(null_matrix)) / apply(null_matrix, 2, sd)

  result <- data.frame(cell_type = colnames(weights),
                       effective_genes = round(weight_sum^2 / colSums(weights^2)),
                       observed_E = round(observed, 4),
                       z_matched = round(z_score(null_matched), 2), p_matched = p_upper(null_matched),
                       z_circular = round(z_score(null_circular), 2), p_circular = p_upper(null_circular))
  result$q_matched  <- p.adjust(result$p_matched, "BH")
  result$q_circular <- p.adjust(result$p_circular, "BH")
  result$passes     <- result$q_matched <= 0.05 & result$q_circular <= 0.05
  result$suspect_only <- !(result$cell_type %in% colnames(weight_variants[[paste0("exclude_", pooling_choice)]]$weights))
  list(table = result[order(-result$z_circular), ], genes = genes_use, weights = weights,
       passing = result$cell_type[result$passes])
}

stage_a_results <- lapply(c(include = "include", exclude = "exclude"), function(policy) {
  message("Stage A, policy ", policy, " (", n_permutations, " permutations)")
  run_stage_a(weight_variants[[paste(policy, pooling_choice, sep = "_")]])
})
print(stage_a_results$include$table)
print(stage_a_results$exclude$table)
save_output(stage_a_results, output_path)
