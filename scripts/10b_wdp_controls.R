# =============================================================================
# 10b_wdp_controls.R -- W x delta-p across BIO1 per cell type, with permuted controls (no LFMM z)
# In:  data/final/stage_a_results.rds (08), data/intermediate/gene_snp/gene_stat.rds (07),
#      data/intermediate/grene/gea_calibrated.rds, analysed_samples.rds (05),
#      data/intermediate/deltas/lfmm_allele_freq_lead_snps.csv (09c), founder_allele_freq.csv (09a)
# Out: data/final/celltype_wdp.rds   per policy: plot scores, site means, slopes, null summaries, null envelopes
#
# WDP(j, c) = sum_g W'(g,c) dp_minor(j,g) / sum_g W'(g,c)
#   dp_minor: change in frequency of the FOUNDER MINOR allele at gene g's lead SNP (one lead SNP per LD block,
#   block weight split across its genes, as in Stage B). No z: the score uses only expression weights and the
#   observed allele-frequency change, so it is not built from the scan it is compared against.
# Trend: slope of the site-mean WDP on site BIO1 (31 sites; plots within a site share BIO1).
# Controls (n_permutations each):
#   permute W  : rotate the expression weights along the genome-ordered genes (keeps LD and the weight distribution;
#                the LD-block split stays attached to each gene's SNP)
#                -> slope of a random gene set with the same weights; tests cell-type specificity
#   permute dp : shuffle site BIO1 values across sites (which site's allele changes go with which temperature)
#                -> tests whether there is any temperature trend at all
# p-values two-sided around the null mean; BH across cell types per control.
#
# Same controls for the CCA score: CONTROL_SCORE=cca Rscript scripts/10b_wdp_controls.R uses z(g) * dp(j,g)
# (tracked allele; the product does not depend on allele coding) instead of dp_minor, and writes
# data/final/celltype_cca_controls.rds. The default run (WDP) is unchanged.
# =============================================================================
source(here::here("config.R"))
control_score <- Sys.getenv("CONTROL_SCORE", "wdp")   # "wdp" (default) or "cca"
stopifnot(control_score %in% c("wdp", "cca"))
output_path <- file.path(dir_final, if (control_score == "cca") "celltype_cca_controls.rds" else "celltype_wdp.rds")
require_inputs(paths$stage_a, paths$gene_stat, paths$gea_calibrated, paths$analysed_samples,
               paths$lead_snp_freq, paths$founder_freq, paths$gene_annotation)

stage_a_all      <- readRDS(paths$stage_a)
gene_stat        <- readRDS(paths$gene_stat)
gea              <- readRDS(paths$gea_calibrated)$gea
analysed_samples <- readRDS(paths$analysed_samples)
gene_table       <- readRDS(paths$gene_annotation)$gene_table
allele_freq      <- fread(paths$lead_snp_freq)
founder          <- fread(paths$founder_freq)

# plots x lead SNPs: change in frequency of the founder minor allele
plots <- intersect(analysed_samples$sample_name, names(allele_freq))
freq  <- t(as.matrix(allele_freq[, ..plots])); colnames(freq) <- allele_freq$snp_id
p0    <- founder$founder_freq[match(colnames(freq), founder$snp_id)]
dp    <- sweep(freq, 2, p0, "-")
dp_minor <- sweep(dp, 2, ifelse(p0 < 0.5, 1, -1), "*")
plot_site <- analysed_samples$site[match(plots, analysed_samples$sample_name)]
plot_bio1 <- analysed_samples$bio1[match(plots, analysed_samples$sample_name)]
sites     <- sort(unique(plot_site))
site_bio1 <- tapply(plot_bio1, plot_site, unique)[as.character(sites)]
site_of   <- match(plot_site, sites)

slope_on_bio1 <- function(site_values, bio1) {   # site_values: sites x k; returns k slopes
  bio_c <- bio1 - mean(bio1)
  as.vector(crossprod(bio_c, sweep(site_values, 2, colMeans(site_values)))) / sum(bio_c^2)
}
set.seed(stage_a_seed)

run_policy <- function(policy) {
  result <- stage_a_all[[policy]]
  # one lead SNP per LD block (as in Stage B)
  snp_table <- data.table(gene_id = result$genes)
  snp_table[, `:=`(snp = gene_stat$lead_snp[match(gene_id, gene_stat$gene_id)],
                   z   = gene_stat$lead_z[match(gene_id, gene_stat$gene_id)])]
  snp_table[, block := as.character(gea$block[match(snp, gea$snp_id)])]
  snp_table[is.na(block), block := paste0("no_block_", snp)]
  if (one_lead_snp_per_block) {
    snp_table <- snp_table[order(-abs(z))]
    snp_table[, `:=`(snp = snp[1], z = z[1]), by = block]
    snp_table[, block_weight := 1 / .N, by = block]
  } else snp_table[, block_weight := 1]
  snp_table <- snp_table[match(result$genes, gene_id)]          # Stage A genes are in genome order
  used <- snp_table[snp %in% colnames(dp_minor)]
  W_expr <- result$weights[used$gene_id, , drop = FALSE]         # expression weights (what gets permuted)
  block_w <- used$block_weight                                    # LD-block split: belongs to the SNP, stays fixed
  normalise <- function(w) sweep(w * block_w, 2, colSums(w * block_w), "/")
  omega <- normalise(W_expr)                                      # each column sums to 1

  X <- if (control_score == "cca") sweep(dp[, used$snp, drop = FALSE], 2, used$z, "*")   # plots x genes: z * dp (CCA)
       else dp_minor[, used$snp, drop = FALSE]                                            # plots x genes: dp_minor (WDP)
  plot_scores <- X %*% omega                                     # plots x cell types
  site_gene   <- rowsum(X, site_of) / as.vector(table(site_of))  # sites x genes (site means)
  site_scores <- site_gene %*% omega                             # sites x cell types
  observed    <- slope_on_bio1(site_scores, site_bio1)
  gene_slopes <- slope_on_bio1(site_gene, site_bio1)             # per-gene trend; slope_c = sum_g omega_gc * gene_slope_g

  # Control 1: permute W (rotate the expression weights along the genome; block split stays with the SNP).
  # Rotating W by s is the same as rotating the gene-level vectors by -s, which avoids rebuilding W each time:
  #   slope_c = sum_g W[rot(g), c] b_g a_g / sum_g W[rot(g), c] b_g
  n_genes <- nrow(omega)
  unrotate <- function(v, s) v[(seq_len(n_genes) - s - 1) %% n_genes + 1]
  shifts <- sample.int(n_genes - 1, n_permutations, replace = TRUE)
  null_w <- t(vapply(shifts, function(s) {
    as.vector(crossprod(W_expr, unrotate(block_w * gene_slopes, s))) / as.vector(crossprod(W_expr, unrotate(block_w, s)))
  }, numeric(ncol(omega))))
  # Control 2: permute dp across sites (shuffle site BIO1)
  null_site <- t(replicate(n_permutations, slope_on_bio1(site_scores, sample(site_bio1))))
  colnames(null_w) <- colnames(null_site) <- colnames(omega)

  p_two <- function(null) {
    centre <- colMeans(null)
    (1 + colSums(sweep(abs(sweep(null, 2, centre)), 2, abs(observed - centre), ">="))) / (n_permutations + 1)
  }
  table <- data.frame(cell_type = colnames(omega), slope = observed,
                      w_null_mean = colMeans(null_w), w_null_lo = apply(null_w, 2, quantile, 0.025),
                      w_null_hi = apply(null_w, 2, quantile, 0.975), z_w = (observed - colMeans(null_w)) / apply(null_w, 2, sd),
                      p_w = p_two(null_w),
                      site_null_lo = apply(null_site, 2, quantile, 0.025), site_null_hi = apply(null_site, 2, quantile, 0.975),
                      z_site = (observed - colMeans(null_site)) / apply(null_site, 2, sd), p_site = p_two(null_site))
  table$q_w <- p.adjust(table$p_w, "BH"); table$q_site <- p.adjust(table$p_site, "BH")

  # 95% envelope of fitted site-mean lines under the W permutation, on a BIO1 grid (for plotting)
  grid <- seq(min(site_bio1), max(site_bio1), length.out = 40)
  weighted_site_gene <- sweep(site_gene, 2, block_w, "*")
  bio_c <- site_bio1 - mean(site_bio1)
  envelope_shifts <- shifts[seq_len(min(2000, n_permutations))]
  fitted <- lapply(envelope_shifts, function(s) {           # fitted line on the grid, for every cell type
    inv <- (seq_len(n_genes) - s - 1) %% n_genes + 1
    y <- sweep(weighted_site_gene[, inv] %*% W_expr, 2, as.vector(crossprod(W_expr, block_w[inv])), "/")   # sites x cell types
    slope <- as.vector(crossprod(bio_c, sweep(y, 2, colMeans(y)))) / sum(bio_c^2)
    outer(grid - mean(site_bio1), slope) + rep(colMeans(y), each = length(grid))
  })
  envelope <- lapply(setNames(seq_len(ncol(omega)), colnames(omega)), function(k) {
    lines <- sapply(fitted, function(f) f[, k])
    data.frame(bio1 = grid, lo = apply(lines, 1, quantile, 0.025), mid = apply(lines, 1, median), hi = apply(lines, 1, quantile, 0.975))
  })
  list(table = table[order(-table$z_w), ], plot_scores = plot_scores, site_scores = site_scores,
       sites = sites, site_bio1 = as.vector(site_bio1), plots = plots, plot_site = plot_site, plot_bio1 = plot_bio1,
       envelope = envelope, null_w = null_w, null_site = null_site, gene_slopes = gene_slopes, omega = omega, used = used)
}

celltype_wdp <- lapply(c(include = "include", exclude = "exclude"), function(policy) {
  message(control_score, " controls, policy ", policy, " (", n_permutations, " permutations)")
  run_policy(policy)
})
print(celltype_wdp$include$table, digits = 3)
save_output(celltype_wdp, output_path)
