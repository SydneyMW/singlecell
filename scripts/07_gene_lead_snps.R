# =============================================================================
# 07_gene_lead_snps.R -- link SNPs to genes and pick one lead SNP per gene
# In:  data/intermediate/grene/gea_calibrated.rds (05), data/intermediate/atlas/gene_annotation.rds (02)
# Out: data/intermediate/gene_snp/snp_gene.rds    one row per SNP-gene pair (gene body +/- gene_flank_bp)
#      data/intermediate/gene_snp/gene_stat.rds   one row per gene: snps, blocks, lead_snp, lead_z, lead_abs_z,
#                                                 snp_bin, association_percentile (S_g)
#
# Lead SNP = max |z_cal| in the gene window (L_g). S_g = percentile of L_g within SNP-count deciles
# (0.5 = average gene), so SNP-dense genes don't win by chance.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$gea_calibrated, paths$gene_annotation)

gea        <- readRDS(paths$gea_calibrated)$gea
gene_table <- copy(readRDS(paths$gene_annotation)$gene_table)
gene_table[, `:=`(gene_lo = gene_start - gene_flank_bp, gene_hi = gene_end + gene_flank_bp)]
setkey(gene_table, chromosome, gene_lo, gene_hi)

snp_points <- gea[!is.na(z_calibrated),
                  .(snp_id, chromosome = sub("^[Cc]hr", "", as.character(chromosome)),
                    snp_start = as.integer(position), snp_end = as.integer(position), z_calibrated, block)]

# Every SNP whose position falls inside a gene's padded interval
snp_gene <- foverlaps(snp_points, gene_table, by.x = c("chromosome", "snp_start", "snp_end"),
                      type = "within", nomatch = NULL)

gene_stat <- snp_gene[order(-abs(z_calibrated)),
                      .(snps = .N, blocks = uniqueN(block), lead_snp = snp_id[1],
                        lead_z = z_calibrated[1], lead_abs_z = abs(z_calibrated[1])), by = gene_id]
snp_count_breaks <- unique(quantile(gene_stat$snps, probs = seq(0, 1, 0.1)))
gene_stat[, snp_bin := cut(snps, snp_count_breaks, include.lowest = TRUE)]
gene_stat[, association_percentile := frank(lead_abs_z, ties.method = "average") / .N, by = snp_bin]

print(c(genes_with_snps = nrow(gene_stat), distinct_lead_snps = uniqueN(gene_stat$lead_snp),     # 35,335 / 27,086
        snps_total = nrow(snp_points), snps_in_gene_window = uniqueN(snp_gene$snp_id),
        snps_in_more_than_one_gene = sum(snp_gene[, .N, by = snp_id]$N > 1)))

save_output(snp_gene, paths$snp_gene)
save_output(gene_stat, paths$gene_stat)
