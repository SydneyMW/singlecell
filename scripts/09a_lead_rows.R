# =============================================================================
# 09a_lead_rows.R -- which rows of the hapFIRE plot-frequency file hold the gene lead SNPs
# In:  data/intermediate/gene_snp/gene_stat.rds (07), data/intermediate/grene/analysed_samples.rds (05),
#      data/external/hapfire/average_seedmix_p0.txt (tab-separated: chr, pos, p0; one row per SNP)
# Out: data/intermediate/deltas/lead_rows_hapfire.txt  row numbers (1 = first data row of the plot file)
#      data/intermediate/deltas/plot_samples.txt       analysed plot names, one per line
#      data/intermediate/deltas/founder_allele_freq.csv  snp_id, founder_freq (p0) at the lead SNPs
#
# The hapFIRE plot file has a header of plot names and no SNP ID column; row k of it is row k of the p0 file
# (verified: 3,235,480 data rows in both). These are the un-switched frequencies LFMM was run on.
# Next: bash scripts/09b_extract_lead_rows.sh
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$gene_stat, paths$analysed_samples, paths$hapfire_p0)

gene_stat        <- readRDS(paths$gene_stat)
analysed_samples <- readRDS(paths$analysed_samples)

p0 <- fread(paths$hapfire_p0, header = FALSE, col.names = c("chr", "pos", "founder_freq"))
p0[, row := .I]
p0[, snp_id := paste0(chr, "_", pos)]
stopifnot(!anyDuplicated(p0$snp_id))

lead_snps <- unique(gene_stat$lead_snp)
lead_rows <- p0[snp_id %in% lead_snps, .(snp_id, row)]
print(c(p0_rows = nrow(p0), lead_snps = length(lead_snps), found_in_p0 = nrow(lead_rows)))   # 3235480, 27086, 27086
if (nrow(lead_rows) < length(lead_snps)) warning(length(lead_snps) - nrow(lead_rows), " lead SNPs are not in the p0 file")

dir.create(dirname(paths$lead_rows), recursive = TRUE, showWarnings = FALSE)
writeLines(as.character(lead_rows$row), paths$lead_rows)
writeLines(analysed_samples$sample_name, paths$plot_samples)
save_output(p0[lead_rows$row, .(snp_id, founder_freq)], paths$founder_freq)
message("Wrote ", paths$lead_rows, " and ", paths$plot_samples)
