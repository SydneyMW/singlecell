# =============================================================================
# 09c_attach_snp_ids.R -- add SNP IDs to the extracted plot frequencies and check them
# In:  data/intermediate/deltas/lead_rows_plot_freq_hapfire.csv (09b), founder_allele_freq.csv (09a),
#      data/external/hapfire/average_seedmix_p0.txt, data/external/grene/allele_frequencies_5years_wide_LDpruned.rda,
#      data/intermediate/grene/gea_calibrated.rds, analysed_samples.rds (05)
# Out: data/intermediate/deltas/lfmm_allele_freq_lead_snps.csv   snp_id + one column per plot (read by 10)
#      data/intermediate/deltas/frequency_input_checks.rds        results of the three checks below
#
# Checks: (1) identical to the LD-pruned file on the SNPs they share; (2) founder p0 tracks the mean across plots;
# (3) orientation: share of the top 500 lead SNPs with sign(cor(freq, BIO1)) = sign(z). Near 1 = LFMM polarity;
#     near 0 = the other allele; near 0.5 = random polarity (stop: this is what the kmate randswitch files gave).
# 10 Nov 2026: 641 shared SNPs identical; cor 0.992 (1.6% look flipped); orientation 0.972.
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$extracted_freq, paths$founder_freq, paths$hapfire_p0, paths$ld_pruned_wide,
               paths$gea_calibrated, paths$analysed_samples)

p0 <- fread(paths$hapfire_p0, header = FALSE, col.names = c("chr", "pos", "founder_freq"))
p0[, snp_id := paste0(chr, "_", pos)]

lead_freq <- fread(paths$extracted_freq)
lead_freq[, snp_id := p0$snp_id[row]][, row := NULL]
setcolorder(lead_freq, "snp_id")
save_output(lead_freq, paths$lead_snp_freq)

freq_plots  <- setdiff(names(lead_freq), "snp_id")
freq_matrix <- as.matrix(lead_freq[, ..freq_plots])
coverage <- c(snps = nrow(lead_freq), plots = length(freq_plots), missing_share = mean(is.na(freq_matrix)))

# (1) agreement with the LD-pruned file
ld_env <- new.env(); load(paths$ld_pruned_wide, envir = ld_env)
p_ld_wide <- as.data.table(ld_env$p_ld_wide)
shared   <- intersect(lead_freq$snp_id, p_ld_wide$snp)
ld_plots <- intersect(freq_plots, names(p_ld_wide))
difference <- as.matrix(lead_freq[match(shared, snp_id), ..ld_plots]) - as.matrix(p_ld_wide[match(shared, snp), ..ld_plots])
ld_check <- c(shared_snps = length(shared), max_abs_difference = max(abs(difference), na.rm = TRUE))

# (2) founders
founder   <- fread(paths$founder_freq)
founder_p <- founder$founder_freq[match(lead_freq$snp_id, founder$snp_id)]
plot_mean <- rowMeans(freq_matrix, na.rm = TRUE)
founder_check <- c(cor_founder_plot_mean = cor(founder_p, plot_mean, use = "complete.obs"),
                   share_looking_flipped = mean(abs(founder_p - plot_mean) > abs(1 - founder_p - plot_mean), na.rm = TRUE))

# (3) orientation against LFMM z
gea              <- readRDS(paths$gea_calibrated)$gea
analysed_samples <- readRDS(paths$analysed_samples)
plot_bio1 <- analysed_samples$bio1[match(freq_plots, analysed_samples$sample_name)]
lead_z    <- gea$z_calibrated[match(lead_freq$snp_id, gea$snp_id)]
top_snps  <- order(-abs(lead_z))[1:500]
freq_bio1_cor <- apply(freq_matrix[top_snps, ], 1, function(x) cor(x, plot_bio1, use = "complete.obs"))
orientation_share <- mean(sign(freq_bio1_cor) == sign(lead_z[top_snps]), na.rm = TRUE)

checks <- list(coverage = coverage, ld_pruned = ld_check, founders = founder_check, orientation_share = orientation_share)
print(checks)
if (orientation_share < 0.8) warning("Orientation share ", round(orientation_share, 3), " is not near 1: check allele polarity before Stage B")
save_output(checks, paths$freq_checks)
