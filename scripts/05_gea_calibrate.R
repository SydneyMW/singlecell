# =============================================================================
# 05_gea_calibrate.R -- calibrate the GrENE-net LFMM scan (BIO1) and define the analysed plots
# In:  data/external/grene/lfmm_bio1_k16_results_with_effect_sizes.csv, merged_samples_data.csv,
#      samples_data.csv, bioclimvars_experimental_sites_era5.csv
# Out: data/intermediate/grene/gea_calibrated.rds   list(gea, inflation_factor, block_summary)
#      data/intermediate/grene/analysed_samples.rds last sequenced generation of each plot (355), with year, bio1
#
# z_i = sign(beta_i) * Phi^-1(1 - p_i / 2)  [qnorm(p/2, lower.tail = FALSE), p floored at 1e-300]
# lambda = median(z^2) / qchisq(0.5, 1);  z_cal = z / sqrt(lambda)
# =============================================================================
source(here::here("config.R"))
require_inputs(paths$gea, paths$grene_samples, paths$grene_raw_samples, paths$site_climate)

# ---- 1. Scan calibration -------------------------------------------------------------
gea <- data.table(read.csv(paths$gea))   # fread() failed on this file
stopifnot(all(c("snp_id", "p_value", "effect_size", "significant", "block") %in% names(gea)))
gea[, c("chromosome", "position") := tstrsplit(snp_id, "_", type.convert = TRUE)]

gea[, z_raw := sign(effect_size) * qnorm(pmax(p_value, 1e-300) / 2, lower.tail = FALSE)]
inflation_factor <- median(gea$z_raw^2, na.rm = TRUE) / qchisq(0.5, df = 1)
gea[, z_calibrated := z_raw / sqrt(inflation_factor)]
gea[, p_calibrated := 2 * pnorm(-abs(z_calibrated))]

print(c(snps = nrow(gea), inflation_factor = inflation_factor,
        significant_raw        = sum(gea$p_value      <= 0.05 / nrow(gea), na.rm = TRUE),
        significant_calibrated = sum(gea$p_calibrated <= 0.05 / nrow(gea), na.rm = TRUE)))   # lambda 2.09; 64 -> 0

# LD blocks are the independent unit
block_summary <- gea[, .(n_snps = .N, span_bp = max(position) - min(position)), by = block]

save_output(list(gea = gea, inflation_factor = inflation_factor, block_summary = block_summary), paths$gea_calibrated)

# ---- 2. Analysed plots: last sequenced generation of each plot -----------------------------
merged_samples <- read.csv(paths$grene_samples)       # sample_name = site_generation_plot
raw_samples    <- read.csv(paths$grene_raw_samples)   # has the calendar year

last_generation_of_plot <- ave(merged_samples$generation, merged_samples$site, merged_samples$plot, FUN = max)
analysed_samples <- merged_samples[merged_samples$generation == last_generation_of_plot, ]
analysed_samples$year <- raw_samples$year[match(sub(";.*", "", analysed_samples$sampleidlist), raw_samples$sampleid)]

# Optional: confirm the rule against the sample ids used in the LFMM run
if (file.exists(paths$lfmm_sample_ids)) {
  lfmm_sample_ids <- readLines(paths$lfmm_sample_ids)
  print(c(in_lfmm_not_rule = length(setdiff(lfmm_sample_ids, analysed_samples$sample_name)),
          in_rule_not_lfmm = length(setdiff(analysed_samples$sample_name, lfmm_sample_ids))))   # both should be 0
}

# BIO1 per site, z-scored across the plots as in the LFMM design
site_climate <- read.csv(paths$site_climate)
analysed_samples$bio1   <- site_climate$bio1[match(analysed_samples$site, site_climate$site)]
analysed_samples$bio1_z <- as.numeric(scale(analysed_samples$bio1))
stopifnot(!anyNA(analysed_samples$bio1))

print(c(plots = nrow(analysed_samples), sites = length(unique(analysed_samples$site))))   # 355, 31
print(table(generation = analysed_samples$generation))                                    # 89 / 73 / 193
save_output(analysed_samples, paths$analysed_samples)
