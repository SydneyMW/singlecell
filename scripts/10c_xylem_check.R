# =============================================================================
# 10c_xylem_check.R -- why might Xylem point the opposite way from the grant's preliminary analysis?
# In:  data/intermediate/atlas/atlas_normalized.rds, atlas_pseudobulk_all_<atlas_choice>.rds, gene_annotation.rds (02),
#      data/intermediate/gene_snp/gene_stat.rds (07), data/intermediate/grene/gea_calibrated.rds, analysed_samples.rds (05),
#      data/intermediate/deltas/lfmm_allele_freq_lead_snps.csv (09c), founder_allele_freq.csv (09a)
# Out: data/final/xylem_check.rds
#
# Xylem exists only in stem 37d, one of the suspect contexts. The marker checks (stage 04) say the stem labels look
# rotated: the "Phloem" column scores as Xylem, "Trichome" as Phloem and "Xylem" as Trichome. This script computes,
# for Xylem (and its two rotation partners), every measure used in the project, with the labels
#   (1) as deposited, and (2) corrected by that rotation (stem 37d only; all other contexts unchanged):
#   - Stage A enrichment CCE_c (unsigned |z| percentile)                        circular-null z
#   - direction A_c = weighted mean z, oriented to the founder minor allele   circular-null z
#   - the same with the tracked allele and with the grant's cold - warm sign  (sign conventions)
#   - W x dp slope on site BIO1 (founder minor allele, no z)                  W-rotation-null z
# Suspect columns are included (Xylem does not exist without them); pooling = mean TPM; share x tau weights.
# =============================================================================
source(here::here("config.R"))
atlas_path <- switch(atlas_choice, union = paths$atlas_union, intersect = paths$atlas_intersect)
require_inputs(paths$atlas_normalized, atlas_path, paths$gene_annotation, paths$gene_stat, paths$gea_calibrated,
               paths$analysed_samples, paths$lead_snp_freq, paths$founder_freq)

atlas_normalized <- readRDS(paths$atlas_normalized)
atlas            <- readRDS(atlas_path)
annotation       <- readRDS(paths$gene_annotation)
gene_stat        <- readRDS(paths$gene_stat)
gea              <- readRDS(paths$gea_calibrated)$gea
analysed_samples <- readRDS(paths$analysed_samples)
allele_freq      <- fread(paths$lead_snp_freq)
founder          <- fread(paths$founder_freq)
set.seed(stage_a_seed)

focus_types <- c("Xylem", "Phloem", "Trichome")
stem_rotation <- c(Phloem = "Xylem", Trichome = "Phloem", Xylem = "Trichome")   # deposited label -> marker-supported label

# ---- gene-level inputs ---------------------------------------------------------------
gene_stat[, founder_freq := founder$founder_freq[match(lead_snp, founder$snp_id)]]
gene_stat[, z_minor := ifelse(founder_freq < 0.5, lead_z, -lead_z)]

plots <- intersect(analysed_samples$sample_name, names(allele_freq))
freq  <- t(as.matrix(allele_freq[, ..plots])); colnames(freq) <- allele_freq$snp_id
p0    <- founder$founder_freq[match(colnames(freq), founder$snp_id)]
dp_minor <- sweep(sweep(freq, 2, p0, "-"), 2, ifelse(p0 < 0.5, 1, -1), "*")
plot_site <- analysed_samples$site[match(plots, analysed_samples$sample_name)]
site_bio1 <- tapply(analysed_samples$bio1[match(plots, analysed_samples$sample_name)], plot_site, unique)
site_dp   <- rowsum(dp_minor, plot_site)[names(site_bio1), ] / as.vector(table(plot_site)[names(site_bio1)])
bio_c     <- as.vector(site_bio1) - mean(site_bio1)
snp_slope <- as.vector(crossprod(bio_c, sweep(site_dp, 2, colMeans(site_dp)))) / sum(bio_c^2)   # per lead SNP
names(snp_slope) <- colnames(site_dp)

# ---- all measures for one labelling ----------------------------------------------------
measures_for <- function(column_metadata, label) {
  variant <- build_cell_type_weights("include", "mean_tpm", column_metadata = column_metadata, tpm = atlas_normalized$tpm,
                                     raw_counts = atlas$pb, gene_length = annotation$gene_length)
  genes <- intersect(rownames(variant$weights)[variant$gene_ok], gene_stat$gene_id)
  rows  <- match(genes, annotation$gene_table$gene_id)
  genes <- genes[order(as.integer(annotation$gene_table$chromosome[rows]), annotation$gene_table$gene_start[rows])]
  W <- variant$weights[genes, , drop = FALSE]; W <- W[, colSums(W) > 0, drop = FALSE]
  gs <- gene_stat[match(genes, gene_id)]
  n <- length(genes)
  unrotate <- function(v, s) v[(seq_len(n) - s - 1) %% n + 1]
  shifts <- sample.int(n - 1, n_permutations, replace = TRUE)
  weighted_mean <- function(v) as.vector(crossprod(W, v)) / colSums(W)
  circular_z <- function(v) {                  # z of the weighted mean of v against rotations of v along the genome
    obs <- weighted_mean(v); null <- vapply(shifts, function(s) weighted_mean(unrotate(v, s)), numeric(ncol(W)))
    list(obs = obs, z = (obs - rowMeans(null)) / apply(null, 1, sd), null_mean = rowMeans(null))
  }
  E <- circular_z(gs$association_percentile)
  A_minor <- circular_z(gs$z_minor)
  A_tracked <- circular_z(gs$lead_z)

  # W x dp: one lead SNP per LD block, block weight split across its genes (as in Stage B); W rotated, split fixed
  st <- data.table(gene_id = genes, snp = gs$lead_snp, z = gs$lead_z)
  st[, block := as.character(gea$block[match(snp, gea$snp_id)])][is.na(block), block := paste0("no_block_", snp)]
  st[, ord := .I]; st <- st[order(-abs(z))][, `:=`(snp = snp[1]), by = block][, block_w := 1 / .N, by = block][order(ord)]
  a <- snp_slope[st$snp]; b <- st$block_w
  wdp_obs <- as.vector(crossprod(W, b * a)) / as.vector(crossprod(W, b))
  wdp_null <- vapply(shifts, function(s) as.vector(crossprod(W, unrotate(b * a, s))) / as.vector(crossprod(W, unrotate(b, s))),
                     numeric(ncol(W)))

  out <- data.frame(labels = label, cell_type = colnames(W), effective_genes = round(colSums(W)^2 / colSums(W^2)),
                    E = E$obs, E_z = E$z,
                    A_minor = A_minor$obs, A_minor_baseline = A_minor$null_mean, A_minor_z = A_minor$z,
                    A_tracked = A_tracked$obs, A_tracked_z = A_tracked$z,
                    wdp_slope = wdp_obs, wdp_null_mean = rowMeans(wdp_null), wdp_z = (wdp_obs - rowMeans(wdp_null)) / apply(wdp_null, 1, sd))
  out$A_cold_minus_warm_z <- -out$A_minor_z          # the grant's S_(cold-warm) sign convention, if S = cold - warm
  top <- lapply(setNames(intersect(focus_types, colnames(W)), intersect(focus_types, colnames(W))), function(ct) {
    o <- order(-W[, ct])[1:15]
    data.frame(gene_id = genes[o], weight = round(W[o, ct], 3), tau = round(variant$tau[genes[o]], 2),
               lead_snp = gs$lead_snp[o], z_minor = round(gs$z_minor[o], 2), percentile = round(gs$association_percentile[o], 2))
  })
  list(table = out, top_genes = top, columns = variant$columns)
}

deposited <- atlas_normalized$column_metadata
corrected <- deposited
in_stem <- corrected$context == "stem|37d" & corrected$celltype %in% names(stem_rotation)
corrected$celltype[in_stem] <- unname(stem_rotation[corrected$celltype[in_stem]])
corrected$column_name <- deposited$column_name                        # columns keep their names; only the label moves
message("Relabelled stem columns: ", paste(sprintf("%s -> %s", deposited$celltype[in_stem], corrected$celltype[in_stem]), collapse = ", "))

xylem_check <- list(deposited = measures_for(deposited, "deposited"), corrected = measures_for(corrected, "marker-corrected"),
                    stem_rotation = stem_rotation, xylem_contexts = unique(deposited$context[deposited$celltype == "Xylem" & deposited$base_keep]))
both <- rbind(xylem_check$deposited$table, xylem_check$corrected$table)
xylem_check$focus <- both[both$cell_type %in% focus_types, ]
num <- sapply(xylem_check$focus, is.numeric); shown <- xylem_check$focus; shown[num] <- lapply(shown[num], signif, 3)
print(shown, row.names = FALSE)
save_output(xylem_check, file.path(dir_final, "xylem_check.rds"))
