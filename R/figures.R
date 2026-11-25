# =============================================================================
# figures.R -- plotting functions shared by the stage Rmds (03, 08, 10b) and 11_presentation_figures.Rmd,
# so a figure shown in a presentation is drawn by the same code in both places. Sourced by config.R.
# Each function returns a ggplot (or patchwork) object; the calling Rmd loads ggplot2/ggrepel/patchwork.
# =============================================================================

fig_ink <- list(focus = "#2a78d6", contrast = "#eb6834", context = "#898781", axis = "#c3c2b7",
                secondary = "#52514e", grid = "#e1e0d9", band = "#e9e8e3")
fig_tier_colors  <- c(significant = "#1c5cab", relaxed = "#86b6ef", `not supported` = "#b9b8b2")
fig_policy_words <- c(include = "included", exclude = "excluded")

# Theme of the stage reports (08, 10b)
theme_analysis <- function(base_size = 13) {
  theme_minimal(base_size = base_size) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = fig_ink$grid, linewidth = 0.3),
          plot.title.position = "plot", plot.caption.position = "plot", legend.position = "top", legend.justification = "left",
          plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = fig_ink$secondary),
          plot.caption = element_text(colour = fig_ink$context, hjust = 0), strip.text = element_text(face = "bold", hjust = 0))
}

# Stage A tier per cell type: q under the worse of the two nulls
stage_tiers <- function(stage_a_results, policy) {
  t <- stage_a_results[[policy]]$table
  worst_q <- pmax(t$q_matched, t$q_circular)
  setNames(ifelse(worst_q <= significant_q, "significant", ifelse(worst_q <= relaxed_q, "relaxed", "not supported")), t$cell_type)
}

# Cell types passing the relaxed threshold, significant ones first (optionally only those in `available`)
relaxed_celltypes <- function(stage_a_results, policy, available = NULL) {
  tiers <- stage_tiers(stage_a_results, policy)
  out <- names(tiers)[tiers %in% c("significant", "relaxed")]
  out <- out[order(tiers[out] != "significant")]
  if (is.null(available)) out else intersect(out, available)
}

# ---- 03: tau by top cell type --------------------------------------------------------------------

fig_tau_by_top_celltype <- function(atlas_normalized, tau_results) {
  column_metadata_kept <- with(atlas_normalized, column_metadata[column_metadata$keep, ])
  pooled <- atlas_normalized$normalized_pooled
  tau    <- tau_results$tau_celltype
  contexts_per_celltype <- rowSums(table(column_metadata_kept$celltype, column_metadata_kept$context) > 0)
  assessable   <- !is.na(tau) & apply(pooled, 1, max) >= 1
  top_celltype <- colnames(pooled)[max.col(pooled, ties.method = "first")]
  n_contexts_all <- length(unique(column_metadata_kept$context))
  d <- data.frame(tau = tau[assessable], cell_type = top_celltype[assessable])
  d$contexts <- as.numeric(contexts_per_celltype[d$cell_type])
  ggplot(d, aes(cell_type, tau, fill = contexts)) +
    geom_boxplot(outlier.size = 0.4, outlier.alpha = 0.3, outlier.colour = fig_ink$context, colour = "#3d3d3a", linewidth = 0.35) +
    scale_fill_gradient(low = "#0b3d91", high = "#eef4fb", limits = c(1, n_contexts_all), breaks = c(1, 4, 7, n_contexts_all),
                        labels = c("1 (one context)", "4", "7", sprintf("%d (all)", n_contexts_all)),
                        name = "organ|stage contexts\nthe cell type spans",
                        guide = guide_colourbar(barheight = unit(10, "lines"), frame.colour = fig_ink$context)) +
    labs(x = NULL, y = "tau (pooled by cell type)",
         title = "Tau of each gene, grouped by the cell type where it is most expressed",
         subtitle = "Darker boxes: cell types sampled in fewer organ|stage contexts") +
    theme_minimal(base_size = 13) +
    theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold"), plot.title.position = "plot")
}

# ---- 08: SNPs per gene, direction A_c ------------------------------------------------------------

fig_snp_count_distribution <- function(gene_stat_window) {
  snps <- gene_stat_window$snps
  ggplot(gene_stat_window, aes(snps)) +
    geom_histogram(bins = 80, fill = "#9cc3f2", colour = NA) +
    geom_vline(xintercept = unique(quantile(snps, seq(0, 1, 0.1))), colour = "#1c5cab", linewidth = 0.4, linetype = "22") +
    scale_x_log10(breaks = c(1, 2, 5, 10, 20, 50, 100, 200, 600)) +
    labs(title = "SNPs per gene (gene body ± 1 kb)",
         subtitle = sprintf("%s genes; median %d, range %d–%d. Dashed: decile edges",
                            format(length(snps), big.mark = ","), median(snps), min(snps), max(snps)),
         x = "SNPs per gene (log scale)", y = "genes") +
    theme_minimal(base_size = 12) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"), plot.title.position = "plot", legend.position = "top")
}

# Direction table for one policy, with the Stage A tier and the suspect-only flag
direction_table <- function(celltype_direction, stage_a_results, policy) {
  d <- celltype_direction[[policy]]$table
  d$tier <- factor(stage_tiers(stage_a_results, policy)[d$cell_type], levels = names(fig_tier_colors))
  d$suspect_only <- stage_a_results[[policy]]$table$suspect_only[match(d$cell_type, stage_a_results[[policy]]$table$cell_type)]
  d
}

fig_direction_by_celltype <- function(d, policy_label) {
  d$cell_type <- factor(d$cell_type, levels = d$cell_type[order(d$A_minor)])
  d$label <- ifelse(d$q_circular <= relaxed_q | d$q_matched <= relaxed_q, sprintf("q = %.2f / %.2f", d$q_matched, d$q_circular), NA)
  ggplot(d, aes(y = cell_type)) +
    geom_vline(xintercept = d$genomewide_A[1], colour = fig_ink$axis, linewidth = 0.6) +
    geom_segment(aes(x = null_lo, xend = null_hi, yend = cell_type), colour = fig_ink$grid, linewidth = 3, lineend = "round") +
    geom_point(aes(x = A_minor, colour = tier, shape = suspect_only), size = 3.2, stroke = 1.2) +
    geom_text(data = subset(d, A_minor >= null_mean), aes(x = pmax(A_minor, null_hi), label = label),
              hjust = -0.15, size = 3.2, colour = fig_ink$secondary, na.rm = TRUE) +
    geom_text(data = subset(d, A_minor < null_mean), aes(x = pmin(A_minor, null_lo), label = label),
              hjust = 1.15, size = 3.2, colour = fig_ink$secondary, na.rm = TRUE) +
    scale_colour_manual(values = fig_tier_colors, drop = FALSE, name = "Stage A tier",
                        labels = c(significant = sprintf("q <= %.2f", significant_q), relaxed = sprintf("q <= %.2f", relaxed_q),
                                   `not supported` = "not supported")) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c(`FALSE` = "supported label", `TRUE` = "suspect columns only"), name = NULL) +
    scale_x_continuous(expand = expansion(mult = c(0.3, 0.3))) +
    labs(title = sprintf("Direction of the BIO1 association by cell type (suspect columns %s)", policy_label),
         subtitle = "Weighted mean z of each gene's lead SNP, oriented to the founder minor allele\n(> 0: minor alleles rise at warmer sites)",
         x = "A_c (weighted mean z, minor allele)", y = NULL,
         caption = "Grey bar: 95% of the circular null; vertical line: genome-wide weighted A. Labels: q matched / q circular (two-sided, BH).") +
    theme_analysis() +
    theme(panel.grid.major.y = element_blank(), legend.box = "vertical", legend.spacing.y = unit(2, "pt"))
}

fig_direction_vs_enrichment <- function(direction, stage_a_results, policy) {
  enrich <- stage_a_results[[policy]]$table
  d <- data.frame(cell_type = direction$cell_type, direction_z = direction$z_circular,
                  enrichment_z = enrich$z_circular[match(direction$cell_type, enrich$cell_type)], tier = direction$tier)
  ggplot(d, aes(enrichment_z, direction_z)) +
    geom_hline(yintercept = 0, colour = fig_ink$axis) + geom_vline(xintercept = 0, colour = fig_ink$axis) +
    geom_point(aes(colour = tier), size = 3) +
    geom_text_repel(data = subset(d, abs(direction_z) > 1 | abs(enrichment_z) > 1.5), aes(label = cell_type),
                    size = 3.2, colour = fig_ink$secondary, min.segment.length = 0, segment.colour = fig_ink$axis) +
    scale_colour_manual(values = fig_tier_colors, drop = FALSE, name = "Stage A tier") +
    labs(title = "Enrichment (Stage A) and direction (A_c) are different questions",
         subtitle = sprintf("Circular-null z for both; r = %.2f across cell types", cor(d$enrichment_z, d$direction_z)),
         x = "Stage A enrichment z (unsigned |z| percentile)", y = "direction z (signed A_c)") +
    theme_analysis()
}

# ---- 10b: W x delta-p (and CCA) against random gene sets and shuffled sites -----------------------

# r: one policy of celltype_wdp.rds (or celltype_cca_controls.rds); tiers: stage_tiers() for the same policy
fig_wdp_panels <- function(r, cell_types, tiers, policy_label, ncol = 3, show_stats = TRUE,
                           title = NULL, y_label = "WDP: weighted change in minor-allele frequency",
                           subtitle = "Top row: cell types with Stage A signal. Bottom row: cell types without it. Black line above the grey band = shifts more than random genes") {
  points <- do.call(rbind, lapply(cell_types, function(ct) data.frame(cell_type = ct, bio1 = r$site_bio1, score = r$site_scores[, ct])))
  bands  <- do.call(rbind, lapply(cell_types, function(ct) cbind(cell_type = ct, r$envelope[[ct]])))
  labels <- r$table[match(cell_types, r$table$cell_type), ]
  labels$text <- sprintf("vs random genes: z = %.1f (q = %.2f)\nvs shuffled sites: z = %.1f", labels$z_w, labels$q_w, labels$z_site)
  stars <- c(significant = " **", relaxed = " *", `not supported` = "")
  title_of <- setNames(paste0(cell_types, stars[tiers[cell_types]]), cell_types)
  points$cell_type <- factor(title_of[points$cell_type], levels = title_of)
  bands$cell_type  <- factor(title_of[bands$cell_type], levels = title_of)
  labels$cell_type <- factor(title_of[labels$cell_type], levels = title_of)
  line_names <- c(observed = "this cell type (fit to site means)", null = "random gene sets: median (band = 95%)")
  ggplot(points, aes(bio1, score)) +
    geom_ribbon(data = bands, aes(x = bio1, ymin = lo, ymax = hi), inherit.aes = FALSE, fill = fig_ink$band) +
    geom_point(aes(fill = bio1), shape = 21, colour = "#fcfcfb", stroke = 0.5, size = 2.6, alpha = 0.85) +
    geom_line(data = bands, aes(x = bio1, y = mid, colour = line_names[["null"]], linetype = line_names[["null"]]),
              inherit.aes = FALSE, linewidth = 0.9) +
    geom_smooth(aes(colour = line_names[["observed"]], linetype = line_names[["observed"]]),
                method = "lm", se = FALSE, linewidth = 1.5, formula = y ~ x) +
    scale_colour_manual(values = setNames(c("#0b0b0b", fig_ink$context), line_names), name = NULL) +
    scale_linetype_manual(values = setNames(c("solid", "22"), line_names), name = NULL) +
    (if (show_stats) geom_text(data = labels, aes(x = -Inf, y = Inf, label = text), hjust = -0.05, vjust = 1.2, size = 3.1,
                               colour = fig_ink$secondary, lineheight = 0.95)) +
    scale_fill_gradientn(colours = bio1_colours, name = "site BIO1 (C)",
                         guide = guide_colourbar(barwidth = unit(9, "lines"), barheight = unit(0.5, "lines"), order = 2)) +
    guides(colour = guide_legend(order = 1, override.aes = list(linewidth = 1.2)), linetype = guide_legend(order = 1)) +
    facet_wrap(~ cell_type, ncol = ncol) +
    theme_analysis() +
    theme(legend.box = "vertical", legend.spacing.y = unit(0, "pt")) +
    labs(title = if (is.null(title)) sprintf("Allele-frequency shift (W x delta-p) across temperature, by cell type (suspect columns %s)",
                                             fig_policy_words[[policy_label]]) else title,
         subtitle = subtitle, x = "site BIO1, mean annual temperature (C)", y = y_label,
         caption = paste0(sprintf("Stage A q (worse of matched and circular null): ** q <= %.2f, * q <= %.2f, no star = q > %.2f.",
                                  significant_q, relaxed_q, relaxed_q),
                          if (show_stats) "\nz vs random genes: rotation of the expression weights along the genome; z vs shuffled sites: BIO1 permuted across sites."
                          else "\nGrey band: rotation of the expression weights along the genome (2,000 random gene sets)."))
}

# Slope per cell type against both controls, for the main policy and the other one side by side
fig_wdp_all_celltypes <- function(celltype_wdp, stage_a_results, policy) {
  one <- function(policy_label) {
    d <- celltype_wdp[[policy_label]]$table
    d$tier <- factor(stage_tiers(stage_a_results, policy_label)[d$cell_type], levels = names(fig_tier_colors))
    d$cell_type <- factor(d$cell_type, levels = d$cell_type[order(d$slope)])
    ggplot(d, aes(y = cell_type)) +
      geom_vline(xintercept = 0, colour = fig_ink$axis) +
      geom_segment(aes(x = site_null_lo, xend = site_null_hi, yend = cell_type), colour = "#f3d9cc", linewidth = 3, lineend = "round") +
      geom_segment(aes(x = w_null_lo, xend = w_null_hi, yend = cell_type), colour = "#d9d8d2", linewidth = 3, lineend = "round") +
      geom_point(aes(x = w_null_mean), shape = 124, size = 4.5, colour = "#6b6a66") +
      geom_segment(aes(x = w_null_mean, xend = slope, yend = cell_type), colour = fig_ink$secondary, linewidth = 0.4) +
      geom_point(aes(x = slope, fill = tier), shape = 21, colour = "#0b0b0b", stroke = 0.6, size = 3.4) +
      scale_fill_manual(values = fig_tier_colors, drop = FALSE, name = "Stage A tier") +
      labs(title = sprintf("Suspect columns %s", fig_policy_words[[policy_label]]), x = "slope of site-mean WDP on BIO1 (per C)", y = NULL) +
      theme_analysis() + theme(panel.grid.major.y = element_blank())
  }
  other <- setdiff(c("include", "exclude"), policy)
  (one(policy) + one(other)) +
    plot_layout(guides = "collect") +
    plot_annotation(title = "Slope of W x delta-p on BIO1 per cell type, against both controls",
                    caption = "Dot: observed slope. Grey bar: 95% of random gene sets (permute W); tick = its centre; thin line = distance from it.\nOrange bar: 95% with BIO1 shuffled across sites (permute delta-p), centred on 0.",
                    theme = theme(plot.title = element_text(face = "bold", size = 15), plot.caption = element_text(colour = fig_ink$context, hjust = 0))) &
    theme(legend.position = "bottom")
}

fig_enrichment_vs_wdp <- function(celltype_wdp, stage_a_results, policy) {
  one <- function(policy_label) {
    a <- stage_a_results[[policy_label]]$table; w <- celltype_wdp[[policy_label]]$table
    d <- data.frame(cell_type = a$cell_type, enrichment_z = a$z_circular, wdp_z = w$z_w[match(a$cell_type, w$cell_type)],
                    tier = factor(stage_tiers(stage_a_results, policy_label)[a$cell_type], levels = names(fig_tier_colors)),
                    policy = fig_policy_words[[policy_label]])
    d$label <- ifelse(d$tier != "not supported" | abs(d$wdp_z) >= 1.5 | abs(d$enrichment_z) >= 1.5, d$cell_type, NA)
    d
  }
  d <- rbind(one(policy), one(setdiff(c("include", "exclude"), policy)))
  d$policy <- factor(paste("suspect columns", d$policy), levels = unique(paste("suspect columns", d$policy)))
  cor_text <- data.frame(policy = factor(levels(d$policy), levels = levels(d$policy)),
                         r = sapply(levels(d$policy), function(p) with(subset(d, policy == p), cor(enrichment_z, wdp_z))))
  ggplot(d, aes(enrichment_z, wdp_z)) +
    geom_hline(yintercept = 0, colour = fig_ink$axis) + geom_vline(xintercept = 0, colour = fig_ink$axis) +
    geom_hline(yintercept = c(-2, 2), colour = fig_ink$axis, linetype = "dotted") +
    geom_vline(xintercept = c(-2, 2), colour = fig_ink$axis, linetype = "dotted") +
    geom_point(aes(fill = tier), shape = 21, colour = "#0b0b0b", stroke = 0.5, size = 3.4) +
    geom_text_repel(aes(label = label), size = 3.3, colour = fig_ink$secondary, min.segment.length = 0, segment.colour = fig_ink$axis,
                    box.padding = 0.4, na.rm = TRUE, seed = 1) +
    geom_text(data = cor_text, aes(x = -Inf, y = Inf, label = sprintf("r = %.2f", r)), hjust = -0.2, vjust = 1.5, size = 3.6, colour = fig_ink$secondary) +
    scale_fill_manual(values = fig_tier_colors, drop = FALSE, name = "Stage A tier") +
    facet_wrap(~ policy) +
    labs(title = "Scan enrichment and allele-frequency shift are different evidence",
         subtitle = "x: Stage A enrichment (circular-null z). y: W x delta-p slope vs random gene sets (permute-W z). Dotted: z = +/-2",
         x = "Stage A enrichment z (are the genes more temperature-associated?)",
         y = "W x delta-p z (do the alleles shift more with temperature?)") +
    theme_analysis()
}

fig_xylem_measures <- function(xylem_check) {
  focus <- xylem_check$focus
  measure_names <- c(E_z = "Stage A enrichment\n(unsigned)", A_minor_z = "direction A_c\n(minor allele, warm +)",
                     A_tracked_z = "direction A_c\n(tracked allele, warm +)", A_cold_minus_warm_z = "direction A_c\n(grant sign: cold - warm)",
                     wdp_z = "W x delta-p slope\n(minor allele, warm +)")
  long <- do.call(rbind, lapply(names(measure_names), function(m)
    data.frame(cell_type = focus$cell_type, labels = focus$labels, measure = measure_names[[m]], z = focus[[m]])))
  long$measure <- factor(long$measure, levels = measure_names)
  ggplot(subset(long, cell_type == "Xylem"), aes(x = z, y = measure, colour = labels)) +
    annotate("rect", xmin = -2, xmax = 2, ymin = -Inf, ymax = Inf, fill = "#f3f2ee") +
    geom_vline(xintercept = 0, colour = fig_ink$axis) +
    geom_point(size = 3.6, position = position_dodge(width = 0.5)) +
    scale_colour_manual(values = c(deposited = fig_ink$contrast, `marker-corrected` = fig_ink$focus), name = "stem labels") +
    scale_x_continuous(limits = c(-3, 3)) +
    labs(title = "Xylem on every measure: no robust direction",
         subtitle = "z against each measure's own null; shaded band = |z| < 2", x = "z", y = NULL,
         caption = "Suspect columns included (Xylem exists only in stem 37d). Corrected = stem rotation Phloem -> Xylem, Trichome -> Phloem, Xylem -> Trichome.") +
    theme_analysis()
}
