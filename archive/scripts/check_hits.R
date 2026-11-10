# Score each atlas column (organ|stage|celltype) on the curated Table S1 marker sets.
# Needs from your notebook: norm_counts (genes x columns), meta_keep (aligned to its columns).
library(pheatmap)

ms <- read.csv("external/marker_sets_atlas_labels.csv", stringsAsFactors = FALSE)   # gene, atlas_label, ...
ms <- ms[grepl("^AT[1-5CM]G[0-9]{5}$", ms$gene), ]                          # drops 2 malformed IDs in the table

# Update to match harminzed labels in meta_keep
# ms$atlas_label[which(!ms$atlas_label %in% meta_keep$celltype)] |> unique()
# meta_keep$celltype |> unique()
ms <- ms |> dplyr::mutate(
  atlas_label = dplyr::case_when(
    # atlas_label %in% c("Young_silique","Mature_silique") ~ "Silique",
    atlas_label == "Young_silique" ~ "Young silique",
    atlas_label == "Mature_silique" ~ "Mature silique",
    atlas_label == "Phloem parenchyma" ~ "Phloem",
    atlas_label == "Dividing" ~ "Meristematic",
    atlas_label == "Root stele" ~ "Stele",
    atlas_label == "Embryo radicle" ~ "Meristematic",
    TRUE ~ atlas_label
  )
)


# Keep only genes assigned to exactly one atlas label (the root sheet reuses genes across stages/types)
n_lab <- table(ms$gene)
ms    <- ms[ms$gene %in% names(n_lab)[n_lab == 1], ]
sets  <- split(ms$gene, ms$atlas_label) # genes known to correspond to a particular cell type, per authors supplement

stopifnot(identical(colnames(norm_counts), meta_keep$col))
lc <- log2(norm_counts + 1)
lc <- lc[rowSums(norm_counts >= 1) >= 1, ]                                  # expressed genes only

# z-score each gene across the columns of ITS OWN organ|stage, so organ background is removed
z <- lc
for (i in split(seq_len(ncol(lc)), meta_keep$organ_stage)) {
  m  <- lc[, i, drop = FALSE]
  s  <- apply(m, 1, sd); s[s == 0] <- NA
  z[, i] <- (m - rowMeans(m)) / s
}

# Score = mean within-context z over the set's detected genes (needs >= 3 genes)
n_detected <- sapply(sets, function(g) length(intersect(g, rownames(z))))
score <- sapply(sets, function(g) {
  g <- intersect(g, rownames(z))
  if (length(g) < 3) return(rep(NA_real_, ncol(z)))
  colMeans(z[g, , drop = FALSE], na.rm = TRUE)
})
rownames(score) <- colnames(z)
n_detected

# Test: within each context, does the column carrying a label score highest on that label's set?
rank_tab <- do.call(rbind, lapply(names(sets), function(lab) {
  if (n_detected[[lab]] < 3) return(NULL)
  do.call(rbind, lapply(split(seq_len(nrow(score)), meta_keep$organ_stage), function(i) {
    if (length(i) < 3 || !lab %in% meta_keep$celltype[i]) return(NULL)
    s <- setNames(score[i, lab], meta_keep$celltype[i])
    data.frame(set = lab, context = meta_keep$organ_stage[i[1]], n_genes = n_detected[[lab]],
               rank_of_own = rank(-s, ties.method = "min")[[lab]], n_cols = length(i))
  }))
}))
rank_tab                                              # rank 1 = own column is the top scorer
mean(rank_tab$rank_of_own == 1)                       # overall hit rate
tapply(rank_tab$rank_of_own == 1, rank_tab$set, mean) # by set

# Rank Tab 2: 
rank_tab <- do.call(rbind, lapply(names(sets), function(lab) {
  if (n_detected[[lab]] < 3) return(NULL)
  do.call(rbind, lapply(split(seq_len(nrow(score)), meta_keep$organ_stage), function(i) {
    if (length(i) < 3 || !lab %in% meta_keep$celltype[i]) return(NULL)
    s <- setNames(score[i, lab], meta_keep$celltype[i])
    data.frame(set = lab, context = meta_keep$organ_stage[i[1]], n_genes = n_detected[[lab]],
               rank_of_own = rank(-s, ties.method = "min")[[lab]], n_cols = length(i),
               winner = names(which.max(s)), own_z = round(s[[lab]], 2), winner_z = round(max(s), 2))
  }))
}))
# Find winners
subset(rank_tab, rank_of_own > 1) |> View()

# Picture: sets (rows) x atlas columns, grouped by context
ord <- order(meta_keep$organ_stage, meta_keep$celltype)
ann <- data.frame(context = meta_keep$organ_stage, celltype = meta_keep$celltype,
                  row.names = colnames(z))
pheatmap(t(score[ord, ]), annotation_col = ann[ord, ], cluster_rows = FALSE, cluster_cols = FALSE,
         show_colnames = FALSE, gaps_col = cumsum(table(meta_keep$organ_stage[ord])))


# RESULT: indication of non-random shuffling of some labels

score_t <- t(score)                       # sets x columns
stopifnot(identical(colnames(score_t), colnames(z)))

ctx <- meta_keep$organ_stage
lab <- meta_keep$celltype

# Sanity checks: how many labels have a matching set?
table(unique(lab) %in% rownames(score_t))
setdiff(unique(lab), rownames(score_t))   # labels with no set (expected: Anther, Pollen if <3 genes, etc.)
# 18 of 23 labels have a scoreable set. The 5 without one (Developing ovule, Dividing, Embryo radicle, Embryo/abaxial leaf primordia, Silique seed) have no usable marker set, so they are silently excluded from the test.

# Permutation test: 
rank_stat <- function(S, ctx, lab, perm = FALSE) {
  rk <- numeric(0)
  for (cx in unique(ctx)) {
    cols <- which(ctx == cx)
    labs <- if (perm) sample(lab[cols]) else lab[cols]
    for (j in seq_along(cols)) {
      st <- labs[j]
      if (!st %in% rownames(S)) next
      v <- S[st, cols]
      if (is.na(v[j])) next
      rk <- c(rk, rank(-v, ties.method = "min", na.last = "keep")[j] / sum(!is.na(v)))
    }
  }
  stopifnot(length(rk) > 0)
  mean(rk)
}

obs  <- rank_stat(score_t, ctx, lab)
null <- replicate(10000, rank_stat(score_t, ctx, lab, perm = TRUE))
c(observed = obs, null_mean = mean(null), p = mean(null <= obs))
# Mean normalized rank is 0.445 vs. 0.587 under the null. The null sits above 0.5 because rank/n averages (n+1)/(2n) for a random column. 
# Your labels rank their own set better than shuffled labels in all 10,000 permutations.

# P-value
(1 + sum(null <= obs)) / (1 + length(null))

# It shows the labels are not random, not that they are mostly right. 
# For perfect labels the observed value would be near 1/n (roughly 0.15–0.25 across your 4–9 column contexts). 
# 0.445 is far from that. Part of the gap is expected, because within-family confusions, small sets, and leaf/root-derived markers all pull the rank up even when labels are correct. So don’t read it as an error rate.
# It pools all contexts. A few good contexts can carry the whole test while others sit at chance or worse. That’s why the next step matters.

# Per-context results
per_ctx <- do.call(rbind, lapply(unique(ctx), function(cx) {
  i  <- which(ctx == cx)
  o  <- tryCatch(rank_stat(score_t[, i, drop = FALSE], ctx[i], lab[i]), error = function(e) NA)
  nl <- replicate(2000, tryCatch(rank_stat(score_t[, i, drop = FALSE], ctx[i], lab[i], perm = TRUE),
                                 error = function(e) NA))
  data.frame(context = cx, n_cols = length(i), observed = o,
             null_mean = mean(nl, na.rm = TRUE),
             p = (1 + sum(nl <= o, na.rm = TRUE)) / (1 + sum(!is.na(nl))))
}))
per_ctx[order(per_ctx$p), ]

# Seven of ten contexts look better than shuffled labels, while stem and seedling 3d look worse than random.


