# =============================================================================
# R/functions.R -- helper functions shared by scripts and Rmds (sourced by config.R)
# Every function takes its inputs as arguments; none reads global objects.
# =============================================================================

# ---- Pipeline plumbing ---------------------------------------------------------

# Stop with a clear message if an input made by an earlier stage is missing.
require_inputs <- function(...) {
  inputs <- c(...)
  missing <- inputs[!file.exists(inputs)]
  if (length(missing) > 0) {
    stop("Missing input(s); run the stage that writes them first (see README.md):\n  ",
         paste(sub(paste0("^", here::here(), "/"), "", missing), collapse = "\n  "), call. = FALSE)
  }
  invisible(TRUE)
}

# Save an R object, creating its folder, and say where it went.
save_output <- function(object, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  if (grepl("\\.csv$", path)) fwrite(object, path) else saveRDS(object, path)
  message("Wrote ", sub(paste0("^", here::here(), "/"), "", path))
  invisible(path)
}

# knitr options for an analysis Rmd: every figure is saved to figures/ with the stage prefix and the chunk
# label as its name, e.g. figures/05_lambda_by_chromosome.png. Only a chunk that draws several figures keeps
# knitr's -1, -2, ... suffixes (e.g. figures/02_qc_column_correlation_heatmaps-2.png).
drop_single_figure_suffix <- function(path, options) {
  if (!identical(as.integer(options$fig.num), 1L)) return(path)
  renamed <- sub("-1(\\.[A-Za-z]+)$", "\\1", path)
  if (renamed != path && file.rename(path, renamed)) renamed else path
}
setup_rmd <- function(stage_prefix) {
  dir.create(dir_figures, showWarnings = FALSE)
  knitr::opts_chunk$set(echo = TRUE, fig.path = file.path(dir_figures, paste0(stage_prefix, "_")), dev = "png", dpi = 150,
                        fig.process = drop_single_figure_suffix)
}

# ---- Atlas files and Seurat objects ----------------------------------------------

# Parse "GSE226097_seedling_6d_230221.rds" -> organ = seedling, stage = 6d, release = 230221.
# Flower, silique and stem file names carry no stage; the paper gives stem 37 d, flower 42 d, silique 47 d.
parse_name <- function(file_path) {
  parts <- strsplit(sub("(_pb)?\\.rds$", "", basename(file_path)), "_")[[1]]
  parts <- parts[-1]                                  # drop GSE226097
  release <- tail(parts, 1)
  middle  <- head(parts, -1)
  organ   <- middle[1]
  stage <- if (length(middle) > 1) {
    middle[2]
  } else if (organ == "stem") {
    "37d"
  } else if (organ == "flower") {
    "42d"
  } else if (organ == "silique") {
    "47d"
  } else {
    "NA"
  }
  list(organ = organ, stage = stage, release = release)
}

# List the raw Seurat files on the shared drive (read only).
list_atlas_files <- function(directory = dir_atlas_raw) {
  list.files(directory, pattern = "^GSE226097_.*\\.rds$", full.names = TRUE)
}

# Read one Seurat object and its raw RNA counts (Seurat v5 uses layer=, v4 uses slot=).
read_seurat_counts <- function(file_path) {
  suppressPackageStartupMessages(library(Seurat))
  seurat_object <- readRDS(file_path)
  counts <- tryCatch(GetAssayData(seurat_object, assay = "RNA", layer = "counts"),
                     error = function(e) GetAssayData(seurat_object, assay = "RNA", slot = "counts"))
  list(seurat_object = seurat_object, counts = counts)
}

# Apply label_map to a vector of raw labels.
harmonize_label_vector <- function(labels, label_map) {
  labels <- trimws(as.character(labels))
  is_mapped <- labels %in% names(label_map)
  labels[is_mapped] <- unname(label_map[labels[is_mapped]])
  labels
}

# ---- Matrix helpers ----------------------------------------------------------------

# Average the normalized columns that share a group label (unweighted mean of columns).
pool_columns_by_group <- function(normalized_matrix, group_labels) {
  group_labels <- factor(group_labels)
  indicator <- Matrix::sparseMatrix(i = seq_along(group_labels), j = as.integer(group_labels), x = 1,
                                    dims = c(length(group_labels), nlevels(group_labels)),
                                    dimnames = list(colnames(normalized_matrix), levels(group_labels)))
  indicator <- t(t(indicator) / Matrix::colSums(indicator))
  as.matrix(normalized_matrix %*% indicator)
}

# Sum (not average) the columns that share a group label. Input is a genes x columns count matrix.
sum_columns_by_group <- function(count_matrix, group_labels) {
  group_labels <- factor(group_labels)
  indicator <- Matrix::sparseMatrix(i = seq_along(group_labels), j = as.integer(group_labels), x = 1,
                                    dims = c(length(group_labels), nlevels(group_labels)),
                                    dimnames = list(colnames(count_matrix), levels(group_labels)))
  as.matrix(count_matrix %*% indicator)
}

# TPM from a genes x columns count matrix and a named gene-length vector (bp).
counts_to_tpm <- function(count_matrix, gene_length) {
  aligned_length <- gene_length[rownames(count_matrix)]
  stopifnot(!anyNA(aligned_length), all(aligned_length > 0))
  reads_per_kilobase <- as.matrix(count_matrix) / (aligned_length / 1e3)
  t(t(reads_per_kilobase) / colSums(reads_per_kilobase)) * 1e6
}

# ---- Tau ------------------------------------------------------------------------------

# Cell-type specificity index (Yanai et al. 2005): 0 = ubiquitous, 1 = specific to one column.
# Input is a numeric vector of (log-scale) expression across cell types.
calculate_tau <- function(expression_values) {
  if (max(expression_values) == 0) return(NA_real_)
  sum(1 - expression_values / max(expression_values)) / (length(expression_values) - 1)
}

# ---- Cell-type profiles and weights (stage 06; also used by its Rmd) ---------------------

# Column names used under a policy: base filter, optionally without the suspect columns,
# then cell types with enough nuclei.
columns_for_policy <- function(column_metadata, policy = c("include", "exclude"),
                               suspect_names = suspect_column_names,
                               minimum_cells = minimum_cells_per_celltype) {
  policy <- match.arg(policy)
  selected <- column_metadata[column_metadata$base_keep, ]
  if (policy == "exclude") selected <- selected[!(selected$column_name %in% suspect_names), ]
  nuclei_per_celltype <- tapply(selected$n_cells, selected$celltype, sum)
  celltypes_to_keep <- names(nuclei_per_celltype)[nuclei_per_celltype >= minimum_cells]
  selected$column_name[selected$celltype %in% celltypes_to_keep]
}

# One TPM profile per cell type (genes x cell types)
build_celltype_profile <- function(column_names, pooling = c("mean_tpm", "summed_counts"),
                                   column_metadata, tpm, raw_counts, gene_length) {
  pooling <- match.arg(pooling)
  group_labels <- column_metadata$celltype[match(column_names, column_metadata$column_name)]
  if (pooling == "mean_tpm") {
    return(pool_columns_by_group(tpm[, column_names, drop = FALSE], group_labels))
  }
  summed_counts <- sum_columns_by_group(as.matrix(raw_counts[, column_names, drop = FALSE]), group_labels)
  counts_to_tpm(summed_counts, gene_length)
}

# Mean over contexts of the tau computed inside each context (only contexts with enough cell types)
tau_within_context_mean <- function(column_names, column_metadata, tpm, minimum_celltypes_in_context = 4) {
  selected <- column_metadata[match(column_names, column_metadata$column_name), ]
  columns_by_context <- split(selected$column_name, selected$context)
  columns_by_context <- columns_by_context[lengths(columns_by_context) >= minimum_celltypes_in_context]
  tau_by_context <- sapply(columns_by_context, function(context_columns) {
    apply(log2(tpm[, context_columns, drop = FALSE] + 1), 1, calculate_tau)
  })
  tau_mean <- rowMeans(tau_by_context, na.rm = TRUE)
  tau_mean[is.nan(tau_mean)] <- NA_real_
  tau_mean
}

# Weight matrix (genes x cell types) from a profile and a tau vector
build_gene_weights <- function(expression_matrix, tau_vector, weight_type = weight_definition,
                               minimum_tpm = minimum_expression_tpm, tau_cutoff = hard_tau_cutoff) {
  stopifnot(identical(rownames(expression_matrix), names(tau_vector)))
  maximum_expression <- apply(expression_matrix, 1, max)
  gene_ok <- !is.na(tau_vector) & maximum_expression >= minimum_tpm
  top_celltype <- colnames(expression_matrix)[max.col(expression_matrix, ties.method = "first")]
  names(top_celltype) <- rownames(expression_matrix)

  if (weight_type == "share_times_tau") {
    expression_share <- expression_matrix / pmax(rowSums(expression_matrix), 1e-12)
    weights <- expression_share * tau_vector                      # one tau per gene, recycled down each column
  } else if (weight_type == "hard_cutoff") {
    weights <- matrix(0, nrow(expression_matrix), ncol(expression_matrix), dimnames = dimnames(expression_matrix))
    weights[cbind(seq_len(nrow(weights)), match(top_celltype, colnames(weights)))] <- as.numeric(!is.na(tau_vector) & tau_vector >= tau_cutoff)
  } else {
    stop("weight_type must be 'share_times_tau' or 'hard_cutoff'")
  }
  weights[!gene_ok, ] <- 0
  weights[is.na(weights)] <- 0
  list(weights = weights, gene_ok = gene_ok, top_celltype = top_celltype)
}

# Everything for one policy and pooling method
build_cell_type_weights <- function(policy, pooling, column_metadata, tpm, raw_counts, gene_length,
                                    weight_type = weight_definition) {
  column_names <- columns_for_policy(column_metadata, policy)
  profile <- build_celltype_profile(column_names, pooling, column_metadata, tpm, raw_counts, gene_length)
  tau <- apply(log2(profile + 1), 1, calculate_tau)
  c(list(policy = policy, pooling = pooling, columns = column_names, profile = profile, tau = tau),
    build_gene_weights(profile, tau, weight_type))
}

# ---- Temperature colour scale (all score-vs-BIO1 figures) -------------------------------------
# Cold (blue) -> mid (grey) -> warm (red), on the range of site BIO1 in the analysed plots (about 6-22 C).
bio1_colours <- c("#2a78d6", "#898781", "#e34948")

# ggplot: fill scale for points drawn with shape = 21 and aes(fill = bio1)
scale_fill_bio1 <- function(name = "site BIO1 (C)", limits = NULL, ...) {
  ggplot2::scale_fill_gradientn(colours = bio1_colours, name = name, limits = limits,
                                guide = ggplot2::guide_colourbar(barwidth = grid::unit(9, "lines"), barheight = grid::unit(0.5, "lines")), ...)
}

# base R: one colour per BIO1 value, on a fixed range so all panels share the mapping
bio1_to_colour <- function(bio1, limits = range(bio1, na.rm = TRUE), n = 100) {
  ramp <- grDevices::colorRampPalette(bio1_colours)(n)
  ramp[pmin(n, pmax(1, 1 + floor((bio1 - limits[1]) / diff(limits) * (n - 1))))]
}
