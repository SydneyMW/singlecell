# =============================================================================
# config.R -- sourced by every script in scripts/ and every Rmd in analysis/
#   source(here::here("config.R"))
# Holds: libraries, paths (local data + read-only shared drive), switches, label map.
# Change a decision here, then rerun the stages downstream of it.
# =============================================================================

suppressPackageStartupMessages({
  library(here)
  library(data.table)
  library(Matrix)
})
# Loaded only where needed (slow to attach): Seurat (stage 01, raw-object QC), GenomicFeatures + txdbmaker
# (stage 02), pheatmap / flextable (Rmds), dplyr (stage 04), clue (optional, 04 Rmd).

# ---- Paths ------------------------------------------------------------------
# Shared drive: READ ONLY. Never write here. Only the raw Seurat atlas files are read from it.
drive_root    <- "/Users/sydneywoods/Library/CloudStorage/GoogleDrive-sydney_woods@berkeley.edu/Shared drives/MOI-LAB/PROJECTS/grenenet/GrENE-net_PHASE2/grenephase2-analyses"
dir_atlas_raw <- file.path(drive_root, "data-external", "lee_et_al_2025_single_cell_atlas")

# Data root: "box" (default; Box Drive, so the laptop doesn't fill up) or "local" (./data, faster).
# Set here, or per session from the shell: DATA_LOCATION=local Rscript scripts/05_gea_calibrate.R
# PROJECT_DATA_BOX comes from ~/.Renviron (machine-level); each repo gets its own subfolder named after the repo.
data_location <- Sys.getenv("DATA_LOCATION", "box")
data_roots <- list(local = here("data"),
                   box   = file.path(Sys.getenv("PROJECT_DATA_BOX"), basename(here())))
if (!data_location %in% names(data_roots)) stop("DATA_LOCATION must be 'box' or 'local', not '", data_location, "'")
if (data_location == "box") {
  if (Sys.getenv("PROJECT_DATA_BOX") == "") stop("PROJECT_DATA_BOX is not set: add it to ~/.Renviron (see README) or use DATA_LOCATION=local")
  if (!dir.exists(data_roots$box)) stop("Box data folder not found: ", data_roots$box, "\nIs Box Drive running? Or use DATA_LOCATION=local")
}
dir_data         <- data_roots[[data_location]]
dir_archive_data <- file.path(switch(data_location, box = dir_data, local = here()), "archive", "data")   # archived inputs (kmate)
dir_external     <- file.path(dir_data, "external")       # inputs copied from elsewhere; scripts never write here
dir_intermediate <- file.path(dir_data, "intermediate")   # written by scripts/01-09
dir_final        <- file.path(dir_data, "final")          # written by scripts/08 and 10
dir_figures      <- here("figures")                       # written by analysis/*.Rmd, prefixed by stage number

paths <- list(
  # external inputs
  gtf               = file.path(dir_external, "annotation", "Araport11_GTF_genes_transposons.20241001.gtf"),
  marker_csv        = file.path(dir_external, "markers", "marker_sets_atlas_labels.csv"),
  gea               = file.path(dir_external, "grene", "lfmm_bio1_k16_results_with_effect_sizes.csv"),
  grene_samples     = file.path(dir_external, "grene", "merged_samples_data.csv"),       # one row per site, generation, plot
  grene_raw_samples = file.path(dir_external, "grene", "samples_data.csv"),              # one row per sampling date
  site_climate      = file.path(dir_external, "grene", "bioclimvars_experimental_sites_era5.csv"),
  lfmm_sample_ids   = file.path(dir_external, "grene", "lfmm_sample_ids.txt"),           # optional
  ld_pruned_wide    = file.path(dir_external, "grene", "allele_frequencies_5years_wide_LDpruned.rda"),  # object p_ld_wide
  hapfire_freq      = file.path(dir_external, "hapfire", "PHASE_1_2_COMBINED_hapFIRE_allele_frequency.csv.gz"),
  hapfire_p0        = file.path(dir_external, "hapfire", "average_seedmix_p0.txt"),

  # 01 pseudobulk
  pseudobulk_dir    = file.path(dir_intermediate, "pseudobulk"),
  # 02 harmonize + normalize
  atlas_union       = file.path(dir_intermediate, "atlas", "atlas_pseudobulk_all_union.rds"),
  atlas_intersect   = file.path(dir_intermediate, "atlas", "atlas_pseudobulk_all_intersect.rds"),
  atlas_normalized  = file.path(dir_intermediate, "atlas", "atlas_normalized.rds"),
  gene_annotation   = file.path(dir_intermediate, "atlas", "gene_annotation.rds"),
  # 03 tau
  tau               = file.path(dir_intermediate, "tau", "tau.rds"),
  # 04 marker scores
  marker_scores     = file.path(dir_intermediate, "labels", "marker_scores.rds"),
  # 05 GEA
  gea_calibrated    = file.path(dir_intermediate, "grene", "gea_calibrated.rds"),
  analysed_samples  = file.path(dir_intermediate, "grene", "analysed_samples.rds"),
  # 06 weights
  weight_variants   = file.path(dir_intermediate, "weights", "weight_variants.rds"),
  # 07 gene -> lead SNP
  gene_stat         = file.path(dir_intermediate, "gene_snp", "gene_stat.rds"),
  gene_stat_window  = file.path(dir_intermediate, "gene_snp", "gene_stat_window.rds"),   # 07b: sliding-window S_g (alternative)
  snp_gene          = file.path(dir_intermediate, "gene_snp", "snp_gene.rds"),
  # 08 Stage A
  stage_a           = file.path(dir_final, "stage_a_results.rds"),
  stage_a_window    = file.path(dir_final, "stage_a_results_window.rds"),    # 08 with STAGE_A_STAT=window (alternative)
  celltype_direction = file.path(dir_final, "celltype_direction.rds"),   # 08b: signed cell-type summary A_c
  # 09 allele frequencies
  lead_rows         = file.path(dir_intermediate, "deltas", "lead_rows_hapfire.txt"),
  plot_samples      = file.path(dir_intermediate, "deltas", "plot_samples.txt"),
  founder_freq      = file.path(dir_intermediate, "deltas", "founder_allele_freq.csv"),
  extracted_freq    = file.path(dir_intermediate, "deltas", "lead_rows_plot_freq_hapfire.csv"),
  lead_snp_freq     = file.path(dir_intermediate, "deltas", "lfmm_allele_freq_lead_snps.csv"),
  freq_checks       = file.path(dir_intermediate, "deltas", "frequency_input_checks.rds"),
  # 10 Stage B (policy appended to the file name)
  stage_b_prefix    = file.path(dir_final, "stage_b")
)

# ---- Switches: atlas (stages 01-03) -------------------------------------------
# The two rebuild switches can also be set from the shell: REBUILD=TRUE Rscript scripts/01_pseudobulk.R
rebuild_pseudobulk    <- as.logical(Sys.getenv("REBUILD", "FALSE"))   # TRUE: rerun stage 01 from the raw Seurat files (slow; reads the shared drive)
rebuild_atlas         <- as.logical(Sys.getenv("REBUILD", "FALSE"))   # TRUE: rerun label harmonization and the combined atlas in stage 02
run_raw_object_checks <- FALSE    # TRUE: Rmd chunks that reopen raw Seurat files (02 and 04 QC; slow)
atlas_choice          <- "union"  # "union" (zero-fill genes missing from a file) or "intersect"
normalization         <- "tpm"    # "tpm" or "cpm": feeds tau and the QC checks
LABEL_COLUMN          <- "CellType"
minimum_cells_per_column <- 50    # an organ|stage|cell type column needs this many nuclei

# ---- Switches: cell-type analysis (stages 04-08) ------------------------------
# Run the stage 04 label checks with "include" (they test the suspect columns themselves).
suspect_columns_policy     <- "include"          # "include" or "exclude" the suspect columns below
pooling_choice             <- "mean_tpm"         # "mean_tpm" or "summed_counts"
weight_definition          <- "share_times_tau"  # "share_times_tau" or "hard_cutoff"
hard_tau_cutoff            <- 0.8
minimum_expression_tpm     <- 1                  # a gene needs this TPM in some cell type to get a weight
minimum_cells_per_celltype <- 100                # cell types with fewer nuclei (summed over kept columns) are dropped

# Columns whose labels failed validation in stage 04 (organ|stage|cell type)
suspect_column_names <- c("stem|37d|Trichome", "stem|37d|Xylem", "stem|37d|Cambium",
                          "seedling|3d|Trichoblast", "seedling|3d|Phloem",
                          "flower|42d|Pollen", "flower|42d|Tapetum")
suspect_contexts <- c("flower|42d", "stem|37d", "seedling|3d")   # contexts with the weakest label support

# ---- Switches: GEA and Stage A (stages 05-08) ---------------------------------
gene_flank_bp  <- 1000L    # SNPs within the gene body +/- this many bp count for the gene
n_permutations <- 10000
stage_a_seed   <- 2026
snp_window_genes <- 3500   # 07b: genes in the sliding SNP-count window for the alternative S_g (about one decile)

# ---- Switches: Stage B (stages 09-10) -----------------------------------------
stage_a_policy         <- suspect_columns_policy  # which Stage A table to use
significant_q          <- 0.05    # strict rule: q at or below this under BOTH nulls
relaxed_q              <- 0.25    # relaxed rule (try 0.20)
one_lead_snp_per_block <- TRUE    # one lead SNP per LD block, block weight split across its genes
allele_freq_is_delta   <- FALSE   # TRUE if the frequency file already holds delta p

stopifnot(suspect_columns_policy %in% c("include", "exclude"),
          pooling_choice %in% c("mean_tpm", "summed_counts"),
          weight_definition %in% c("share_times_tau", "hard_cutoff"),
          atlas_choice %in% c("union", "intersect"),
          normalization %in% c("tpm", "cpm"),
          relaxed_q >= significant_q)

# ---- Label harmonization (stage 02; also used by the raw-object QC) -----------
label_map <- c(
  # Formatting
  "Seed_coat"                      = "Seed coat",
  "Unknown"                        = "Unannotated",
  "Epidermal"                      = "Epidermis",
  # Silique labels all come from a single-stage file; kept separate for now
  "Seed_(silique)"                 = "Silique seed",    # OPTION: "Silique"
  "Mature_silique"                 = "Mature silique",  # OPTION: "Silique"
  "Young_silique"                  = "Young silique",   # OPTION: "Silique"
  # Both appear in seed_125d; aggregated
  "Mesophyll (seed cotyledons)"    = "Mesophyll",
  # Stele and root stele
  "Root stele"                     = "Stele",
  # Both appear in flower; aggregated
  "Gynoecium and developing ovule" = "Developing ovule",
  # Both appear in seedling_3d; aggregated
  "Phloem parenchyma"              = "Phloem",
  # "Dividing" appears in seed and seedling files. OPTION: "Meristematic"
  "Dividing"                       = "Dividing",
  # "Embryo radicle" is a preliminary root and "Embryo, abaxial leaf primordia" a leaf primordium (option: Meristematic).
  "Embryo radicle "                = "Embryo radicle",   # note the trailing space in the raw label
  "Embryo radicle"                 = "Embryo radicle",
  "Embryo, abaxial leaf primordia" = "Embryo, abaxial leaf primordia"
)

source(here("R", "functions.R"))
source(here("R", "figures.R"))   # plotting functions shared by the Rmds
