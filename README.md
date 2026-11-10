# Cell-type-partitioned polygenic climate score (Aim 2, single-cell portion)

The project combines the Lee et al. 2025 Arabidopsis single-cell atlas (GSE226097) with GrENE-net LFMM scan statistics for BIO1.

- **Stage A** is an unsigned enrichment test per cell type and acts as a gate.
- **Stage B** is a signed polygenic climate score per plot, computed for the cell types that pass.

## Layout

| Folder | Contents |
|---|---|
| `config.R` | Libraries, paths (local data and the read-only shared drive), every switch, and the label map. Sourced by everything. |
| `R/functions.R` | Shared helpers: tau, pooling, profiles and weights, `require_inputs()`, `save_output()`, `setup_rmd()`. |
| `scripts/` | Numbered stages that compute and **write data**. Each reads only files written by earlier stages. |
| `analysis/` | Numbered Rmds that only **read** stage outputs, explore, and save figures. |
| `figures/` | Figures written by the Rmds, named `<stage>_<chunk label>-N.png`. |
| `data/external/` | Inputs copied from elsewhere: annotation, markers, GrENE-net tables, hapFIRE frequencies. Scripts never write here. |
| `data/intermediate/` | Outputs of scripts 01–09, one subfolder per topic. |
| `data/final/` | Stage A results and Stage B scores. |
| `archive/` | Earlier Rmds, scripts, figures and workspaces; the kmate randswitch data and its data check. |

The shared drive is **read only**. Only `scripts/01_pseudobulk.R` and the raw-object QC chunks read from it, and nothing writes there.

## Run order

Each stage runs on its own once the earlier stages have run, for example `Rscript scripts/05_gea_calibrate.R`. A missing input stops the script with the name of the file it needs.

| Stage | Script (writes data) | Main outputs | Rmd (reads, plots) |
|---|---|---|---|
| 00 | – | – | `00_explore_seurat.Rmd` (exploration; to be archived) |
| 01 | `01_pseudobulk.R` (reads the shared drive; skips existing files) | `intermediate/pseudobulk/*_pb.rds` | QC in `02_atlas_qc.Rmd` |
| 02 | `02_harmonize_normalize.R` | `intermediate/atlas/`: combined atlas, `atlas_normalized.rds`, `gene_annotation.rds` | `02_atlas_qc.Rmd` |
| 03 | `03_tau.R` | `intermediate/tau/tau.rds` | `03_tau_qc.Rmd` |
| 04 | `04_marker_scores.R` | `intermediate/labels/marker_scores.rds` | `04_label_validation.Rmd` |
| 05 | `05_gea_calibrate.R` | `intermediate/grene/gea_calibrated.rds`, `analysed_samples.rds` | `05_gea_qc.Rmd` |
| 06 | `06_celltype_weights.R` | `intermediate/weights/weight_variants.rds` | `06_celltype_weights_qc.Rmd` |
| 07 | `07_gene_lead_snps.R` | `intermediate/gene_snp/gene_stat.rds`, `snp_gene.rds` | (in 08) |
| 08 | `08_stage_a_enrichment.R` | `final/stage_a_results.rds` | `08_stage_a.Rmd` |
| 09 | `09a_lead_rows.R`, then `bash scripts/09b_extract_lead_rows.sh` (about 8.5 min), then `09c_attach_snp_ids.R` | `intermediate/deltas/` (lead-SNP plot frequencies, founder p0, input checks) | (in 10) |
| 10 | `10_stage_b_scores.R` | `final/stage_b_scores_<policy>.rds`, plot and site summary csv | `10_stage_b.Rmd` |
| 11 | – | – | `11_presentation_figures.Rmd` (slide-ready progress figures from stages 02–10, saved as `figures/11_*.png`) |

`bash run_all.sh` runs stages 02–10 in order. Stage 01 and 09b are skipped when their outputs already exist; pass `--rebuild` to force them.

Dependencies: 02 needs 01; 03, 04 and 06 need 02; 07 needs 02 and 05; 08 needs 06 and 07; 09 needs 05 and 07; 10 needs 05, 07, 08 and 09.

## Switches

All switches are in `config.R`. After changing one, rerun every stage downstream of it:

- `suspect_columns_policy`, `pooling_choice`, `weight_definition`: rerun 02 onward.
- `significant_q`, `relaxed_q`, `one_lead_snp_per_block`: rerun 10 only.
- `rebuild_pseudobulk`, `rebuild_atlas`: force stages 01 and 02 to rebuild (or run `REBUILD=TRUE Rscript scripts/01_pseudobulk.R`).
- `run_raw_object_checks`: turns on the slow Rmd chunks that reopen raw Seurat files.

## Data sources

- **Plot allele frequencies:** hapFIRE, un-switched, copied from `grenephase2-analyses/data/` (`PHASE_1_2_COMBINED_hapFIRE_allele_frequency.csv.gz`, `average_seedmix_p0.txt`). The LFMM scan was run on this data.
- **kmate randswitch files:** archived and not used. They flip the counted allele at random per SNP; see `archive/rmd/datacheck_kmate_randswitch_ARCHIVE.Rmd`.
