# Cell type-climate enrichment (CCE) and the cell type-resolved climate association (CCA) score (Aim 2, single-cell portion)

The project combines the Lee et al. 2025 Arabidopsis single-cell atlas (GSE226097) with GrENE-net LFMM scan statistics for BIO1.

- **Primary result, Stage A:** the **cell type-climate enrichment score** $`\mathrm{CCE}_c`$, an unsigned enrichment test per cell type: which cell types' genes are enriched for temperature association? Its direction counterpart is $`A_c`$.
- **Exploratory, Stage B:** a signed CCA score per plot, computed for the cell types that pass Stage A. In-sample it is descriptive (z was fitted on the same plots); its intended use is scoring populations not used in the scan.

## Score calculation

The core formulas are summarized below. Two documents go further:
- [docs/FORMULAS.md](docs/FORMULAS.md): every formula with its components, construction, interpretation and design choices.
- [docs/ANALYSIS_SUMMARY.md](docs/ANALYSIS_SUMMARY.md): the analyses and results, with figures.

### Step 1: Cell-type weights (`scripts/06_celltype_weights.R`)

```math
W_{gc} = \tau_g \times \frac{x_{gc}}{\sum_{c'} x_{gc'}}
```

where

- $`W_{gc}`$: weight of gene $`g`$ for cell type $`c`$, between 0 and 1. Because the shares sum to 1, $`\sum_c W_{gc} = \tau_g`$: tau sets a gene's total weight, and the share splits it among cell types.
- $`\tau_g`$: tau of gene $`g`$, its specificity across cell types (defined below). 0 means evenly expressed; 1 means expressed in one cell type only.
- $`x_{gc}`$: expression of gene $`g`$ in cell type $`c`$ (TPM), the mean of the kept organ|stage columns of that cell type (`pooling_choice = "mean_tpm"`).
- $`\sum_{c'} x_{gc'}`$: the gene's total expression over all cell types $`c'`$, so $`x_{gc}`$ divided by it is the share of the gene's expression in cell type $`c`$.

Tau (Yanai et al. 2005):

```math
y_{gc} = \log_2(x_{gc} + 1), \qquad \hat{y}_{gc} = \frac{y_{gc}}{\max_{c'} y_{gc'}}, \qquad \tau_g = \frac{\sum_{c=1}^{n_{ci}} \left(1 - \hat{y}_{gc}\right)}{n_{ci} - 1}
```

where

- $`y_{gc}`$: cell-type expression, the log-scale expression of gene $`g`$ in cell type $`c`$.
- $`\hat{y}_{gc}`$: scaled expression, $`y_{gc}`$ divided by the gene's maximum over cell types, so the gene's top cell type is 1.
- $`n_{ci}`$: number of cell types in the profile (23 with the suspect columns included, 17 without).
- $`\tau_g`$: cell-type specificity, between 0 and 1; set to missing when the gene has no expression ($`\max_{c'} y_{gc'} = 0`$).
- A gene receives a weight only if its maximum TPM in some cell type is at least 1 (`minimum_expression_tpm`). Otherwise $`W_{gc} = 0`$.

### Step 2: Gene association with temperature (`scripts/05_gea_calibrate.R`, `scripts/07_gene_lead_snps.R`)

For SNP $`i`$ with LFMM p-value $`p_i`$ and effect size $`\beta_i`$, the signed, calibrated z-score is

```math
z_i = \mathrm{sign}(\beta_i)\, \Phi^{-1}\!\left(1 - \frac{p_i}{2}\right), \qquad \lambda = \frac{\mathrm{median}_i\left(z_i^2\right)}{0.455}, \qquad z_i^{\mathrm{cal}} = \frac{z_i}{\sqrt{\lambda}}
```

For gene $`g`$, take its lead SNP and rank it among genes with a similar number of SNPs:

```math
L_g = \max_{i \in g} \left| z_i^{\mathrm{cal}} \right|, \qquad S_g = \frac{\text{rank of } L_g \text{ within its SNP-count group}}{\text{number of genes in that group}}
```

where

- $`p_i`$: raw LFMM p-value for SNP $`i`$ (floored at $`10^{-300}`$).
- $`\beta_i`$: LFMM effect size, the change in allele frequency per 1 SD of BIO1; its sign refers to the tracked allele.
- $`\Phi^{-1}`$: inverse of the standard normal distribution function.
- $`\lambda`$: genome-wide inflation factor (2.09 in the BIO1 scan); 0.455 is the median of a $`\chi^2_1`$ distribution.
- $`z_i^{\mathrm{cal}}`$: calibrated z-score; positive means the tracked allele rose at warmer sites.
- $`i \in g`$: SNPs within gene $`g`$'s body plus or minus 1 kb (`gene_flank_bp`).
- $`L_g`$: strength of gene $`g`$'s lead SNP (the SNP with the largest $`|z^{\mathrm{cal}}|`$).
- $`S_g`$: association percentile of gene $`g`$, from 0 to 1 (0.5 is an average gene). The SNP-count groups are the deciles of SNPs per gene; ties get the average rank.

### Step 3: Cell type-climate enrichment (CCE) score, Stage A, primary result (`scripts/08_stage_a_enrichment.R`)

```math
\mathrm{CCE}_c = \frac{\sum_g W_{gc}\, S_g}{\sum_g W_{gc}}
```

where

- $`\mathrm{CCE}_c`$: the cell type-climate enrichment score (Stage A statistic) for cell type $`c`$, a weighted mean percentile; 0.5 means no enrichment.
- $`W_{gc}`$: gene weight from Step 1.
- $`S_g`$: gene association percentile from Step 2.
- $`\sum_g`$: sum over all genes that have both a weight and at least one mapped SNP.
- $`\sum_g W_{gc}`$: total weight, so $`\mathrm{CCE}_c`$ is comparable between cell types with different numbers of genes.

**Permutation p-values and Benjamini–Hochberg correction.** With $`B = 10{,}000`$ permutations, $`\mathrm{CCE}_c^{(b)}`$ is the statistic recomputed after permutation $`b`$. The weights are held fixed and the $`S_g`$ values are moved in one of two ways:

- **matched null:** shuffled within quartiles of the gene's maximum expression across cell types;
- **circular null:** the genome-ordered vector is rotated by a random offset, which keeps local LD and tandem-gene correlation intact.

```math
p_c = \frac{1 + \#\left\{ b : \mathrm{CCE}_c^{(b)} \ge \mathrm{CCE}_c \right\}}{B + 1}
```

Separately for each null, sort the $`m`$ p-values as $`p_{(1)} \le \dots \le p_{(m)}`$ and compute

```math
q_{(k)} = \min\!\left(1,\; \min_{j \ge k} \frac{m}{j}\, p_{(j)}\right)
```

where

- $`p_c`$: one-sided empirical p-value for cell type $`c`$; the smallest possible value is $`1/(B+1)`$.
- $`\#\{\cdot\}`$: number of permutations satisfying the condition.
- $`m`$: number of cell types tested (23 with the suspect columns included, 17 without).
- $`q_{(k)}`$: Benjamini–Hochberg adjusted value of the $`k`$-th smallest p-value.

A cell type passes Stage A if $`q \le 0.05`$ under **both** nulls (`significant_q`). A relaxed, exploratory set uses $`q \le 0.25`$ under both (`relaxed_q`). Only selected cell types are carried into Stage B; $`\mathrm{CCE}_c`$ itself does not appear in the Stage B formula.

### Step 3b: Cell-type direction, no $`\Delta p`$, secondary (`scripts/08b_celltype_direction.R`)

The grant's per-cell-type score is the Stage B numerator without the allele-frequency change, so it gives one number per cell type rather than one per plot:

```math
A_c = \frac{\sum_g W_{gc}\, z^{\mathrm{minor}}_g}{\sum_g W_{gc}}, \qquad z^{\mathrm{minor}}_g = \begin{cases} z_g & p^0_g < 0.5 \\ -z_g & p^0_g \ge 0.5 \end{cases}
```

where

- $`A_c`$: weighted mean signed association of cell type $`c`$'s genes; $`A_c > 0`$ means the rarer alleles in those genes tend to rise at warmer sites.
- $`z^{\mathrm{minor}}_g`$: calibrated z of gene $`g`$'s lead SNP, oriented to the allele that is minor in the founders. The files' tracked allele is the founder minor allele at 82.7% of lead SNPs, and the sign of z follows that coding, so this orientation gives every SNP the same meaning. The as-tracked version ($`z_g`$ as given) is kept as `A_tracked`.
- $`p^0_g`$: founder (seed mix) frequency of the tracked allele.
- $`W_{gc}`$, $`\sum_g`$: as in Step 3 (same genes and weights as Stage A).
- **Baseline:** minor alleles tend to rise at warmer sites genome-wide, so the genome-wide weighted $`A`$ is about 0.34, not 0. Each $`A_c`$ is tested against its own null.
- **Test:** the two Stage A nulls (matched and circular), but two-sided because $`A_c`$ is signed: $`p_c = \left(1 + \#\{ b : |A_c^{(b)} - \bar{A}_c| \ge |A_c - \bar{A}_c| \}\right) / (B + 1)`$, where $`\bar{A}_c`$ is the null mean, then BH per null.

### Step 4: CCA score, Stage B, exploratory (`scripts/10_stage_b_scores.R`)

For cell type $`c`$ and plot $`j`$:

```math
\mathrm{CCA}_{j,c} = \frac{\sum_g W'_{gc}\, z_g\, \Delta p_{jg}}{\sum_g W'_{gc}}, \qquad \Delta p_{jg} = p_{jg} - p^0_g, \qquad W'_{gc} = \frac{W_{gc}}{n_{b(g)}}
```

where

- $`\mathrm{CCA}_{j,c}`$: Stage B score of plot $`j`$ for cell type $`c`$, computed for the cell types selected by Stage A.
- $`W_{gc}`$: gene weight from Step 1.
- $`W'_{gc}`$: weight after splitting each LD block's weight across its genes (`one_lead_snp_per_block = TRUE`). $`b(g)`$ is the LD block of gene $`g`$'s lead SNP, and $`n_{b(g)}`$ is the number of genes whose lead SNP falls in that block.
- $`z_g`$: signed calibrated z-score of the lead SNP, oriented to the tracked allele (the grant's $`S_{\text{cold-warm}}`$). With one lead SNP per block, every gene in a block uses the block's strongest lead SNP.
- $`\Delta p_{jg}`$: change in frequency of the tracked allele at that SNP in plot $`j`$ from the founders, which is the LFMM response. $`p_{jg}`$ is the observed frequency in the plot's last sequenced generation (un-switched hapFIRE frequencies) and $`p^0_g`$ the founder (seed mix) frequency.
- $`\sum_g`$: genes with a weight and a lead SNP present in the frequency data (all 27,086 lead SNPs are present).
- $`\sum_g W'_{gc}`$: total weight, so scores are comparable between cell types.

**Accession version** (not implemented): replace $`\Delta p_{jg}`$ by $`d_{ag} - 2 f_g`$, where $`d_{ag}`$ is the dosage (0, 1 or 2 copies) of the tracked allele in accession $`a`$ and $`f_g`$ is that allele's frequency in the reference panel.

**Summary over cell types**, with $`P`$ the set of selected cell types (computed for each rule: all, significant, relaxed):

```math
\mathrm{CCA}_{j,P} = \frac{1}{|P|} \sum_{c \in P} \mathrm{CCA}_{j,c}
```

**Genome-wide reference and cell-type-specific score.** Each gene's weights sum to its tau, so the per-cell-type scores are dominated by the same genes. The reference score weights each gene by its total weight across all cell types:

```math
R_j = \frac{\sum_g r_g\, z_g\, \Delta p_{jg}}{\sum_g r_g}, \qquad r_g = \sum_c W'_{gc}, \qquad \mathrm{CCA}^{\mathrm{spec}}_{j,c} = \mathrm{CCA}_{j,c} - R_j
```

where

- $`R_j`$: genome-wide reference score of plot $`j`$ (for share × tau weights, the tau-weighted whole-genome score).
- $`r_g`$: gene $`g`$'s total weight across all cell types.
- $`\mathrm{CCA}^{\mathrm{spec}}_{j,c}`$: what is specific to cell type $`c`$ beyond the genome-wide signal; compare cell types on this.

Scores track site BIO1 by construction, because $`z_g`$ and $`\Delta p_{jg}`$ come from the same plots. Cross-site comparisons are descriptive; validation needs leave-one-site-out or home-climate checks.

**Proposed refinement (not implemented).** Replace $`z_g`$ in $`A_c`$ and the CCA score by a SNP-count-adjusted signed z, $`\tilde z_g = \mathrm{sign}(z_g)\,\Phi^{-1}(\tfrac12 + \tfrac12 S_g)`$, which keeps z's direction but takes $`S_g`$'s correction for SNP count and heavy tails. Then $`\mathrm{CCA}^0_c = \sum_g W'_{gc} \tilde z^{\,\mathrm{minor}}_g / \sum_g W'_{gc}`$ summarizes GrENE-net per cell type, and $`\mathrm{CCA}_{j,c} = \sum_g W'_{gc} \tilde z_g \Delta p_{jg} / \sum_g W'_{gc}`$ scores a new population with $`\tilde z`$ and $`W'`$ frozen ([FORMULAS §7.1](docs/FORMULAS.md#71-proposed-snp-count-adjusted-signed-z-not-implemented)).

### Step 5: Validation without z, W × Δp with permuted controls (`scripts/10b_wdp_controls.R`)

The score is rebuilt without $`z_g`$, so it is not built from the scan it is compared with, and each cell type's temperature trend is tested against two permuted controls:

```math
WDP_{j,c} = \frac{\sum_g W'_{gc}\, \Delta p^{\mathrm{minor}}_{jg}}{\sum_g W'_{gc}}, \qquad
\theta_c = \mathrm{slope}\left(\overline{WDP}_{s,c} \sim \mathrm{BIO1}_s\right)
```

where

- $`\Delta p^{\mathrm{minor}}_{jg}`$: change since the founders in the frequency of the **founder minor allele** at gene $`g`$'s lead SNP ($`\Delta p_{jg}`$ if $`p^0_g < 0.5`$, otherwise $`-\Delta p_{jg}`$).
- $`W'_{gc}`$: as in Step 4 (expression weight × LD-block split).
- $`\theta_c`$: slope of the site-mean score on site BIO1 (31 sites).
- **Permute W:** rotate the expression weights $`W_{gc}`$ along the genome-ordered genes, keeping the block split and the allele data with each gene. This gives random gene sets with the same weight pattern and local LD; it asks whether cell type $`c`$ shifts more than random genes.
- **Permute Δp:** shuffle BIO1 among sites. It asks whether there is any temperature trend at all.
- Each control gives a z (observed minus null mean, over null SD), a two-sided p from 10,000 permutations, and BH across cell types.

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

### Where the data lives (Box or local)

Code is in git; data is not. `config.R` picks the data root:

| `DATA_LOCATION` | Data root | Use |
|---|---|---|
| `box` (default) | `$PROJECT_DATA_BOX/singlecell/` on Box Drive | normal use; keeps the laptop's disk free |
| `local` | `./data/` in the repo (gitignored) | faster runs; offline work |

- **Switching:** set `DATA_LOCATION` per session, e.g. `DATA_LOCATION=local bash run_all.sh`, or change the default in `config.R`. Every path, including those in `run_all.sh` and `09b`, comes from `config.R`.
- **Keeping the two in sync:** with `box`, scripts write straight into Box Drive, which uploads on its own; nothing to do. With `local`, use `sync_data.sh`:
  ```bash
  bash sync_data.sh pull             # Box -> local, before a local session
  bash sync_data.sh push             # local -> Box, after it
  bash sync_data.sh push --dry-run   # list what would be copied, change nothing
  ```
  It lists the files first and asks before copying. It never deletes anything and never overwrites a file that is newer at the destination. `--archive` also syncs `archive/data` and `archive/workspace`. Treat Box as the real copy: after a local session, push, then delete `./data`.
- **Folder layout:** the Box folder mirrors `data/` (`external/`, `intermediate/`, `final/`) and also holds `archive/` (archived kmate data and old workspaces).
- **Machine-level setup** (once per computer), in `~/.Renviron`:
  ```
  BOX_DIR=/Users/<you>/Library/CloudStorage/Box-Box
  PROJECT_DATA_BOX=${BOX_DIR}/Berkeley/project_data
  ```
  `~/.zshrc` exports the same variables to the shell and Python with `[ -f ~/.Renviron ] && { set -a; source ~/.Renviron; set +a; }`. Python repos use `~/Desktop/pyproj/config_template.py`, which also reads `~/.Renviron` directly.
- **Box Drive** keeps files online-only and downloads them on first read. While actively working, right-click the project's Box folder → *Make available offline* (the 13 GB hapFIRE file in 09b especially); *Remove offline* afterwards to free the space. Scripts stop with a clear message if Box Drive isn't running.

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
| 08 | `08_stage_a_enrichment.R`, then `08b_celltype_direction.R` | `final/stage_a_results.rds`, `final/celltype_direction.rds` | `08_stage_a.Rmd` |
| 09 | `09a_lead_rows.R`, then `bash scripts/09b_extract_lead_rows.sh` (about 8.5 min), then `09c_attach_snp_ids.R` | `intermediate/deltas/` (lead-SNP plot frequencies, founder p0, input checks) | (in 10) |
| 10 | `10_stage_b_scores.R` | `final/stage_b_scores_<policy>.rds`, plot and site summary csv | `10_stage_b.Rmd` |
| 10b | `10b_wdp_controls.R` (about 1 min), `10c_xylem_check.R` (about 1.5 min) | `final/celltype_wdp.rds`, `final/xylem_check.rds` | `10b_wdp_controls.Rmd` |
| 11 | – | – | `11_presentation_figures.Rmd` (slide-ready progress figures from stages 02–10, saved as `figures/11_*.png`) |

`bash run_all.sh` runs stages 02–10 in order. Stage 01 and 09b are skipped when their outputs already exist; pass `--rebuild` to force them.

Dependencies: 02 needs 01; 03, 04 and 06 need 02; 07 needs 02 and 05; 08 and 08b need 06 and 07; 09 needs 05 and 07; 10 needs 05, 07, 08 and 09; 10b and 10c need 05, 07, 08 and 09.

## Switches

All switches are in `config.R`. After changing one, rerun every stage downstream of it:

- `suspect_columns_policy`, `pooling_choice`, `weight_definition`: rerun 02 onward.
- `significant_q`, `relaxed_q`, `one_lead_snp_per_block`: rerun 10 only.
- `rebuild_pseudobulk`, `rebuild_atlas`: force stages 01 and 02 to rebuild (or run `REBUILD=TRUE Rscript scripts/01_pseudobulk.R`).
- `run_raw_object_checks`: turns on the slow Rmd chunks that reopen raw Seurat files.

## Data sources

- **Plot allele frequencies:** hapFIRE, un-switched, copied from `grenephase2-analyses/data/` (`PHASE_1_2_COMBINED_hapFIRE_allele_frequency.csv.gz`, `average_seedmix_p0.txt`). The LFMM scan was run on this data.
- **kmate randswitch files:** archived and not used. They flip the counted allele at random per SNP; see `archive/rmd/datacheck_kmate_randswitch_ARCHIVE.Rmd`.
