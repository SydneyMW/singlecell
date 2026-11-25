# Formulas: cell type-climate enrichment (CCE) and the cell type-resolved climate association (CCA) score

This document gives every formula used in the pipeline. For each step it shows the formula, lists its components, explains how it is built and how to read it, and flags the **design choices** (switches in `config.R`, or fixed choices that could reasonably be made differently). Step numbers follow the pipeline stages in `scripts/`.

The narrative of results is in [ANALYSIS_SUMMARY.md](ANALYSIS_SUMMARY.md); the short version of the core formulas is in the [README](../README.md#score-calculation).

**How the results are framed**

| Role | Formula | Question | Section |
|---|---|---|---|
| **Primary result:** cell type-climate enrichment (CCE) score | $`\mathrm{CCE}_c = \sum_g W_{gc} S_g / \sum_g W_{gc}`$ | Which cell types' genes are enriched for temperature association? | [§6](#6-stage-a-cell-type-enrichment-stage-08) |
| Secondary: direction | $`A_c = \sum_g W_{gc} z^{\mathrm{minor}}_g / \sum_g W_{gc}`$ | Do those genes' founder-rare alleles lean warm or cold? | [§7](#7-cell-type-direction-score-without-delta-p-stage-08b) |
| **Exploratory:** CCA score | $`\mathrm{CCA}_{j,c} = \sum_g W'_{gc} z_g \Delta p_{jg} / \sum_g W'_{gc}`$ | How far did population $`j`$ move along cell type $`c`$'s temperature axis? | [§9](#9-stage-b-cca-score-stage-10)–[§11](#11-validation-w-x-delta-p-with-permuted-controls-stage-10b) |

$`\mathrm{CCE}_c`$ uses only the scan and the atlas, is tested against two nulls and a multiple-testing correction, and is the result to lead with. The CCA score adds allele-frequency change. In-sample it is circular (z was fitted on the same plots), so it is descriptive here; its intended use is as a frozen predictor on populations or sites not used in the scan ([§7.1](#71-proposed-snp-count-adjusted-signed-z-not-implemented), [§9.5](#95-accession-version-not-implemented)).

**Contents**

0. [Notation](#0-notation)
1. [Pseudobulk, normalization and pooling (stages 01-02)](#1-pseudobulk-normalization-and-pooling-stages-01-02)
2. [Cell-type specificity and gene weights (stages 03, 06)](#2-cell-type-specificity-and-gene-weights-stages-03-06)
3. [Label validation with known markers (stage 04)](#3-label-validation-with-known-markers-stage-04)
4. [Scan calibration (stage 05)](#4-scan-calibration-stage-05)
5. [Gene association statistic (stage 07)](#5-gene-association-statistic-stage-07)
6. [Stage A: cell-type enrichment (stage 08)](#6-stage-a-cell-type-enrichment-stage-08)
7. [Cell-type direction score without delta p (stage 08b)](#7-cell-type-direction-score-without-delta-p-stage-08b)
8. [Allele-frequency inputs and their checks (stage 09)](#8-allele-frequency-inputs-and-their-checks-stage-09)
9. [Stage B: CCA score (stage 10)](#9-stage-b-cca-score-stage-10)
10. [Genome-wide reference and cell-type-specific score](#10-genome-wide-reference-and-cell-type-specific-score)
11. [Validation: W x delta p with permuted controls (stage 10b)](#11-validation-w-x-delta-p-with-permuted-controls-stage-10b)
12. [Validation: enrichment vs allele-frequency shift](#12-validation-enrichment-vs-allele-frequency-shift)
13. [Validation: Xylem check (stage 10c)](#13-validation-xylem-check-stage-10c)
14. [Statistical conventions](#14-statistical-conventions)
15. [Design choices at a glance](#15-design-choices-at-a-glance)

---

## 0. Notation

| Symbol | Meaning |
|---|---|
| $`g`$ | gene (Araport11 ID) |
| $`k`$ | atlas column: one cell type within one organ\|stage context, e.g. `stem\|37d\|Xylem` |
| $`c`$ | cell type, pooled over the contexts it occurs in (23 with the suspect columns, 17 without) |
| $`i`$ | SNP in the GrENE-net LFMM scan |
| $`b(g)`$ | LD block of gene $`g`$'s lead SNP (blocks come with the LFMM output) |
| $`j`$ | GrENE-net plot (355), sampled at its last sequenced generation |
| $`s`$ | site (31); all plots at a site share one BIO1 value |
| $`B`$ | number of permutations (`n_permutations`, 10,000) |

Throughout, "warm-positive" means a positive value goes with higher BIO1 (mean annual temperature).

---

## 1. Pseudobulk, normalization and pooling (stages 01-02)

### 1.1 Pseudobulk counts

```math
X_{gk} = \sum_{n \in k} x_{gn}
```

- $`x_{gn}`$: raw RNA count of gene $`g`$ in nucleus $`n`$ (Seurat `RNA` assay, `counts` layer).
- $`n \in k`$: nuclei whose deposited label (`CellType`) maps to column $`k`$ within one organ\|stage file.
- $`X_{gk}`$: pseudobulk count; $`L_k = \sum_g X_{gk}`$ is the column's library size and $`N_k`$ its number of nuclei.

**Construction.** Counts are summed with a sparse nucleus-by-label indicator matrix, one file at a time. Labels are first harmonized with `label_map` (spelling, and merges such as Root stele → Stele, Phloem parenchyma → Phloem). Genes missing from a file are zero-filled (union gene set, 27,522 genes).

**Design choices.**
- `label_map` merges (e.g. keep silique Young/Mature/Seed separate rather than one "Silique"; keep Dividing and Embryo radicle separate rather than merged into Meristematic).
- `atlas_choice`: `"union"` (default; zero-fill) or `"intersect"` (17,942 genes present in every file).
- No per-individual stratification: the deposited objects have no sample column.

### 1.2 CPM and TPM

```math
\mathrm{CPM}_{gk} = \frac{X_{gk}}{L_k} \times 10^6, \qquad
\mathrm{RPK}_{gk} = \frac{X_{gk}}{\ell_g / 10^3}, \qquad
\mathrm{TPM}_{gk} = \frac{\mathrm{RPK}_{gk}}{\sum_{g'} \mathrm{RPK}_{g'k}} \times 10^6
```

- $`\ell_g`$: gene length in bp, the merged exon length from the Araport11 GTF.
- TPM corrects for gene length; CPM does not. Tau computed from the two agrees closely (Spearman 0.99).

**Design choice.** `normalization`: `"tpm"` (default) or `"cpm"`.

### 1.3 Column filter

A column $`k`$ is kept if

```math
N_k \ge 50 \quad \text{and} \quad \text{label}_k \ne \text{Unannotated} \quad \Big[\text{and } k \notin \mathcal{S} \text{ if suspect columns are excluded}\Big]
```

- $`\mathcal{S}`$: the suspect columns that failed the label checks (section 3): stem Trichome/Xylem/Cambium, seedling 3d Trichoblast/Phloem, flower Pollen/Tapetum.

**Design choices.** `minimum_cells_per_column` (50); `suspect_columns_policy`: `"include"` (default) or `"exclude"`. Six cell types exist only in suspect columns (Cambium, Pollen, Tapetum, Trichoblast, Trichome, Xylem), so excluding drops them: 23 → 17 cell types.

### 1.4 Pooling to one profile per cell type

```math
x_{gc} = \frac{1}{|K_c|} \sum_{k \in K_c} \mathrm{TPM}_{gk}
```

- $`K_c`$: the kept columns labelled $`c`$, across all contexts.
- $`x_{gc}`$: expression of gene $`g`$ in cell type $`c`$ (TPM), the unweighted mean over contexts.

**Interpretation.** Each context counts equally, however many nuclei it has. A cell type that spans many contexts (Epidermis: 10) is diluted for genes expressed in only one of them, while a single-context cell type keeps its full expression.

**Design choices.**
- `pooling_choice`: `"mean_tpm"` (default, above) or `"summed_counts"`, which sums the raw counts over $`K_c`$ and then computes TPM. That weights contexts by depth and avoids diluting broad cell types.
- `minimum_cells_per_celltype` (100): cell types with fewer nuclei summed over $`K_c`$ are dropped.

---

## 2. Cell-type specificity and gene weights (stages 03, 06)

### 2.1 Tau (Yanai et al. 2005)

```math
y_{gc} = \log_2(x_{gc} + 1), \qquad
\hat{y}_{gc} = \frac{y_{gc}}{\max_{c'} y_{gc'}}, \qquad
\tau_g = \frac{\sum_{c=1}^{n_{ci}} \left(1 - \hat{y}_{gc}\right)}{n_{ci} - 1}
```

- $`y_{gc}`$: log-scale expression of gene $`g`$ in cell type $`c`$.
- $`\hat{y}_{gc}`$: expression scaled to the gene's top cell type (top = 1).
- $`n_{ci}`$: number of cell types in the profile (23 or 17).
- $`\tau_g`$: specificity, between 0 (equal in all cell types) and 1 (expressed in one only). Missing when $`\max_{c'} y_{gc'} = 0`$.

**Interpretation.** Tau summarizes how concentrated a gene's expression is, without saying where. Housekeeping genes (ACT2, UBQ10, EF1A, PP2AA3, TIP41) sit at 0.13–0.24. On the log scale, tau saturates near 1 for genes expressed in a few cell types.

**Caveat.** Pooled tau mixes cell-type and organ/stage specificity: 14 of 23 cell types occur in a single context, so "specific to Trichome" also means "specific to stem 37d".

### 2.2 Breadth-aware alternatives (computed, not used in the score)

```math
\tau^{\mathrm{ctx}}_g = \frac{1}{|\mathcal{C}|} \sum_{q \in \mathcal{C}} \tau_g^{(q)}, \qquad
n^{\mathrm{ctx}}_g = \sum_{q} \mathbb{1}\left[\overline{x}_{gq} \ge 1\right]
```

- $`\tau_g^{(q)}`$: tau computed among the cell types of one context $`q`$; $`\mathcal{C}`$: contexts with at least 4 cell types.
- $`n^{\mathrm{ctx}}_g`$: number of contexts where the gene's mean normalized expression is at least 1 (an organ-breadth covariate).

### 2.3 Gene weight per cell type

```math
W_{gc} = \tau_g \times \frac{x_{gc}}{\sum_{c'} x_{gc'}} \qquad \text{if } \max_{c'} x_{gc'} \ge 1 \text{ TPM}, \text{ otherwise } W_{gc} = 0
```

- $`x_{gc} / \sum_{c'} x_{gc'}`$: the **share** of the gene's expression that falls in cell type $`c`$ (shares sum to 1 over cell types).
- $`\tau_g`$: sets the gene's **total** weight: $`\sum_c W_{gc} = \tau_g`$.

**Construction and interpretation.** The share splits a gene among the cell types that express it; tau makes broadly expressed genes count less overall. A gene expressed only in guard cells puts nearly all of its (high) tau into Guard; a housekeeping gene spreads a small tau over all 23 cell types. The two factors overlap (both grow with specificity) but do different jobs: tau decides *how much* a gene counts, the share decides *where*.

**Effective number of genes** (used in tables): $`n^{\mathrm{eff}}_c = \left(\sum_g W_{gc}\right)^2 / \sum_g W_{gc}^2`$.

**Design choices.**
- `weight_definition`: `"share_times_tau"` (default) or `"hard_cutoff"`: $`W_{gc} = 1`$ if $`\tau_g \ge 0.8`$ (`hard_tau_cutoff`) and $`c`$ is the gene's top cell type, else 0.
- `minimum_expression_tpm` (1 TPM).
- Untested alternatives raised in discussion: share only, or share², instead of share × tau.

---

## 3. Label validation with known markers (stage 04)

Used to decide which atlas columns are suspect (section 1.3). Markers come from the authors' Supplementary Table 1, restricted to genes assigned to exactly one label.

### 3.1 Within-context z-scores and marker-set scores

```math
z^{\mathrm{ctx}}_{gk} = \frac{y_{gk} - \overline{y}_{g,q(k)}}{\mathrm{sd}_{g,q(k)}}, \qquad
M_{mk} = \frac{1}{|G_m|} \sum_{g \in G_m} z^{\mathrm{ctx}}_{gk}
```

- $`y_{gk} = \log_2(\mathrm{TPM}_{gk} + 1)`$; $`\overline{y}_{g,q(k)}`$, $`\mathrm{sd}_{g,q(k)}`$: mean and SD of gene $`g`$ over the columns of $`k`$'s own context $`q(k)`$. This removes organ background.
- $`G_m`$: detected genes of marker set $`m`$ (scored only if at least 3).
- $`M_{mk}`$: how strongly column $`k`$ expresses marker set $`m`$ relative to the other cell types in its context.

### 3.2 Own-set rank and permutation test

```math
r_k = \frac{\mathrm{rank}\left(-M_{\ell(k),\,k} \text{ among the columns of } q(k)\right)}{n_{q(k)}}, \qquad
R = \overline{r_k}, \qquad
p = \frac{1 + \#\{b : R^{(b)} \le R\}}{B + 1}
```

- $`\ell(k)`$: the label of column $`k`$; $`r_k`$: normalized rank of the column's own marker set within its context (lower = better; 1/$`n`$ is perfect).
- $`R^{(b)}`$: the same mean after shuffling labels within each context.

**Interpretation.** $`R`$ below its null mean means labels agree with markers better than random. The null mean exceeds 0.5 because rank/$`n`$ averages $`(n+1)/(2n)`$. Run pooled, per context, and without the suspect contexts.

**Design choices.** Genes listed under several labels are dropped; sets need at least 3 detected genes; suspect columns are judged from these tests plus raw-object checks (cluster-level marker detection).

---

## 4. Scan calibration (stage 05)

```math
z_i = \mathrm{sign}(\beta_i)\, \Phi^{-1}\!\left(1 - \frac{p_i}{2}\right), \qquad
\lambda = \frac{\mathrm{median}_i\left(z_i^2\right)}{0.455}, \qquad
z_i^{\mathrm{cal}} = \frac{z_i}{\sqrt{\lambda}}, \qquad
p_i^{\mathrm{cal}} = 2\,\Phi\!\left(-|z_i^{\mathrm{cal}}|\right)
```

- $`p_i`$: raw LFMM p-value (floored at $`10^{-300}`$); $`\beta_i`$: LFMM effect size of BIO1 (K = 16 latent factors). Its sign refers to the allele the frequency files track.
- $`\Phi^{-1}`$: inverse standard normal CDF; 0.455 is the median of $`\chi^2_1`$.
- $`\lambda`$: genomic inflation (2.09; per chromosome 1.96–2.32).
- $`z_i^{\mathrm{cal}}`$: calibrated z; positive = the tracked allele is more frequent at warmer sites.

**Interpretation.** Calibration is a uniform rescale. It removes the 64 raw Bonferroni hits (0 after calibration) but leaves every rank unchanged, so Stage A (percentile-based) and the ranking of plots in Stage B do not depend on it.

**Analysed plots.** Each plot's last sequenced generation (generation 1: 89 plots, 2: 73, 3: 193; 355 plots, 31 sites). Last generation varies with BIO1 (extreme sites mostly ended at generation 1), a known confound.

---

## 5. Gene association statistic (stage 07)

```math
L_g = \max_{i \in g} \left| z_i^{\mathrm{cal}} \right|, \qquad
S_g = \frac{\mathrm{rank}\left(L_g \text{ within its SNP-count decile}\right)}{\text{number of genes in that decile}}
```

- $`i \in g`$: SNPs inside gene $`g`$'s body $`\pm`$ 1 kb (`gene_flank_bp`); the SNP attaining the maximum is the gene's **lead SNP**.
- $`L_g`$: strength of the lead SNP.
- SNP-count deciles: genes grouped by their number of SNPs (median 31), so SNP-dense genes do not win by chance.
- $`S_g`$: association percentile, 0 to 1 (0.5 = average gene; ties take the average rank).

**Counts.** 35,335 genes have SNPs; 27,086 distinct lead SNPs (neighbouring genes can share one).

**Design choices.** Flank size; max (not mean or a gene-based test) as the gene statistic; decile binning.

---

## 6. Stage A: cell-type enrichment (stage 08)

**Role: primary result, the cell type-climate enrichment (CCE) score.** It also selects the cell types carried into the exploratory CCA score.

### 6.1 Enrichment statistic

```math
\mathrm{CCE}_c = \frac{\sum_g W_{gc}\, S_g}{\sum_g W_{gc}}
```

- Sum over genes with a weight and at least one mapped SNP (25,518 with the suspect columns).
- $`\mathrm{CCE}_c`$: cell type-climate enrichment score, the weighted mean association percentile of cell type $`c`$'s genes; 0.5 = no enrichment. Unsigned: it asks whether the genes are *more strongly* associated, not in which direction.

### 6.2 Two nulls

Weights stay fixed; the gene statistics move.

- **Matched null:** shuffle $`S_g`$ among genes in the same quartile of maximum expression ($`\max_c x_{gc}`$). Controls for expression level.
- **Circular null:** order genes along the genome (chromosome, start) and rotate the vector $`S`$ by a random offset $`t`$: $`S^{(t)}_g = S_{(g + t) \bmod G}`$. Keeps local LD and tandem-gene clustering intact.

```math
p_c = \frac{1 + \#\left\{b : \mathrm{CCE}_c^{(b)} \ge \mathrm{CCE}_c\right\}}{B + 1}, \qquad
z_c = \frac{\mathrm{CCE}_c - \mathrm{mean}\left(\mathrm{CCE}_c^{(b)}\right)}{\mathrm{sd}\left(\mathrm{CCE}_c^{(b)}\right)}
```

One-sided (upper tail), Benjamini–Hochberg across cell types, separately per null (section 14).

### 6.3 Pass rule and tiers

| Tier | Rule |
|---|---|
| significant | $`q \le 0.05`$ under **both** nulls (`significant_q`) |
| relaxed (exploratory) | $`q \le 0.25`$ under both nulls (`relaxed_q`) |
| nominal | uncorrected $`p \le 0.05`$ under both |

**Design choice.** The rule was fixed before looking at Stage B. A cell type significantly *below* chance (e.g. Phloem, z ≈ −2) is not tested, because the test is one-sided.

### 6.4 Per-LD-block sensitivity (exploratory; scratch analysis, not in the pipeline)

```math
\mathrm{CCE}^{\mathrm{blk}}_c = \frac{\sum_g W_{gc}\, \beta_g\, S_g}{\sum_g W_{gc}\, \beta_g}, \qquad \beta_g = \frac{1}{n_{b(g)}}
```

- $`n_{b(g)}`$: number of genes whose lead SNP is in the same LD block as gene $`g`$'s, so each block counts once.
- Null: rotate the expression weights along the genome while $`\beta_g S_g`$ and $`\beta_g`$ stay with their genes (as in section 11.3).

**Interpretation.** About 88% of each cell type's weight sits on genes that share their block's lead SNP. Counting each block once weakens Stage A substantially (Guard z 3.7 → 1.1, Stele 2.9 → 1.5), so part of the per-gene enrichment comes from clusters of neighbouring genes sharing one strong SNP.

---

## 7. Cell-type direction score without delta p (stage 08b)

**Role: secondary.** Adds direction to the primary enrichment result; still one number per cell type.

The grant's per-cell-type score, $`\mathrm{PRS}_{cell} = \sum_i S_{\mathrm{cold-warm},i} \times W_{cell}`$, has no allele-frequency term. It is one number per cell type, not per plot.

```math
A_c = \frac{\sum_g W_{gc}\, z^{\mathrm{minor}}_g}{\sum_g W_{gc}}, \qquad
z^{\mathrm{minor}}_g = \begin{cases} z_g & p^0_g < 0.5 \\ -z_g & p^0_g \ge 0.5 \end{cases}
```

- $`z_g`$: calibrated z of gene $`g`$'s lead SNP (tracked allele).
- $`p^0_g`$: founder (seed mix) frequency of the tracked allele.
- $`z^{\mathrm{minor}}_g`$: the same z, oriented to the allele that is **minor in the founders**.
- $`A_c > 0`$: the rarer alleles in cell type $`c`$'s genes tend to rise at warmer sites.

**Construction.** The files' tracked allele is the founder minor allele at 82.7% of lead SNPs, and z's sign follows that coding (z > 0 for 57% of minor-tracked SNPs vs 43% of major-tracked). Orienting every SNP to its minor allele gives the sign one meaning. The tracked-allele version ($`A^{\mathrm{tracked}}_c`$, plain $`z_g`$) is kept for comparison.

**Baseline.** Genome-wide, minor alleles tend to rise at warmer sites, so the weighted mean over all cell types is about 0.34, not 0. Each $`A_c`$ is judged against its own null.

**Test.** Same genes, weights and two nulls as Stage A, but two-sided because $`A_c`$ is signed:

```math
p_c = \frac{1 + \#\left\{b : \left|A_c^{(b)} - \overline{A}_c\right| \ge \left|A_c - \overline{A}_c\right|\right\}}{B + 1}
```

with $`\overline{A}_c`$ the null mean; BH per null.

**Design choices.** Allele orientation (minor vs tracked); the grant's sign convention: if $`S_{\mathrm{cold-warm}}`$ is computed as cold minus warm, then $`S = -z`$ and every sign flips.

---

### 7.1 Proposed: SNP-count-adjusted signed z (not implemented)

$`A_c`$ and the CCA score use the raw lead-SNP $`z_g`$, which carries two biases that $`S_g`$ removes in Stage A: SNP-dense genes get a larger maximum $`|z|`$ by chance, and a few extreme genes dominate a weighted mean. $`S_g`$ itself cannot replace $`z_g`$ in a signed score, because it has no direction: $`S_g \Delta p_{jg}`$ would reward any change in whichever allele the file tracks. The proposed fix keeps the sign of $`z_g`$ and the decile ranking of $`S_g`$:

```math
\tilde z_g = \mathrm{sign}(z_g)\; \Phi^{-1}\!\left(\tfrac{1}{2} + \tfrac{1}{2}\, S_g\right), \qquad S_g = \frac{\mathrm{rank}\left(L_g \text{ within its SNP-count decile}\right) - 0.5}{\text{genes in that decile}}
```

- $`\Phi^{-1}(\tfrac12 + \tfrac12 S_g)`$: maps the percentile back to the $`|z|`$ scale, so under the null $`\tilde z_g \sim N(0, 1)`$; the $`-0.5`$ keeps $`S_g < 1`$.
- Removes the SNP-count bias and the heavy tail; invariant to the calibration $`\lambda`$. LD still needs the block split $`W'`$, and the sign still needs a consistent allele.

Two-step definition with $`\tilde z`$:

```math
\mathrm{CCA}^{0}_{c} = \frac{\sum_g W'_{gc}\, \tilde z^{\,\mathrm{minor}}_g}{\sum_g W'_{gc}}, \qquad
\mathrm{CCA}_{j,c} = \frac{\sum_g W'_{gc}\, \tilde z_g\, \Delta p_{jg}}{\sum_g W'_{gc}}
```

- $`\mathrm{CCA}^0_c`$: what GrENE-net says about cell type $`c`$ without any population (the adjusted, block-split version of $`A_c`$). Oriented to the founder minor allele, because $`\tilde z`$ alone flips sign with the allele coding. Judge against the genome-wide value or the rotation null, not 0.
- $`\mathrm{CCA}_{j,c}`$: the test on population $`j`$; $`\tilde z_g\, \Delta p_{jg}`$ is invariant to allele coding. $`\tilde z`$ and $`W'`$ are frozen from GrENE-net; only $`\Delta p`$ (or $`p - p^{\mathrm{ref}}`$ for wild samples) comes from the new population.

**Design choice.** Raw $`z_g`$ (current) vs $`\tilde z_g`$ (proposed).

---

## 8. Allele-frequency inputs and their checks (stage 09)

### 8.1 Allele-frequency change

```math
\Delta p_{jg} = p_{jg} - p^0_g
```

- $`p_{jg}`$: frequency of the tracked allele at gene $`g`$'s lead SNP in plot $`j`$'s last sequenced generation (hapFIRE, un-switched).
- $`p^0_g`$: founder (seed mix) frequency of the same allele.
- $`\Delta p_{jg}`$: the plot's response since the founders, which is what LFMM regressed on BIO1.

**Data choice.** The kmate "randswitch" files flip the counted allele at random per SNP and were rejected (section 8.2). Row $`k`$ of the hapFIRE plot file corresponds to row $`k`$ of the p0 file (both 3,235,480 rows).

### 8.2 Input checks

```math
O = \frac{1}{500} \sum_{i \in \mathrm{top\,500}} \mathbb{1}\left[\mathrm{sign}\left(\mathrm{cor}_j\left(p_{ji}, \mathrm{BIO1}_j\right)\right) = \mathrm{sign}(z_i)\right]
```

- **Orientation check $`O`$:** share of the 500 strongest lead SNPs whose allele frequency moves with BIO1 in the direction LFMM says. Near 1 = same allele as LFMM; near 0 = the other allele; near 0.5 = random polarity. hapFIRE: 0.972; LD-pruned file: 0.944; kmate randswitch: 0.51.
- **Agreement with the LD-pruned file:** maximum absolute difference on the shared lead SNPs (641; identical, 0).
- **Founders:** $`\mathrm{cor}\left(p^0_g, \overline{p}_{\cdot g}\right)`$ = 0.992, and the share of SNPs whose plot mean is closer to $`1 - p^0_g`$ than to $`p^0_g`$ (1.6%, consistent with drift and selection).

---

## 9. Stage B: CCA score (stage 10)

**Role: exploratory.** In-sample scores track BIO1 by construction; sections 10–12 are the checks.

### 9.1 One lead SNP per LD block

For the genes whose lead SNPs fall in the same LD block $`b`$, every gene uses the block's strongest lead SNP, and the block's weight is split equally:

```math
W'_{gc} = W_{gc}\, \beta_g, \qquad \beta_g = \frac{1}{n_{b(g)}}, \qquad
z_g, \Delta p_{jg} \text{ taken at } \arg\max_{i \in \mathrm{leads}(b(g))} |z_i|
```

- 25,518 genes → 5,574 distinct lead SNPs (one per block).

**Design choice.** `one_lead_snp_per_block` (TRUE). Without it, neighbouring genes sharing a lead SNP would count the same signal several times. Stage A (section 6) does **not** apply this split.

### 9.2 Score per plot and cell type

```math
\mathrm{CCA}_{j,c} = \frac{\sum_g W'_{gc}\, z_g\, \Delta p_{jg}}{\sum_g W'_{gc}}
```

- $`z_g\, \Delta p_{jg}`$: the lead SNP's frequency change, oriented by its association with BIO1. It is positive when the allele moved the way warmer sites favour, multiplied by the strength of that association.
- Dividing by $`\sum_g W'_{gc}`$ makes the score a weighted mean, comparable across cell types.

**Interpretation.** How far plot $`j`$'s population moved along cell type $`c`$'s temperature-associated axis. Because $`z_g`$ was estimated from these same plots, every version of $`\mathrm{CCA}`$ tracks BIO1 by construction: cross-site comparisons are descriptive, not validation.

**Worked example (significant set).**

```math
\mathrm{CCA}_{j,\mathrm{Guard}} = \frac{\sum_g W'_{g,\mathrm{Guard}}\, z_g\, \Delta p_{jg}}{\sum_g W'_{g,\mathrm{Guard}}}, \qquad
\mathrm{CCA}_{j,\mathrm{Stele}} = \frac{\sum_g W'_{g,\mathrm{Stele}}\, z_g\, \Delta p_{jg}}{\sum_g W'_{g,\mathrm{Stele}}}
```

### 9.3 Selection rules and summary over cell types

```math
\mathrm{CCA}_{j,P} = \frac{1}{|P|} \sum_{c \in P} \mathrm{CCA}_{j,c}, \qquad
\text{e.g. } \mathrm{CCA}_{j,P} = \tfrac{1}{2}\left(\mathrm{CCA}_{j,\mathrm{Guard}} + \mathrm{CCA}_{j,\mathrm{Stele}}\right)
```

- $`P`$: the selected cell types: all, significant, or relaxed (section 6.3).
- An equal-weight **mean**, not a sum, so each cell type counts the same however many genes it has. A gene with weight in two selected cell types enters twice.

### 9.4 Site mean and temperature trend

```math
\overline{\mathrm{CCA}}_{s,P} = \frac{1}{n_s} \sum_{j \in s} \mathrm{CCA}_{j,P}, \qquad
\mathrm{slope} = \frac{\sum_s \left(\mathrm{BIO1}_s - \overline{\mathrm{BIO1}}\right)\left(\overline{\mathrm{CCA}}_{s,P} - \overline{\overline{\mathrm{CCA}}}\right)}{\sum_s \left(\mathrm{BIO1}_s - \overline{\mathrm{BIO1}}\right)^2}
```

- $`n_s`$: plots at site $`s`$ (7–12). Trends and correlations are computed on the 31 site means, because BIO1 is a site value.

### 9.5 Accession version (not implemented)

```math
\mathrm{CCA}_{a,c} = \frac{\sum_g W'_{gc}\, z_g\, \left(d_{ag} - 2 f_g\right)}{\sum_g W'_{gc}}
```

- $`d_{ag}`$: dosage (0, 1, 2) of the tracked allele in accession $`a`$; $`f_g`$: its frequency in the reference panel. Scoring 1001 Genomes accessions against their home climate would be validation independent of the GrENE-net plots.

---

## 10. Genome-wide reference and cell-type-specific score

### 10.1 Definitions

```math
R_j = \frac{\sum_g r_g\, z_g\, \Delta p_{jg}}{\sum_g r_g}, \qquad r_g = \sum_c W'_{gc}, \qquad
\mathrm{CCA}^{\mathrm{spec}}_{j,c} = \mathrm{CCA}_{j,c} - R_j
```

- $`r_g`$: gene $`g`$'s total weight over all cell types (for share × tau, $`r_g = \tau_g \beta_g`$), so $`R_j`$ is the tau-weighted whole-genome score.
- $`\mathrm{CCA}^{\mathrm{spec}}_{j,c}`$: what is specific to cell type $`c`$ beyond the genome-wide signal.

**Why it is needed.** Each gene's weights sum to its tau, so every cell type's score is dominated by the same broadly weighted genes: per-cell-type scores correlate 0.990–0.997 with each other and 0.998 with $`R_j`$.

**Worked example.**

```math
\mathrm{CCA}^{\mathrm{spec}}_{j,\mathrm{Stele}} = \sum_g \left(\omega_{g,\mathrm{Stele}} - \rho_g\right) z_g\, \Delta p_{jg}, \qquad
\omega_{gc} = \frac{W'_{gc}}{\sum_{g'} W'_{g'c}}, \qquad \rho_g = \frac{r_g}{\sum_{g'} r_{g'}}
```

$`\mathrm{CCA}^{\mathrm{spec}}`$ is a **contrast**: non-zero only if the genes Stele up-weights relative to the genome-wide weighting ($`\omega > \rho`$) behave differently from those it down-weights.

### 10.2 Gene-level decomposition of the temperature trend (exploratory; scratch analysis)

```math
\mathrm{slope}\left(\overline{\mathrm{CCA}}^{\mathrm{spec}}_{s,c} \sim \mathrm{BIO1}_s\right) = \sum_g \left(\omega_{gc} - \rho_g\right) a_g, \qquad
a_g = \frac{\mathrm{cov}_s\left(\overline{z_g \Delta p_{sg}}, \mathrm{BIO1}_s\right)}{\mathrm{var}_s\left(\mathrm{BIO1}_s\right)}
```

- $`a_g`$: how strongly gene $`g`$'s oriented allele change $`z_g \Delta p`$ rises with BIO1 across site means (positive for 93% of genes).
- Because the slope is linear in $`a_g`$, each gene's contribution $`\left(\omega_{gc} - \rho_g\right) a_g`$ can be listed, and grouped by LD block.

**Null.** Rotate $`a`$ along the genome (circular, as in section 6.2) with the weights fixed; two-sided p. Results: Guard p = 0.14, Mature silique 0.23, Stele 0.97. No cell type's specific slope exceeds chance.

**Interpretation.** A flat specific score (Stele) means the genes it up-weights shift with temperature by the same average amount as all genes; a positive one (Guard) can be driven by a handful of LD blocks.

---

## 11. Validation: W x delta p with permuted controls (stage 10b)

### 11.1 Score without z

```math
WDP_{j,c} = \frac{\sum_g W'_{gc}\, \Delta p^{\mathrm{minor}}_{jg}}{\sum_g W'_{gc}}, \qquad
\Delta p^{\mathrm{minor}}_{jg} = \begin{cases} \Delta p_{jg} & p^0_g < 0.5 \\ -\Delta p_{jg} & p^0_g \ge 0.5 \end{cases}
```

- $`\Delta p^{\mathrm{minor}}_{jg}`$: change in the frequency of the founder **minor** allele.
- No $`z_g`$: the score uses only expression weights and observed allele change, so it is not built from the scan it is compared against.

### 11.2 Temperature trend per cell type

```math
\theta_c = \mathrm{slope}\left(\overline{WDP}_{s,c} \sim \mathrm{BIO1}_s\right) = \sum_g \omega_{gc}\, a^{\mathrm{minor}}_g
```

- $`a^{\mathrm{minor}}_g`$: slope of the site-mean $`\Delta p^{\mathrm{minor}}`$ of gene $`g`$ on BIO1. The second form holds because the slope of a weighted mean is the weighted mean of slopes.

### 11.3 Control 1: permute W (is the cell type different from random genes?)

```math
\theta^{(t)}_c = \frac{\sum_g W_{(g+t) \bmod G,\,c}\; \beta_g\, a^{\mathrm{minor}}_g}{\sum_g W_{(g+t) \bmod G,\,c}\; \beta_g}
```

- $`t`$: random offset (1 to $`G - 1`$); genes in genome order. Each gene receives the expression weight of the gene $`t`$ positions further along, wrapping from chr5 to chr1.
- $`\beta_g`$ (the LD-block split) and $`a^{\mathrm{minor}}_g`$ **stay with their genes**: the split belongs to the SNP, not to the expression.
- Null = the cell type's exact weight pattern laid on a random stretch of genome: same weight distribution, same clustering, same local LD. It inherits the genome-wide shift, so only a shift beyond random expressed genes counts.

**Implementation note.** Rotating the weights by $`t`$ equals rotating the gene-level vectors $`\beta a`$ and $`\beta`$ by $`-t`$, which is far cheaper (identical results).

**Plotted band.** For 2,000 rotations, the fitted line of the random-gene site score on BIO1; the grey band is the pointwise 2.5–97.5% range and the dashed line its median.

### 11.4 Control 2: permute delta p (is there any temperature trend?)

```math
\theta^{(\pi)}_c = \mathrm{slope}\left(\overline{WDP}_{s,c} \sim \mathrm{BIO1}_{\pi(s)}\right)
```

- $`\pi`$: random permutation of the 31 sites. Each site's allele changes are paired with another site's temperature; plots stay grouped with their site.
- Null centred on 0. Assumes sites are exchangeable (ignores spatial structure and the generation-by-BIO1 confound), so it is likely optimistic.

### 11.5 Statistics

$`z`$ against each null, two-sided p, and BH across cell types per control (section 14).

---

## 12. Validation: enrichment vs allele-frequency shift

Per cell type, two independent kinds of evidence are compared:

```math
\left(z^{\mathrm{CCE}}_c,\; z^{\theta}_c\right) = \Big(\text{Stage A circular-null } z \text{ of } \mathrm{CCE}_c,\;\; \text{permute-W } z \text{ of } \theta_c\Big)
```

- Top right: genes more strongly associated **and** alleles shifting more than random genes (Guard).
- Bottom right: enriched in the scan, no extra shift (Stele).
- Across cell types the two correlate only modestly (r = 0.20 with the suspect columns, 0.61 without). Across genes, the LFMM association percentile barely predicts the raw site-level allele-shift slope (r = 0.02): LFMM corrects for 16 latent factors, the raw shift does not.

---

## 13. Validation: Xylem check (stage 10c)

Xylem exists only in stem 37d, whose labels the marker checks suggest are rotated. Every measure is recomputed with the labels as deposited and corrected:

```math
\text{stem 37d: } \mathrm{Phloem} \to \mathrm{Xylem}, \quad \mathrm{Trichome} \to \mathrm{Phloem}, \quad \mathrm{Xylem} \to \mathrm{Trichome}
```

Measures (each as z against its own circular or rotation null): $`\mathrm{CCE}_c`$ (section 6), $`A_c`$ with minor and tracked allele (section 7), $`-A_c`$ (grant's cold − warm sign), and $`\theta_c`$ (section 11). Xylem's |z| < 2 on all of them under both labellings: no robust direction. The sign flips with the cold − warm convention, or when unsigned enrichment ($`E`$ slightly below 0.5) is read as a direction.

---

## 14. Statistical conventions

```math
z = \frac{\mathrm{obs} - \mathrm{mean}(\mathrm{null})}{\mathrm{sd}(\mathrm{null})}, \qquad
p_{\mathrm{one}} = \frac{1 + \#\{\mathrm{null} \ge \mathrm{obs}\}}{B + 1}, \qquad
p_{\mathrm{two}} = \frac{1 + \#\{|\mathrm{null} - \overline{\mathrm{null}}| \ge |\mathrm{obs} - \overline{\mathrm{null}}|\}}{B + 1}
```

Benjamini–Hochberg, applied separately per null across the $`m`$ cell types:

```math
q_{(k)} = \min\!\left(1,\; \min_{j \ge k} \frac{m}{j}\, p_{(j)}\right)
```

- The smallest attainable p is $`1/(B+1) \approx 10^{-4}`$.
- Unsigned statistics ($`\mathrm{CCE}_c`$) use the one-sided p; signed ones ($`A_c`$, $`\theta_c`$, specific slopes) the two-sided p.
- Seed: `stage_a_seed` (2026), so permutation results are reproducible.

---

## 15. Design choices at a glance

| Choice | Default | Alternatives | Where |
|---|---|---|---|
| Gene set across files | union, zero-filled | intersect | `atlas_choice` |
| Normalization | TPM | CPM | `normalization` |
| Label merges | `label_map` in `config.R` | e.g. silique types merged, Dividing → Meristematic | `label_map` |
| Minimum nuclei per column / per cell type | 50 / 100 | — | `minimum_cells_per_column`, `minimum_cells_per_celltype` |
| Suspect columns | included | excluded | `suspect_columns_policy` |
| Pooling over contexts | mean of TPM | summed counts → TPM | `pooling_choice` |
| Gene weight | share × tau | hard cutoff (tau ≥ 0.8, top cell type); share only / share² (untested) | `weight_definition` |
| Minimum expression for a weight | 1 TPM | — | `minimum_expression_tpm` |
| Gene window | gene body ± 1 kb | — | `gene_flank_bp` |
| Gene statistic | max \|z_cal\|, percentile in SNP-count deciles | — | fixed |
| Signed gene statistic (A_c, CCA) | raw lead-SNP z | SNP-count-adjusted $`\tilde z`$ (§7.1, proposed) | not yet a switch |
| Stage A nulls | matched + circular, pass both | — | fixed |
| Stage A thresholds | q ≤ 0.05 (significant), q ≤ 0.25 (relaxed) | — | `significant_q`, `relaxed_q` |
| LD handling in Stage B | one lead SNP per block, weight split | per-gene lead SNP | `one_lead_snp_per_block` |
| Allele orientation | tracked (Stage B); founder minor (A_c, WDP) | — | fixed per measure |
| Summary over cell types | equal-weight mean | sum; pooled genes | fixed |
| Permutations | 10,000 | — | `n_permutations` |
