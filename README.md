# SCNA burden, pancancer gene expression, and transcriptomic dimensionality

Analysis code for *Quantifying the effects of somatic copy number alteration
burden on pancancer gene expression and transcriptomic dimensionality*
(Desikan & Roychoudhury). This repository re-analyses 3,527 TCGA tumors across
12 cancer types to relate somatic copy-number-alteration (SCNA) burden to gene
expression, its dimensionality, and intra-tumor heterogeneity.

## Quick start

```r
# from the project root, one time on a fresh machine:
Rscript R/install_packages.R
# reproduce everything (heavy stages cache to results/*.rds):
Rscript run_all.R
```

Outputs land in `outputs/figures/` (PNG + SVG) and `outputs/tables/` (CSV).
The exact package versions used are pinned in `results/sessionInfo.txt`.

## Pipeline

| Stage | Script | What it does |
|---|---|---|
| setup | `R/00_setup.R`, `R/theme_pub.R` | libraries, paths, seeding, figure theme |
| prep | `R/01_load_and_prep.R` | load expression + SCNA, compute burden, match samples (cached) |
| PCA | `R/03_pca.R` | pancancer PCA, 185 PCs, effective rank (cached) |
| 1a purity | `R/04_purity.R` | associations adjusted for tumor purity |
| 1b nesting | `R/05_mixed_models.R` | mixed-effects models + within-cancer meta-analysis |
| 1c PLSR | `R/06_plsr_cv.R`, `R/06b_plsr_within.R` | cross-validated PLSR, within-cancer, permutation null |
| 2a dim | `R/07_within_dimensionality.R` | effective rank vs burden within cancer type |
| 2b metric | `R/08_aneuploidy.R` | validation vs independent aneuploidy score |
| 2c ITH | `R/09_ith.R` | burden vs subclonal genome fraction |
| 3 robustness | `R/10*`, `R/11_*`, `R/12*` | focal/broad + amp/del splits, scaling/gene-set sensitivity, UMAP, sparse PCA |
| 3.5 figures | `R/13_figures.R` | regenerate the full figure set with unified styling |

## Data

Primary data are **not** redistributed here (TCGA controlled/large):

- `PanCan12.3602-corrected-v3.txt` — TCGA pancancer mRNA-seq (Synapse syn1715755)
- `all_lesions.conf_95.pancan12.txt` — GISTIC2 SCNA calls (Synapse syn1710678)

Auxiliary public data are downloaded to `data_external/` (see stage scripts):

- ABSOLUTE purity / subclonal genome fraction — GDC PanCanAtlas (Taylor et al. 2018)
- Arm-level aneuploidy scores — GDC PanCanAtlas (Taylor et al. 2018)

## Notes / corrections

See `FIXES.md` for correctness fixes relative to the original analysis
(most importantly, a corrected weighted-burden Figure 3 / Table S2) and
`RESULTS.md` for the headline numbers from every analysis stage.

## Reproducibility

- R 4.5.1; packages pinned in `results/sessionInfo.txt`.
- Global seed 42, with per-stage re-seeding for all stochastic steps.
- Heavy stages cache to `results/*.rds`; delete these to force recompute.
