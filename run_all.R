# =============================================================================
# run_all.R  —  Reproduce the entire analysis end to end.
#
#   Rscript run_all.R
#
# Heavy stages (PCA, PLSR, sparse PCA) cache to results/*.rds and are skipped on
# reruns. Delete results/*.rds to force a clean recompute. Run from project root.
# =============================================================================

steps <- c(
  "R/01_load_and_prep.R",      # load 397 MB expression + SCNA, compute burden (cached)
  "R/02_scna_summary.R",       # Figure 3 / Table S2 (corrected weighted burden)
  "R/03_pca.R",                # pancancer PCA, 185 PCs (cached, ~5 min first run)
  "R/04_purity.R",             # Phase 1a: purity adjustment
  "R/05_mixed_models.R",       # Phase 1b: mixed models + meta-analysis
  "R/06_plsr_cv.R",            # Phase 1c: cross-validated PLSR (cached)
  "R/06b_plsr_within.R",       # Phase 1c: within-cancer PLSR + permutation null
  "R/07_within_dimensionality.R", # Phase 2a: within-cancer effective rank
  "R/08_aneuploidy.R",         # Phase 2b: orthogonal metric validation
  "R/09_ith.R",                # Phase 2c: direct ITH (subclonal fraction)
  "R/10_scna_submetrics.R",    # Phase 3: focal/broad, amp/del decomposition
  "R/10b_focal_broad_dim.R",   # Phase 3: focal vs broad dimensionality
  "R/11_pca_sensitivity.R",    # Phase 3: scaling / gene-set sensitivity
  "R/12_umap.R",               # Phase 3: UMAP embedding
  "R/12b_sparse_pca.R",        # Phase 3: sparse PCA
  "R/13_figures.R"             # Phase 3.5: regenerate all figures (unified style)
)

for (s in steps) {
  message("\n==== running ", s, " ====")
  system2("Rscript", s)
}
message("\nAll steps complete. Figures in outputs/figures/, tables in outputs/tables/.")
