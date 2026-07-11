# =============================================================================
# install_packages.R  —  One-time, gentle package install.
# Run this ONCE if you are setting up on a fresh machine. It only installs
# packages that are actually missing; it will not touch anything already there.
# No renv, no library reshuffling — plain install.packages / BiocManager.
# =============================================================================

cran_pkgs <- c(
  # original paper
  "data.table", "dplyr", "tidyr", "ggplot2", "FactoMineR", "factoextra",
  "patchwork", "svglite", "pls", "plsVarSel", "BiocManager",
  # added for the improvement analyses
  "lme4",        # mixed-effects models (Phase 1b)
  "metafor",     # random-effects meta-analysis (Phase 1b)
  "uwot",        # UMAP (Phase 3)
  "elasticnet"   # sparse PCA (Phase 3)
)
bioc_pkgs <- c("clusterProfiler", "org.Hs.eg.db")

missing_cran <- cran_pkgs[!cran_pkgs %in% rownames(installed.packages())]
if (length(missing_cran)) {
  message("Installing missing CRAN packages: ", paste(missing_cran, collapse = ", "))
  install.packages(missing_cran, repos = "https://cloud.r-project.org")
} else message("All CRAN packages already installed.")

missing_bioc <- bioc_pkgs[!bioc_pkgs %in% rownames(installed.packages())]
if (length(missing_bioc)) {
  message("Installing missing Bioconductor packages: ", paste(missing_bioc, collapse = ", "))
  BiocManager::install(missing_bioc, update = FALSE, ask = FALSE)
} else message("All Bioconductor packages already installed.")

message("Done. See results/sessionInfo.txt for the exact versions used.")
