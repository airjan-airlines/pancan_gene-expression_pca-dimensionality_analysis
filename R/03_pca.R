# =============================================================================
# 03_pca.R  —  Pancancer PCA backbone (cached)
#
# Reproduces the original PCA (FactoMineR, scale.unit = TRUE by default =
# standardized/correlation PCA) but keeps enough components (ncp = 185) to
# actually run the paper's 185-PC PCR. The original provided code used ncp = 100
# and PCR'd only 100 PCs, so it could NOT reproduce the manuscript's 185-PC PCR
# or its effective-rank-based component count. This fixes that discrepancy.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(FactoMineR))
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

NCP <- 185   # >= effective rank (~184) so PCR-on-185-PCs is reproducible

pca <- cached("pca_full", {
  res <- PCA(prep$expr, ncp = NCP, scale.unit = TRUE, graph = FALSE)
  # Keep only what downstream stages need (full PCA object is large).
  list(
    eig       = res$eig,                    # ALL eigenvalues (not limited by ncp)
    ind_coord = res$ind$coord[, 1:NCP],     # sample scores
    var_coord = res$var$coord[, 1:NCP],     # gene loadings
    ncp       = NCP
  )
})

# ---- Effective rank of the full pancancer expression matrix ------------------
eig <- pca$eig[, 1]
p   <- eig / sum(eig)
eff_rank <- exp(-sum(p * log(p), na.rm = TRUE))

cat(sprintf("\nPCA done: kept %d PCs of %d total eigenvalues\n", NCP, nrow(pca$eig)))
cat(sprintf("Effective rank (pancancer): %.3f  (paper reported 184.285)\n", eff_rank))
cat(sprintf("Cumulative variance at PC185: %.1f%%\n", pca$eig[NCP, 3]))
saveRDS(eff_rank, file.path(PATHS$cache, "eff_rank_pancancer.rds"))
