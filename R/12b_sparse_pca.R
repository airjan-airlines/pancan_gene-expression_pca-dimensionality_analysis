# =============================================================================
# 12b_sparse_pca.R  —  Phase 3: sparse PCA (promised in the Discussion).
# Sparse loadings give directly interpretable gene sets per component. Run on
# the top-variance genes for tractability; test whether a sparse axis recovers
# the SCNA-burden signal and report its genes.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(elasticnet))
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

# elasticnet::spca scales poorly in the number of predictors, so we restrict to
# the top-variance genes (the axes of interest live there anyway).
X <- prep$expr; y <- prep$cin$weighted_cin
v <- apply(X, 2, var)
top <- order(v, decreasing = TRUE)[1:500]
Xt  <- scale(X[, top], center = TRUE, scale = FALSE)

K <- 3
sp <- with_seed(GLOBAL_SEED,
  spca(Xt, K = K, para = rep(30, K), type = "predictor", sparse = "varnum"))

scores <- Xt %*% sp$loadings
cat(sprintf("\nSparse PCA: %d components, 30 nonzero genes each. Var explained: %s%%\n",
            K, paste(round(sp$pev * 100, 1), collapse = ", ")))
cat("\n|correlation| of each sparse component with SCNA burden:\n")
for (j in 1:K) cat(sprintf("  sPC%d: |r| = %.3f\n", j, abs(cor(scores[, j], y))))

best <- which.max(abs(cor(scores, y)))
genes <- sub("\\|.*", "", colnames(Xt)[sp$loadings[, best] != 0])
cat(sprintf("\nMost burden-associated sparse component: sPC%d\n", best))
cat("Its genes:\n"); print(genes)
saveRDS(list(loadings = sp$loadings, pev = sp$pev, best = best, genes = genes),
        file.path(PATHS$cache, "sparse_pca.rds"))
