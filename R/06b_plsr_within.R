# =============================================================================
# 06b_plsr_within.R  —  Phase 1c cont.: is PLSR predicting burden WITHIN cancer
# type, or just inferring lineage? Residualize X and y on cancer type (remove
# per-type means), then CV-PLSR on the residuals. Also a label-permutation null.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(pls))
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

X  <- prep$expr
y  <- prep$cin$weighted_cin
ct <- factor(prep$cancer_type)
NCOMP <- 14

# center within cancer type (removes between-lineage differences)
center_within <- function(M, g) {
  mm <- M
  for (lev in levels(g)) {
    i <- g == lev
    mm[i, ] <- sweep(M[i, , drop = FALSE], 2, colMeans(M[i, , drop = FALSE]))
  }
  mm
}
cv_r2 <- function(Xm, yv, seed = GLOBAL_SEED) {
  with_seed(seed, {
    m <- plsr(yv ~ Xm, ncomp = NCOMP, validation = "CV", segments = 5,
              data = data.frame(yv = yv, Xm = I(Xm)))
    drop(pls::R2(m, estimate = "CV", ncomp = NCOMP, intercept = FALSE)$val)
  })
}

Xw <- center_within(X, ct)
yw <- y - ave(y, ct)                    # within-type residual burden

r2_within <- cv_r2(Xw, yw)
cat(sprintf("\nWithin-cancer-residualized CV R^2: %.1f%%\n", 100 * r2_within))
cat("  (predictive power for burden variation that is NOT explained by lineage)\n")

# ---- Permutation null (raw y shuffled) --------------------------------------
NPERM <- 15
cat(sprintf("\nPermutation null (%d shuffles of burden labels)...\n", NPERM))
null_r2 <- numeric(NPERM)
for (k in seq_len(NPERM)) {
  null_r2[k] <- cv_r2(X, sample(y), seed = 1000 + k)
  cat(".")
}
cat("\n")
obs <- readRDS(file.path(PATHS$cache, "plsr_cv_metrics.rds"))$r2_cv
pval <- (sum(null_r2 >= obs) + 1) / (NPERM + 1)
cat(sprintf("Observed CV R^2 = %.3f | null max = %.3f, mean = %.3f | perm p = %.3g\n",
            obs, max(null_r2), mean(null_r2), pval))

saveRDS(list(r2_within = r2_within, null_r2 = null_r2, obs = obs, perm_p = pval),
        file.path(PATHS$cache, "plsr_within_null.rds"))
