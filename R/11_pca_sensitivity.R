# =============================================================================
# 11_pca_sensitivity.R  —  Phase 3: is the PC-burden link robust to analytic
# choices? Vary (a) scaling: correlation (scaled) vs covariance (unscaled) PCA,
# and (b) gene set: all genes vs top-variance subsets. Uses fast truncated SVD
# (irlba) so each variant runs in seconds.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages({ library(irlba); library(lme4) })
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

X   <- prep$expr
y   <- prep$cin$weighted_cin
ctf <- factor(prep$cancer_type)
pz  <- function(t) 2 * pnorm(-abs(t))

# scores of the top-k PCs for a given preprocessing
pc_scores <- function(mat, scale = FALSE, k = 6) {
  mat <- scale(mat, center = TRUE, scale = scale)
  mat[is.na(mat)] <- 0
  s <- irlba(mat, nv = k)
  s$u %*% diag(s$d)
}

# association of PC1/PC2 with burden, pooled |r| and mixed-model p
assoc <- function(sc, label) {
  out <- lapply(1:2, function(j) {
    d <- data.frame(pc = sc[, j], y = y, ct = ctf)
    r <- abs(cor(d$pc, d$y))
    m <- lmer(pc ~ y + (1 | ct), data = d)
    b <- summary(m)$coefficients["y", ]
    data.frame(variant = label, PC = paste0("PC", j),
               abs_r = round(r, 3), mixed_p = signif(pz(b["t value"]), 3))
  })
  do.call(rbind, out)
}

res <- rbind(
  assoc(pc_scores(X, scale = FALSE), "unscaled (covariance)"),
  assoc(pc_scores(X, scale = TRUE),  "scaled (correlation)"),
  {
    v <- apply(X, 2, var); top <- order(v, decreasing = TRUE)[1:2000]
    assoc(pc_scores(X[, top], scale = FALSE), "top 2000 var genes")
  },
  {
    v <- apply(X, 2, var); top <- order(v, decreasing = TRUE)[1:5000]
    assoc(pc_scores(X[, top], scale = FALSE), "top 5000 var genes")
  }
)
rownames(res) <- NULL
cat("\n===== PC1/PC2 vs SCNA burden across analytic choices =====\n")
print(res, row.names = FALSE)
cat("\nRobust if |r| and significance are stable across variants.\n")
write.csv(res, file.path(PATHS$tab, "phase3_pca_sensitivity.csv"), row.names = FALSE)
