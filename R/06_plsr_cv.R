# =============================================================================
# 06_plsr_cv.R  —  Phase 1c: honest PLSR performance
#
# The paper reports 88.33% "variation in SCNA burden explained" — this is the
# IN-SAMPLE (training) fit of a 14-component PLSR on ~16k predictors, which is
# optimistic. Here we report the cross-validated R^2 / RMSEP as the headline and
# (in a second step) a label-permutation null. Caches the fitted model.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(pls))
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

X <- prep$expr
y <- prep$cin$weighted_cin
NCOMP <- 14

m <- cached("plsr_cv", {
  with_seed(GLOBAL_SEED,
    plsr(y ~ X, ncomp = NCOMP, validation = "CV", segments = 5,
         data = data.frame(y = y, X = I(X)))
  )
})

# R^2 for the response, train vs cross-validated, at NCOMP components
r2_train <- drop(pls::R2(m, estimate = "train", ncomp = NCOMP,
                         intercept = FALSE)$val)
r2_cv    <- drop(pls::R2(m, estimate = "CV",    ncomp = NCOMP,
                         intercept = FALSE)$val)
rmsep_cv <- drop(pls::RMSEP(m, estimate = "CV", ncomp = NCOMP,
                            intercept = FALSE)$val)
sd_y <- sd(y)

cat(sprintf("\nPLSR (%d comp) on %d samples x %d genes\n", NCOMP, nrow(X), ncol(X)))
cat(sprintf("  TRAINING R^2 (what the paper reported): %.1f%%\n", 100 * r2_train))
cat(sprintf("  CROSS-VALIDATED R^2 (honest):           %.1f%%\n", 100 * r2_cv))
cat(sprintf("  CV RMSEP: %.2f  (sd of SCNA burden = %.2f)\n", rmsep_cv, sd_y))

res <- list(r2_train = r2_train, r2_cv = r2_cv, rmsep_cv = rmsep_cv, sd_y = sd_y)
saveRDS(res, file.path(PATHS$cache, "plsr_cv_metrics.rds"))
