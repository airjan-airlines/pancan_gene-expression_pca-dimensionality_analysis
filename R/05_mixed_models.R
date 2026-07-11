# =============================================================================
# 05_mixed_models.R  —  Phase 1b: cancer-type-aware modeling
#
# (1) Mixed-effects models: PC ~ SCNA burden + (1 | cancer_type), with/without
#     purity. Properly treats the 12 cancer types as a grouping factor instead
#     of the original pooled lm() that ignored the nesting.
# (2) Random-effects meta-analysis (metafor) of the 12 within-cancer SCNA
#     slopes -> pooled effect + 95% CI + heterogeneity (I^2). This is the honest
#     "does burden matter within cancer type" summary.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages({ library(lme4); library(metafor) })

prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))
pca  <- readRDS(file.path(PATHS$cache, "pca_full.rds"))
cov  <- readRDS(file.path(PATHS$cache, "sample_covariates.rds"))   # has purity

d <- data.frame(
  cancer_type  = factor(prep$cancer_type),
  weighted_cin = prep$cin$weighted_cin,
  purity       = cov$purity,
  pc1 = pca$ind_coord[,1], pc2 = pca$ind_coord[,2],
  pc3 = pca$ind_coord[,3], pc4 = pca$ind_coord[,4]
)

# normal-approx p from a t-value (n is large; avoids needing lmerTest)
pz <- function(t) 2 * pnorm(-abs(t))

cat("\n===== (1) Mixed-effects models: PC ~ burden + (1|cancer_type) =====\n")
mm_rows <- list()
for (pc in paste0("pc", 1:4)) {
  m1 <- lmer(as.formula(paste(pc, "~ weighted_cin + (1|cancer_type)")), data = d, REML = TRUE)
  b1 <- summary(m1)$coefficients["weighted_cin", ]
  dd <- d[!is.na(d$purity), ]
  m2 <- lmer(as.formula(paste(pc, "~ weighted_cin + purity + (1|cancer_type)")), data = dd, REML = TRUE)
  b2 <- summary(m2)$coefficients["weighted_cin", ]
  mm_rows[[pc]] <- data.frame(
    PC = toupper(pc),
    beta_mixed        = round(b1["Estimate"], 4), p_mixed        = signif(pz(b1["t value"]), 3),
    beta_mixed_purity = round(b2["Estimate"], 4), p_mixed_purity = signif(pz(b2["t value"]), 3)
  )
}
mm <- do.call(rbind, mm_rows); rownames(mm) <- NULL
print(mm, row.names = FALSE)
write.csv(mm, file.path(PATHS$tab, "phase1b_mixed_models.csv"), row.names = FALSE)

cat("\n===== (2) Random-effects meta-analysis of within-cancer slopes =====\n")
meta_rows <- list()
for (pc in paste0("pc", 1:4)) {
  ests <- lapply(levels(d$cancer_type), function(ct) {
    di <- d[d$cancer_type == ct, ]
    m  <- lm(as.formula(paste(pc, "~ weighted_cin")), di)
    s  <- summary(m)$coefficients
    if (!"weighted_cin" %in% rownames(s)) return(NULL)
    data.frame(cancer = ct, yi = s["weighted_cin","Estimate"], sei = s["weighted_cin","Std. Error"])
  })
  ests <- do.call(rbind, ests)
  rr <- rma(yi = ests$yi, sei = ests$sei, method = "REML")
  meta_rows[[pc]] <- data.frame(
    PC = toupper(pc),
    pooled_slope = round(as.numeric(rr$beta), 4),
    ci_low  = round(rr$ci.lb, 4), ci_high = round(rr$ci.ub, 4),
    p = signif(rr$pval, 3),
    I2 = round(rr$I2, 1),
    n_types_sig = sum(p.adjust(2*pnorm(-abs(ests$yi/ests$sei)), "BH") < 0.05)
  )
}
meta <- do.call(rbind, meta_rows); rownames(meta) <- NULL
print(meta, row.names = FALSE)
write.csv(meta, file.path(PATHS$tab, "phase1b_meta_analysis.csv"), row.names = FALSE)

cat("\nRead: 'pooled_slope' with CI excluding 0 = a consistent within-cancer",
    "\nSCNA effect that is NOT just between-type differences. I2 = heterogeneity.\n")
