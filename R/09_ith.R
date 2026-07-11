# =============================================================================
# 09_ith.R  —  Phase 2c: direct intra-tumor heterogeneity (ITH) test
#
# The paper infers "SCNAs contribute to ITH" from transcriptomic effective rank.
# But effective rank of a GROUP of tumors measures INTER-tumor diversity, not
# INTRA-tumor heterogeneity. Here we test the ITH claim DIRECTLY using the
# ABSOLUTE per-sample subclonal genome fraction (a DNA-based intra-tumor
# heterogeneity measure), with cancer type and purity controlled.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(lme4))
cov <- readRDS(file.path(PATHS$cache, "sample_covariates.rds"))

d <- cov[!is.na(cov$subclonal) & !is.na(cov$weighted_cin), ]
d$cancer_type <- factor(d$cancer_type)
cat(sprintf("\nSamples with subclonal genome fraction: %d\n", nrow(d)))
cat(sprintf("subclonal fraction range %.3f–%.3f, mean %.3f\n",
            min(d$subclonal), max(d$subclonal), mean(d$subclonal)))

pz <- function(t) 2 * pnorm(-abs(t))

r <- cor.test(d$weighted_cin, d$subclonal)
cat(sprintf("\n[Direct ITH] cor(SCNA burden, subclonal genome fraction) = %.3f (p = %.2g)\n",
            r$estimate, r$p.value))

m1 <- lmer(subclonal ~ weighted_cin + (1 | cancer_type), data = d)
b1 <- summary(m1)$coefficients["weighted_cin", ]
dd <- d[!is.na(d$purity), ]
m2 <- lmer(subclonal ~ weighted_cin + purity + (1 | cancer_type), data = dd)
b2 <- summary(m2)$coefficients["weighted_cin", ]

cat("\nMixed model: subclonal ~ SCNA burden + (1|cancer_type)\n")
cat(sprintf("  burden beta = %.5f, p = %.3g\n", b1["Estimate"], pz(b1["t value"])))
cat("Mixed model + purity:\n")
cat(sprintf("  burden beta = %.5f, p = %.3g\n", b2["Estimate"], pz(b2["t value"])))

# within-cancer direction count
wc <- sapply(split(d, d$cancer_type), function(g)
  if (nrow(g) > 15) coef(lm(subclonal ~ weighted_cin, g))[2] else NA)
cat(sprintf("\nWithin-cancer slopes positive in %d/%d types\n",
            sum(wc > 0, na.rm = TRUE), sum(!is.na(wc))))

saveRDS(list(cor = r$estimate, cor_p = r$p.value,
             mixed_beta = b1["Estimate"], mixed_p = pz(b1["t value"]),
             mixed_purity_beta = b2["Estimate"], mixed_purity_p = pz(b2["t value"]),
             within = wc), file.path(PATHS$cache, "ith.rds"))
