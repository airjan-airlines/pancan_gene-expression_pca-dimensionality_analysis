# =============================================================================
# 10_scna_submetrics.R  —  Phase 3: decompose SCNA burden (focal/broad, amp/del)
#
# Phase 2b hinted the dimensionality effect is driven by total (incl. focal)
# burden more than broad aneuploidy. Here we split the 84 GISTIC peaks into
# focal (<3 Mb wide peak) vs broad (>=3 Mb) and amplification vs deletion, build
# separate weighted burdens, and re-test the key associations with each.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(lme4))
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))
cov  <- readRDS(file.path(PATHS$cache, "sample_covariates.rds"))
pca  <- readRDS(file.path(PATHS$cache, "pca_full.rds"))
pz   <- function(t) 2 * pnorm(-abs(t))

# ---- classify the 84 peaks ---------------------------------------------------
scna <- read.delim(PATHS$scna, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
disc <- scna[1:84, 10:ncol(scna)]
disc <- disc[, !vapply(disc, function(x) all(is.na(x)), logical(1))]   # drop phantom col

is_amp <- grepl("Amplification", scna$"Unique Name"[1:84])
wpl    <- scna$"Wide Peak Limits"[1:84]
width  <- vapply(wpl, function(s){
  m <- regmatches(s, regexec("chr[0-9XY]+:([0-9]+)-([0-9]+)", s))[[1]]
  if (length(m) < 3) NA_real_ else as.numeric(m[3]) - as.numeric(m[2])
}, numeric(1))
is_focal <- width < 3e6

subs <- list(
  total = rep(TRUE, 84), focal = is_focal, broad = !is_focal,
  amp   = is_amp,       del   = !is_amp
)
burden <- sapply(subs, function(sel) colSums(disc[sel, , drop = FALSE]))   # peaks x samples -> per sample
rownames(burden) <- colnames(disc)

# ---- align to study samples --------------------------------------------------
bc16 <- tcga16(rownames(prep$expr))
idx  <- match(bc16, substr(rownames(burden), 1, 16))
B <- as.data.frame(burden[idx, ])
B$cancer_type <- factor(prep$cancer_type)
B$subclonal   <- cov$subclonal
B$purity      <- cov$purity
B$pc2         <- pca$ind_coord[, 2]
B$AS_check    <- NULL

cat("\n[Sub-metric correlations with total weighted burden]\n")
for (nm in c("focal","broad","amp","del"))
  cat(sprintf("  %-6s r = %.3f\n", nm, cor(B[[nm]], B$total, use = "complete.obs")))

cat("\n[PC2 ~ sub-metric + (1|cancer_type)]  (PC2 = the robust axis)\n")
for (nm in c("total","focal","broad","amp","del")) {
  m <- lmer(as.formula(paste("pc2 ~", nm, "+ (1|cancer_type)")), data = B)
  b <- summary(m)$coefficients[nm, ]
  cat(sprintf("  %-6s beta = %+.4f, p = %.2g\n", nm, b["Estimate"], pz(b["t value"])))
}

cat("\n[Subclonal ITH ~ sub-metric + (1|cancer_type)]\n")
for (nm in c("total","focal","broad","amp","del")) {
  d <- B[!is.na(B$subclonal), ]
  m <- lmer(as.formula(paste("subclonal ~", nm, "+ (1|cancer_type)")), data = d)
  b <- summary(m)$coefficients[nm, ]
  cat(sprintf("  %-6s beta = %+.5f, p = %.2g\n", nm, b["Estimate"], pz(b["t value"])))
}

saveRDS(B, file.path(PATHS$cache, "scna_submetrics.rds"))
cat("\nsaved sub-metric burdens for the within-cancer dimensionality re-test.\n")
