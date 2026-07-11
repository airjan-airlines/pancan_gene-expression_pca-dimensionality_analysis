# =============================================================================
# 04_purity.R  —  Phase 1a: tumor-purity adjustment
#
# Tests whether the paper's core associations survive controlling for tumor
# purity (ABSOLUTE, Taylor 2018). The immune-down result is the classic purity
# artifact, so we test it explicitly with a standard cytotoxic/immune panel.
# Also merges ABSOLUTE "Subclonal genome fraction" for later ITH work (2c).
# =============================================================================

source("R/00_setup.R")
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))
pca  <- readRDS(file.path(PATHS$cache, "pca_full.rds"))

# ---- Merge ABSOLUTE purity by 16-char barcode --------------------------------
pur <- read.delim("data_external/absolute_purity.txt", check.names = FALSE,
                  stringsAsFactors = FALSE)
pur$bc16 <- substr(pur$sample, 1, 16)
samp_bc  <- tcga16(rownames(prep$expr))

idx <- match(samp_bc, pur$bc16)
purity   <- pur$purity[idx]
subclon  <- pur$`Subclonal genome fraction`[idx]

dat <- data.frame(
  cancer_type  = factor(prep$cancer_type),
  weighted_cin = prep$cin$weighted_cin,
  purity       = purity,
  subclonal    = subclon,
  pc1 = pca$ind_coord[, 1], pc2 = pca$ind_coord[, 2],
  pc3 = pca$ind_coord[, 3], pc4 = pca$ind_coord[, 4]
)
saveRDS(dat, file.path(PATHS$cache, "sample_covariates.rds"))

n_match <- sum(!is.na(dat$purity))
cat(sprintf("\nPurity merged for %d / %d samples (%.0f%%)\n",
            n_match, nrow(dat), 100 * n_match / nrow(dat)))

# ---- Confound magnitude: SCNA burden vs purity -------------------------------
ct <- cor.test(dat$weighted_cin, dat$purity, use = "complete.obs")
cat(sprintf("\n[Confound] cor(SCNA burden, purity) = %.3f  (p = %.2g)\n",
            ct$estimate, ct$p.value))

# ---- Immune signature (standard cytotoxic / leukocyte panel) -----------------
sym <- sub("\\|.*", "", colnames(prep$expr))
immune_genes <- c("CD8A","CD8B","GZMA","GZMB","PRF1","IFNG","NKG7","CD2",
                  "CD3D","CD3E","CD3G","CD247","CXCL9","CXCL10","GZMK","KLRK1")
have <- immune_genes[immune_genes %in% sym]
cat(sprintf("\nImmune panel: %d/%d genes found (%s)\n",
            length(have), length(immune_genes), paste(have, collapse = ",")))
imm_cols <- which(sym %in% have)
dat$immune <- rowMeans(prep$expr[, imm_cols, drop = FALSE])

# ---- Helper: report SCNA coefficient across nested models --------------------
report <- function(resp, label) {
  f0 <- as.formula(paste(resp, "~ weighted_cin"))
  f1 <- as.formula(paste(resp, "~ weighted_cin + purity"))
  f2 <- as.formula(paste(resp, "~ weighted_cin + purity + cancer_type"))
  d  <- dat[!is.na(dat$purity), ]
  rows <- lapply(list(base = f0, `+purity` = f1, `+purity+type` = f2), function(f) {
    m <- lm(f, d); s <- summary(m)$coefficients
    b <- s["weighted_cin", ]
    data.frame(coef = round(b[1], 4), p = signif(b[4], 3))
  })
  out <- do.call(rbind, rows)
  out$model <- rownames(out)
  cat(sprintf("\n--- %s ---\n", label))
  print(out[, c("model", "coef", "p")], row.names = FALSE)
}

report("immune", "Immune signature ~ SCNA burden (does immune-down survive purity?)")
for (pc in paste0("pc", 1:4))
  report(pc, paste0(toupper(pc), " ~ SCNA burden"))

cat("\nInterpretation: if the SCNA coefficient keeps its sign and significance",
    "\nfrom 'base' to '+purity', the association is not a purity artifact.\n")
