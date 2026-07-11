# =============================================================================
# 08_aneuploidy.R  —  Phase 2b: orthogonal burden metric (Taylor 2018)
#
# (1) Validate the study's GISTIC-summed weighted burden against an independent,
#     arm-level aneuploidy score (AS).
# (2) Re-test the within-cancer dimensionality result using AS as the burden
#     metric, to show it is not an artifact of our particular metric.
# =============================================================================

source("R/00_setup.R")
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

effective_rank <- function(mat) {
  s <- svd(scale(mat, center = TRUE, scale = FALSE))$d
  p <- s^2 / sum(s^2); exp(-sum(p * log(p), na.rm = TRUE))
}

an <- read.delim("data_external/aneuploidy_scores.txt", check.names = FALSE,
                 stringsAsFactors = FALSE)
an$bc15 <- substr(an$Sample, 1, 15)
samp15  <- substr(tcga16(rownames(prep$expr)), 1, 15)
idx <- match(samp15, an$bc15)
AS  <- suppressWarnings(as.numeric(an$`Aneuploidy Score`[idx]))

d <- data.frame(cancer_type = prep$cancer_type,
                weighted_cin = prep$cin$weighted_cin, AS = AS)
n_match <- sum(!is.na(d$AS))
cat(sprintf("\nAneuploidy score merged for %d / %d samples (%.0f%%)\n",
            n_match, nrow(d), 100 * n_match / nrow(d)))

# ---- (1) Metric validation ---------------------------------------------------
r_all <- cor(d$weighted_cin, d$AS, use = "complete.obs")
cat(sprintf("\n[Validation] cor(weighted GISTIC burden, aneuploidy score) = %.3f\n", r_all))
wc <- sapply(split(d, d$cancer_type), function(g)
  if (sum(!is.na(g$AS)) > 5) cor(g$weighted_cin, g$AS, use = "complete.obs") else NA)
cat("Within-cancer correlations:\n"); print(round(wc, 2))
cat(sprintf("median within-cancer r = %.2f\n", median(wc, na.rm = TRUE)))

# ---- (2) Within-cancer dimensionality using AS -------------------------------
X <- prep$expr; ct <- prep$cancer_type; B <- 100
rows <- list()
for (type in sort(unique(ct))) {
  i <- which(ct == type & !is.na(AS))
  if (length(i) < 60) { rows[[type]] <- data.frame(type=type, delta=NA, note="few"); next }
  b <- AS[i]; q <- quantile(b, c(1/3, 2/3))
  low_i <- i[b <= q[1]]; high_i <- i[b >= q[2]]
  if (length(low_i) < 20 || length(high_i) < 20) { rows[[type]] <- data.frame(type=type, delta=NA, note="few"); next }
  k <- min(30, length(low_i), length(high_i))
  el <- eh <- numeric(B)
  with_seed(3000 + as.integer(factor(type, levels=sort(unique(ct)))), {
    for (bn in seq_len(B)) {
      el[bn] <- effective_rank(X[sample(low_i,  k, TRUE), , drop=FALSE])
      eh[bn] <- effective_rank(X[sample(high_i, k, TRUE), , drop=FALSE])
    }
  })
  rows[[type]] <- data.frame(type=type, delta=mean(eh)-mean(el), note="")
}
res <- do.call(rbind, rows); rownames(res) <- NULL
ok <- res[res$note == "", ]
cat(sprintf("\n[AS-based dimensionality] high>low in %d/%d types | mean delta %+.3f | sign p = %.4f\n",
            sum(ok$delta > 0), nrow(ok), mean(ok$delta),
            binom.test(sum(ok$delta > 0), nrow(ok))$p.value))

write.csv(data.frame(cancer_type=names(wc), r_burden_vs_AS=round(wc,3)),
          file.path(PATHS$tab, "phase2b_metric_validation.csv"), row.names = FALSE)
saveRDS(list(r_all=r_all, within_r=wc, as_dim=res), file.path(PATHS$cache, "aneuploidy.rds"))
