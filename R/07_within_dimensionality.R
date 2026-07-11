# =============================================================================
# 07_within_dimensionality.R  —  Phase 2a: dimensionality WITHIN cancer type
#
# The paper's effective-rank-vs-burden result pools all cancers into SCNA
# quartiles. But high-burden quartiles mix more cancer types, and heterogeneous
# mixtures have higher effective rank regardless of SCNA — a compositional
# confound. Here we compare effective rank in high- vs low-burden subsets
# WITHIN each cancer type (identical lineage), removing that confound entirely.
# =============================================================================

source("R/00_setup.R")
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

# effective rank = exp(Shannon entropy of the normalized eigenvalue spectrum)
effective_rank <- function(mat) {
  s <- svd(scale(mat, center = TRUE, scale = FALSE))$d
  p <- s^2 / sum(s^2)
  exp(-sum(p * log(p), na.rm = TRUE))
}

X  <- prep$expr
y  <- prep$cin$weighted_cin
ct <- prep$cancer_type

B        <- 100    # bootstrap resamples per group
MIN_GRP  <- 20     # need at least this many samples in each burden tertile

rows <- list(); boot_long <- list()
for (type in sort(unique(ct))) {
  i <- which(ct == type)
  b <- y[i]
  q <- quantile(b, c(1/3, 2/3), na.rm = TRUE)
  low_i  <- i[b <= q[1]]
  high_i <- i[b >= q[2]]
  if (length(low_i) < MIN_GRP || length(high_i) < MIN_GRP) {
    rows[[type]] <- data.frame(type = type, note = "skipped (too few)",
                               n_low = length(low_i), n_high = length(high_i),
                               er_low = NA, er_high = NA, delta = NA)
    next
  }
  k <- min(30, length(low_i), length(high_i))
  er_low <- er_high <- numeric(B)
  with_seed(2000 + as.integer(factor(type, levels = sort(unique(ct)))), {
    for (bnum in seq_len(B)) {
      er_low[bnum]  <- effective_rank(X[sample(low_i,  k, replace = TRUE), , drop = FALSE])
      er_high[bnum] <- effective_rank(X[sample(high_i, k, replace = TRUE), , drop = FALSE])
    }
  })
  rows[[type]] <- data.frame(
    type = type, note = "", n_low = length(low_i), n_high = length(high_i),
    er_low = mean(er_low), er_high = mean(er_high),
    delta = mean(er_high) - mean(er_low)
  )
  boot_long[[type]] <- rbind(
    data.frame(type = type, burden = "Low",  er = er_low),
    data.frame(type = type, burden = "High", er = er_high)
  )
}
res <- do.call(rbind, rows); rownames(res) <- NULL
boot_df <- do.call(rbind, boot_long)

cat("\n===== Effective rank: high- vs low-burden WITHIN cancer type =====\n")
print(res[, c("type","n_low","n_high","er_low","er_high","delta","note")],
      row.names = FALSE, digits = 4)

ok <- res[res$note == "", ]
cat(sprintf("\nCancer types tested: %d | high > low in %d/%d\n",
            nrow(ok), sum(ok$delta > 0), nrow(ok)))
pt <- wilcox.test(ok$er_high, ok$er_low, paired = TRUE)
st <- binom.test(sum(ok$delta > 0), nrow(ok))
cat(sprintf("Paired Wilcoxon (per-type mean ER, high vs low): p = %.4f\n", pt$p.value))
cat(sprintf("Sign test (types with high>low): p = %.4f\n", st$p.value))
cat(sprintf("Mean within-type delta (ER_high - ER_low): %+.3f\n", mean(ok$delta)))

write.csv(res, file.path(PATHS$tab, "phase2a_within_cancer_effrank.csv"), row.names = FALSE)
saveRDS(list(res = res, boot = boot_df, wilcox_p = pt$p.value,
             sign_p = st$p.value, mean_delta = mean(ok$delta)),
        file.path(PATHS$cache, "within_dimensionality.rds"))
