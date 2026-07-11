# Phase 3: within-cancer dimensionality for FOCAL vs BROAD burden separately
# (resolves the Phase 2b question of which SCNA class drives dimensionality)
source("R/00_setup.R")
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))
B    <- readRDS(file.path(PATHS$cache, "scna_submetrics.rds"))

effective_rank <- function(mat) {
  s <- svd(scale(mat, center = TRUE, scale = FALSE))$d
  p <- s^2 / sum(s^2); exp(-sum(p * log(p), na.rm = TRUE))
}
X <- prep$expr; ct <- prep$cancer_type; Bn <- 100

test_metric <- function(burden) {
  rows <- list()
  for (type in sort(unique(ct))) {
    i <- which(ct == type)
    b <- burden[i]; q <- quantile(b, c(1/3, 2/3), na.rm = TRUE)
    low_i <- i[b <= q[1]]; high_i <- i[b >= q[2]]
    if (length(low_i) < 20 || length(high_i) < 20 || q[1] == q[2]) next
    k <- min(30, length(low_i), length(high_i)); el <- eh <- numeric(Bn)
    with_seed(4000 + as.integer(factor(type, levels = sort(unique(ct)))), {
      for (bb in seq_len(Bn)) {
        el[bb] <- effective_rank(X[sample(low_i,  k, TRUE), , drop = FALSE])
        eh[bb] <- effective_rank(X[sample(high_i, k, TRUE), , drop = FALSE])
      }
    })
    rows[[type]] <- data.frame(type = type, delta = mean(eh) - mean(el))
  }
  do.call(rbind, rows)
}

for (nm in c("focal","broad")) {
  r <- test_metric(B[[nm]])
  cat(sprintf("\n[%s burden] high>low in %d/%d types | mean delta %+.3f | sign p = %.4f\n",
              nm, sum(r$delta > 0), nrow(r), mean(r$delta),
              binom.test(sum(r$delta > 0), nrow(r))$p.value))
}
