# =============================================================================
# 13_figures.R  —  Phase 3.5: regenerate the full figure set with unified,
# publication-standard styling (theme_pub + colorblind-safe palettes). Pulls
# from cached results; recomputes only cheap pieces. One script, all figures.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(pls))
FIG <- PATHS$fig
sv <- function(name, plot, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), plot, dpi = 300, width = w, height = h)
  ggsave(file.path(FIG, paste0(name, ".svg")), plot, width = w, height = h)  # vector, no cairo needed
}

prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))
pca  <- readRDS(file.path(PATHS$cache, "pca_full.rds"))
cov  <- readRDS(file.path(PATHS$cache, "sample_covariates.rds"))

ct  <- factor(prep$cancer_type)
bur <- prep$cin$weighted_cin
ind <- as.data.frame(pca$ind_coord[, 1:6]); names(ind) <- paste0("PC", 1:6)
D   <- cbind(ind, cancer_type = ct, burden = bur)
varexp <- round(pca$eig[1:4, 2], 1)

# ---- Figure 1: pancancer PCA (type + burden) --------------------------------
f1a <- ggplot(D, aes(PC1, PC2, color = cancer_type)) +
  geom_point(size = 0.8, alpha = 0.8) + scale_color_cancer() +
  labs(tag = "A", x = sprintf("PC1 (%.1f%%)", varexp[1]),
       y = sprintf("PC2 (%.1f%%)", varexp[2])) +
  guides(color = guide_legend(override.aes = list(size = 2))) + theme_pub()
f1b <- ggplot(D, aes(PC1, PC2, color = burden)) +
  geom_point(size = 0.8, alpha = 0.85) + scale_color_burden() +
  labs(tag = "B", x = sprintf("PC1 (%.1f%%)", varexp[1]),
       y = sprintf("PC2 (%.1f%%)", varexp[2])) + theme_pub()
sv("Fig1_pancancer_pca", f1a + f1b, 11, 4.5)

# ---- Figure 2: PC1-4 ~ SCNA burden regressions ------------------------------
reg_panel <- function(j) {
  tag <- LETTERS[j]
  ggplot(D, aes(burden, .data[[paste0("PC", j)]])) +
    geom_point(aes(color = cancer_type), size = 0.7, alpha = 0.7) +
    geom_smooth(method = "lm", color = "black", linewidth = 0.6, se = TRUE) +
    scale_color_cancer() +
    labs(tag = tag, x = "Weighted SCNA burden", y = sprintf("PC%d", j)) + theme_pub()
}
f2 <- (reg_panel(1) + reg_panel(2)) / (reg_panel(3) + reg_panel(4)) +
  plot_layout(guides = "collect")
sv("Fig2_pc_regressions", f2, 9, 7)

# ---- Figure 3: corrected weighted burden boxplots ---------------------------
sdf <- data.frame(burden = bur, cancer_type = ct)
f3 <- ggplot(sdf, aes(reorder(cancer_type, burden, median), burden, fill = cancer_type)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) + scale_fill_cancer() +
  labs(x = NULL, y = "Weighted SCNA burden") +
  theme_pub() + theme(legend.position = "none",
                      axis.text.x = element_text(angle = 45, hjust = 1))
sv("Fig3_burden_boxplots", f3, 7, 4)

# ---- Figure 4: within-cancer R^2 heatmap (global PC1-4 ~ burden) -------------
hm <- do.call(rbind, lapply(levels(ct), function(cc) {
  di <- D[D$cancer_type == cc, ]
  do.call(rbind, lapply(1:4, function(j) {
    s <- summary(lm(di[[paste0("PC", j)]] ~ di$burden))
    data.frame(cancer = cc, PC = paste0("PC", j),
               R2 = s$r.squared, p = coef(s)[2, 4])
  }))
}))
hm$fdr <- p.adjust(hm$p, "BH")
hm$star <- cut(hm$fdr, c(-Inf,.001,.01,.05,Inf), c("***","**","*",""))
f4 <- ggplot(hm, aes(PC, cancer, fill = R2)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = star), size = 3) +
  scale_fill_viridis_c(option = "rocket", direction = -1, name = expression(R^2)) +
  labs(x = NULL, y = NULL) + theme_pub() +
  theme(axis.line = element_blank(), axis.ticks = element_blank())
sv("Fig4_within_cancer_r2_heatmap", f4, 4.5, 4.5)

# ---- Figure 5: dimensionality (within-cancer dumbbell + pancancer quartile) --
w <- readRDS(file.path(PATHS$cache, "within_dimensionality.rds"))$res
w <- w[w$note == "", ]; w <- w[order(w$er_high - w$er_low), ]
w$type <- factor(w$type, levels = w$type)
long <- rbind(data.frame(type = w$type, burden = "Low",  er = w$er_low),
              data.frame(type = w$type, burden = "High", er = w$er_high))
long$burden <- factor(long$burden, c("Low","High"))
f5a <- ggplot(w) +
  geom_segment(aes(er_low, type, xend = er_high, yend = type), color = "grey70", linewidth = 0.6) +
  geom_point(data = long, aes(er, type, color = burden), size = 2.4) +
  scale_color_manual(values = PAL_LOWHIGH, name = "Burden\ntertile") +
  labs(tag = "A", x = "Effective rank", y = NULL) + theme_pub()

effective_rank <- function(m){ s <- svd(scale(m, TRUE, FALSE))$d; p <- s^2/sum(s^2); exp(-sum(p*log(p), na.rm=TRUE)) }
qs <- cut(bur, quantile(bur, seq(0,1,.25)), include.lowest = TRUE,
          labels = c("Q1","Q2","Q3","Q4"))
qres <- do.call(rbind, lapply(levels(qs), function(q){
  idx <- which(qs == q)
  er <- with_seed(7, sapply(1:100, function(i) effective_rank(prep$expr[sample(idx,50,TRUE),])))
  data.frame(Quartile = q, er = er)
}))
f5b <- ggplot(qres, aes(Quartile, er, fill = Quartile)) +
  geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
  scale_fill_viridis_d(option = "mako", direction = -1) +
  labs(tag = "B", x = "SCNA burden quartile", y = "Effective rank") +
  theme_pub() + theme(legend.position = "none")
sv("Fig5_dimensionality", f5a + f5b + plot_layout(widths = c(1.2, 1)), 10, 4.2)

# ---- Figure 6: UMAP ---------------------------------------------------------
u <- readRDS(file.path(PATHS$cache, "umap.rds"))
u$cancer_type <- factor(u$cancer_type)
f6a <- ggplot(u, aes(UMAP1, UMAP2, color = burden)) + geom_point(size = 0.7, alpha = 0.8) +
  scale_color_burden() + labs(tag = "A") + theme_pub() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
f6b <- ggplot(u, aes(UMAP1, UMAP2, color = cancer_type)) + geom_point(size = 0.7, alpha = 0.8) +
  scale_color_cancer() + labs(tag = "B") +
  guides(color = guide_legend(override.aes = list(size = 2))) + theme_pub() +
  theme(axis.text = element_blank(), axis.ticks = element_blank())
sv("Fig6_umap", f6a + f6b, 11, 4.5)

# ---- Figure 7: PLS scores ---------------------------------------------------
m <- readRDS(file.path(PATHS$cache, "plsr_cv.rds"))
sc <- scores(m)[, 1:2]; colnames(sc) <- c("PLS1","PLS2")
pdat <- data.frame(sc, burden = bur, cancer_type = ct)
f7a <- ggplot(pdat, aes(PLS1, PLS2, color = burden)) + geom_point(size = 0.8, alpha = 0.8) +
  scale_color_burden() + labs(tag = "A") + theme_pub()
f7b <- ggplot(pdat, aes(PLS1, PLS2, color = cancer_type)) + geom_point(size = 0.8, alpha = 0.8) +
  scale_color_cancer() + labs(tag = "B") +
  guides(color = guide_legend(override.aes = list(size = 2))) + theme_pub()
sv("Fig7_pls_scores", f7a + f7b, 11, 4.5)

# ---- Figure 8: type-adjusted effect (meta-analysis forest) ------------------
meta <- read.csv(file.path(PATHS$tab, "phase1b_meta_analysis.csv"))
f8 <- ggplot(meta, aes(pooled_slope, PC)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
  geom_pointrange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.5) +
  labs(x = "Pooled within-cancer slope (PC ~ SCNA burden)  [95% CI]", y = NULL) +
  theme_pub()
sv("Fig8_meta_forest", f8, 5, 3)

cat("regenerated Fig1-Fig8 (png + pdf) with unified styling\n")
