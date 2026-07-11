# =============================================================================
# 12_umap.R  —  Phase 3: UMAP embedding (promised in the Discussion, never run)
# Non-linear embedding on the top 50 PCs, colored by SCNA burden and cancer type
# to show the burden gradient survives a non-linear projection.
# =============================================================================

source("R/00_setup.R")
suppressPackageStartupMessages(library(uwot))
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))
pca  <- readRDS(file.path(PATHS$cache, "pca_full.rds"))

emb <- with_seed(GLOBAL_SEED,
  umap(pca$ind_coord[, 1:50], n_neighbors = 15, min_dist = 0.3, metric = "euclidean"))

d <- data.frame(UMAP1 = emb[, 1], UMAP2 = emb[, 2],
                burden = prep$cin$weighted_cin, cancer_type = prep$cancer_type)

p_burden <- ggplot(d, aes(UMAP1, UMAP2, color = burden)) +
  geom_point(size = 0.9, alpha = 0.8) +
  scale_color_gradient(low = "#4C78A8", high = "#E45756", name = "Weighted\nSCNA burden") +
  labs(title = "A  UMAP colored by SCNA burden") + theme_paper() +
  theme(axis.text = element_blank(), panel.grid = element_blank())

p_type <- ggplot(d, aes(UMAP1, UMAP2, color = cancer_type)) +
  geom_point(size = 0.9, alpha = 0.8) +
  labs(title = "B  UMAP colored by cancer type", color = "Cancer type") + theme_paper() +
  theme(axis.text = element_blank(), panel.grid = element_blank())

comb <- p_burden + p_type
ggsave(file.path(PATHS$fig, "fig_umap.png"), comb, dpi = 300, width = 12, height = 5)
saveRDS(d, file.path(PATHS$cache, "umap.rds"))
cat("saved fig_umap.png\n")
