# =============================================================================
# 02_scna_summary.R  —  SCNA burden across cancer types (Figure 3, Table S2)
# Uses the CORRECTLY-labeled weighted burden. Also emits the unweighted version
# actually shown in the original paper so the two can be compared.
# =============================================================================

source("R/00_setup.R")
prep <- readRDS(file.path(PATHS$cache, "prepared_data.rds"))

sdf <- data.frame(
  weighted   = prep$cin$weighted_cin,
  unweighted = prep$cin$unweighted_cin,
  CancerType = prep$cancer_type
)

summarise_burden <- function(v, g) {
  data.frame(CancerType = g, value = v) %>%
    group_by(CancerType) %>%
    summarise(n = n(),
              median = median(value), IQR = IQR(value),
              mean = round(mean(value), 3), sd = round(sd(value), 3),
              min = min(value), max = max(value), .groups = "drop") %>%
    arrange(median)
}

tab_weighted   <- summarise_burden(sdf$weighted,   sdf$CancerType)   # CORRECT
tab_unweighted <- summarise_burden(sdf$unweighted, sdf$CancerType)   # what paper showed

write.csv(tab_weighted,   file.path(PATHS$tab, "tableS2_weighted_CORRECTED.csv"),   row.names = FALSE)
write.csv(tab_unweighted, file.path(PATHS$tab, "tableS2_unweighted_as_published.csv"), row.names = FALSE)

# ---- Figure 3 (corrected, weighted) -----------------------------------------
box_scna <- ggplot(sdf, aes(x = reorder(CancerType, weighted, median),
                            y = weighted, fill = CancerType)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_paper() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "none") +
  labs(title = "Weighted SCNA Burden Across Cancer Types",
       x = "Cancer Type", y = "Weighted SCNA Burden")
ggsave(file.path(PATHS$fig, "fig3_scna_boxplots_CORRECTED.png"), box_scna,
       dpi = 300, width = 8, height = 5)

# ---- Report the difference --------------------------------------------------
cat("\n=== Table S2 comparison (median SCNA burden by cancer type) ===\n")
cmp <- merge(
  tab_weighted[, c("CancerType","median","mean","max")],
  tab_unweighted[, c("CancerType","median","mean","max")],
  by = "CancerType", suffixes = c("_weighted_CORRECT", "_unweighted_PUBLISHED")
)
cmp <- cmp[order(cmp$median_weighted_CORRECT), ]
print(cmp, row.names = FALSE)

cat("\nPublished Table S2 medians (LAML..OV): 0,4,7,14,15,21,22,22.5,25,29,31,35\n")
cat("If those match the *unweighted* column, the published table was mislabeled.\n")
