library(data.table)
library(dplyr)
library(tidyr)
library(ggplot2)
library(FactoMineR)
library(factoextra)
library(patchwork)
library(extrafont)
library(svglite)

font_import()
loadfonts(device = "pdf")

set.seed(42)

file_path <- "PanCan12.3602-corrected-v3.txt"

header_rows <- fread(file_path, sep = "\t", nrows = 2, header = FALSE)

combined_columns <- paste(header_rows[1, ], header_rows[2, ], sep = "_")

df <- fread(file_path, sep = "\t", skip = 2, header = FALSE)
colnames(df) <- combined_columns

df[, 2:ncol(df)] <- lapply(df[, 2:ncol(df)], as.numeric)
df[is.na(df)] <- 0

colnames(df)[1] <- "Gene"

df <- as.data.frame(df)
rownames(df) <- df$Gene
df$Gene <- NULL

df <- t(df)

#df = 2**df

df[1:5,1:5]


#START CIN COMPUTATIONS
scna_path = "all_lesions.conf_95.pancan12.txt"
scna <- read.delim(scna_path, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
head(scna[,10:14])# doing it from 10 is just the scna data

scna_discrete = scna[1:84, 10:dim(scna)[2]]
scna_samples = colnames(scna_discrete)
scna_cin_weighted = colSums(scna_discrete) # 0 - no change, 1 - slight change, 2 - severe change
scna_cin_unweighted = colSums(scna_discrete != 0) # 0 - no change, 1 - any change

cin_by_sample = data.frame(sample = scna_samples, weighted_cin = scna_cin_weighted, unweighted_cin = scna_cin_unweighted)
cin_by_sample$sample = NULL
head(cin_by_sample)

head(rownames(cin_by_sample))
head(rownames(df))

rna_ids <- sub(".*(TCGA[^\\s]*)", "\\1", rownames(df))
rna_ids = substr(rna_ids, 1, 16)
scna_ids <- substr(rownames(cin_by_sample), 1, 16)

shared_samples <- intersect(rna_ids, scna_ids)

length(shared_samples) # 73 rna-seq samples are not included. Most non-tumors(not 01A), others might be due to bad conditions

rna_final <- df[match(shared_samples, rna_ids), , drop=FALSE]
cin_matched <- cin_by_sample[match(shared_samples, scna_ids), , drop=FALSE]

tail(rownames(rna_final))
tail(rownames(cin_matched))

dim(cin_matched)
dim(rna_final)# consider more research into missing 73

#cleaning env
rm(cin_by_sample)
rm(df)
rm(scna)
rm(scna_discrete)
rm(header_rows)
rm(combined_columns, file_path, rna_ids, scna_cin_unweighted, scna_cin_weighted, scna_ids, scna_path, scna_samples, shared_samples)


#-------------------------Preprocessing done, starting analysis--------------------------------
# START PCA ANALYSES
pca_result <- PCA(rna_final, ncp = 100, graph = FALSE)

loadings <- pca_result$var$coord
top_genes <- sort(abs(loadings[, 1]), decreasing = TRUE)
print(head(top_genes, 10))

explained <- pca_result$eig[1:100,2]
pc_range <- 1:length(explained)

barplot(
  explained,
  names.arg = pc_range,
  col = rgb(0.2, 0.4, 0.6, 0.7),
  main = "Variance Explained by PCs",
  xlab = "Principal Component",
  ylab = "Variance Explained (%)",
  ylim = c(0, 100)
)
lines(pc_range, cumsum(explained), type = "b", pch = 16, col = "black")
legend("topright", legend = c("Individual", "Cumulative"), fill = c(rgb(0.2, 0.4, 0.6, 0.7), NA), border = NA, lty = c(NA, 1), pch = c(NA, 16), col = c("black", "black"))

pca_burden_plot = fviz_pca_ind(pca_result,
             fill.ind = cin_matched$weighted_cin,
             geom.ind = "point",
             pointshape = 21,
             pointsize = 2,
             col.ind = "black",
             repel = TRUE) +
  scale_fill_gradient(low = "lightblue", high = "red") + 
  ggtitle("PCA - Individuals") + labs(title = "PC1 by PC2 Colored by SCNA Burden", fill = "Weighted\nSCNA Burden", x = "PC 1", y = "PC 2") + 
  theme_minimal() + theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )

cancer_types <- substr(rownames(rna_final), 1, regexpr("_", rownames(rna_final)) - 1)

pca_type_plot = fviz_pca_ind(pca_result,
             fill.ind = cancer_types,
             geom.ind = "point",
             pointshape = 21,
             pointsize = 2,
             col.ind = "black",
             repel = TRUE) +
  ggtitle("PCA - Individuals") + labs(title = "PC1 by PC2 Colored by Cancer Type", fill = "Cancer Type", x = "PC 1", y = "PC 2") + 
  theme_minimal() + theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
combined_plot <- wrap_plots(list(pca_type_plot, pca_burden_plot), ncol = 2) + plot_annotation(tag_levels = "A")
print(combined_plot)
ggsave("pancan_pca.svg", combined_plot, dpi = 300, width = 20, height = 10)
ggsave("pancan_pca.png", combined_plot, dpi = 300, width = 10, height = 5)
rm(combined_plot)

#num_pcs_total_70 = which(pca_result$eig[, 3] >= 70)[1]
#num_pcs_total_50 = which(pca_result$eig[, 3] >= 50)[1]

rows_by_cancer <- split(rownames(rna_final), cancer_types)

df_by_cancer <- lapply(rows_by_cancer, function(rows) rna_final[rows, , drop = FALSE])

rownames(cin_matched) = paste(cancer_types, "_", rownames(cin_matched), sep = "")

rm(rows_by_cancer)

library(FactoMineR)
pc_list <- list()
#num_pcs_70 = c(num_pcs_total_70)
#num_pcs_50 = c(num_pcs_total_50)

cin_by_cancer <- split(cin_matched, cancer_types)

#lets see how SCNA burden varies across cancer types:----------------------------
scna_df <- bind_rows(
  lapply(names(cin_by_cancer), function(cancer) {
    df <- cin_by_cancer[[cancer]]
    df$CancerType <- cancer
    df
  })
)

colnames(scna_df)[1:2] <- c("UnweightedSCNA", "WeightedSCNA")

box_scna = ggplot(scna_df, aes(x = CancerType, y = WeightedSCNA, fill = CancerType)) +
  geom_boxplot(outlier.size = 0.5) +
  theme_bw() +
  labs(
    title = "Weighted SCNA Burden Across Cancer Types",
    x = "Cancer Type",
    y = "Weighted SCNA Burden"
  ) +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10, angle = 45, hjust = 1),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
ggsave("scna_boxplots.svg", box_scna, dpi = 300, width = 14, height = 10)
ggsave("scna_boxplots.png", box_scna, dpi = 300, width = 8, height = 5)

scna_summary <- scna_df %>%
  group_by(CancerType) %>%
  summarise(
    n = n(),
    median = median(WeightedSCNA, na.rm = TRUE),
    IQR = IQR(WeightedSCNA, na.rm = TRUE),
    mean = mean(WeightedSCNA, na.rm = TRUE),
    sd = sd(WeightedSCNA, na.rm = TRUE),
    min = min(WeightedSCNA, na.rm = TRUE),
    max = max(WeightedSCNA, na.rm = TRUE)
  ) %>%
  arrange(median)

scna_summary
write.csv(scna_summary, "weighted_scna_summary_by_cancer.csv", row.names = FALSE)
#---------------------------------back to PCA-----------------
for (type in names(df_by_cancer)) {
  cat("running pca ", type, "\n")
  mat = df_by_cancer[[type]]
  mat <- mat[, apply(mat, 2, var) != 0]
  result <- PCA(mat, ncp = 100, graph = FALSE)
  pc_list[[type]] <- result
  #num_pcs_70 = append(num_pcs_70, which(result$eig[, 3] >= 70)[1])
  #num_pcs_50 = append(num_pcs_50, which(result$eig[,3] >= 50)[1])
}

for (type in names(pc_list)) {
  all_explained <- pc_list[[type]]$eig[, 2]
  
  max_pcs <- min(100, length(all_explained))
  explained <- all_explained[1:max_pcs]
  pc_range <- 1:max_pcs
  cumulative <- cumsum(explained)
  
  bar_positions <- barplot(
    explained,
    names.arg = pc_range,
    col = rgb(0.2, 0.4, 0.6, 0.7),
    main = paste("Variance Explained by PCs, Type =", type),
    xlab = "Principal Component",
    ylab = "Variance Explained (%)",
    ylim = c(0, 100)
  )
  
  lines(bar_positions, cumulative, type = "b", pch = 16, col = "black", lwd = 2)
  legend("topright",
         legend = c("Individual", "Cumulative"),
         fill = c(rgb(0.2, 0.4, 0.6, 0.7), NA),
         border = NA,
         lty = c(NA, 1),
         pch = c(NA, 16),
         col = c("black", "black"))
}

#within type clusters
cluster_by_type = list()
for (type in names(pc_list)) {
  p = fviz_pca_ind(pc_list[[type]],
               fill.ind = cin_by_cancer[[type]]$weighted_cin,
               geom.ind = "point",
               pointshape = 21,
               pointsize = 2,
               col.ind = "black",
               repel = TRUE) + 
    scale_fill_gradient(low = "lightblue", high = "red") +
    ggtitle(paste("PC 1 by PC2 Colored by SCNA\nBurden for",type)) + labs(fill = "Weighted\nSCNA Burden", x = "PC 1", y = "PC 2") + 
    theme_minimal() + theme(
      text = element_text(family = "Times New Roman", size = 10),
      plot.title = element_text(family = "Times New Roman", size = 10, face = "bold"),
      axis.title = element_text(family = "Times New Roman", size = 10),
      axis.text = element_text(family = "Times New Roman", size = 10),
      legend.title = element_text(family = "Times New Roman", size = 10),
      legend.text = element_text(family = "Times New Roman", size = 10)
    )
  cluster_by_type[[type]] = p
}
combined_plot <- wrap_plots(cluster_by_type, ncol = 4, guide = 'collect', axes = 'collect') + plot_annotation(tag_levels = "A")
print(combined_plot)
ggsave("combined_pca_by_type_panels.svg", combined_plot, dpi = 300, width = 14, height = 8)
ggsave("combined_pca_by_type_panels.png", combined_plot, dpi = 300, width = 14, height = 8)
rm(combined_plot)


#plotting amount of variance for each pc -- not, replaced due to effective rank analysis
#barplot(names.arg = append("all types", names(df_by_cancer)), height = num_pcs_50, xlab = "cancer type", ylab = "total pcs", ylim = c(0,50))
#barplot(names.arg = append("all types", names(df_by_cancer)), height = num_pcs_70, xlab = "cancer type", ylab = "total pcs", ylim = c(0,400))

#weight clearly has some sort of effect(even when log2), weak correlation. Correlation around 0.25 then falls as pcs inc
cor(x = cin_matched$weighted_cin, y = pca_result$ind$coord[, 1])# -0.26, (log2 = -0.2876292)
cor(x = cin_matched$weighted_cin, y = pca_result$ind$coord[, 2])# 0.32, (log2 = -0.2464293)
cor(x = cin_matched$weighted_cin, y = pca_result$ind$coord[, 3]) #(log2 = -0.1827856)
cor(x = cin_matched$weighted_cin, y = pca_result$ind$coord[, 4])#(log2 = 0.3170671)

cor(x = cin_matched$unweighted_cin, y = pca_result$ind$coord[, 1])# -0.25 (log2 = -0.2753)
cor(x = cin_matched$unweighted_cin, y = pca_result$ind$coord[, 2])# 0.30 (log2 = -0.2319)

#start doing regression using weighted CIN
temp = data.frame(pc1 = pca_result$ind$coord[, 1], 
              pc2 = pca_result$ind$coord[, 2], 
              pc3 = pca_result$ind$coord[, 3], 
              pc4 = pca_result$ind$coord[, 4], 
              pc5 = pca_result$ind$coord[, 5], 
              pc6 = pca_result$ind$coord[, 6], 
              unweighted_cin = cin_matched$unweighted_cin,
              weighted_cin = cin_matched$weighted_cin,
              cancer_type = as.factor(cancer_types))

#testing whether weighted or unweighted better.
summary(lm(pc1~weighted_cin, temp))
summary(lm(pc1~unweighted_cin, temp))

summary(lm(pc2~weighted_cin, temp))
summary(lm(pc2~unweighted_cin, temp))
AIC(lm(pc2~weighted_cin, temp), lm(pc2~unweighted_cin, temp)) #weighted has lower AIC and BIC
BIC(lm(pc2~weighted_cin, temp), lm(pc2~unweighted_cin, temp))

summary(lm(pc1~weighted_cin, temp)) # r^2 = 0.08, significant
ggplot(temp, aes(x = weighted_cin, y = pc1)) + geom_point() + geom_smooth(method = "lm")

format_pval <- function(p) {
  if (p < 2.2e-16) {
    return("p < 2.2e-16")
  } else if (p < 0.001) {
    return("p < 0.001")
  } else {
    return(paste0("p = ", format(round(p, 3), nsmall = 3)))
  }
}

pc_names = paste0("pc",1:4)
p_vals = c()
coefs = c()
rsq = c()
for (name in pc_names) {
  summ = summary(lm(as.formula(paste(name, "~ weighted_cin")), temp))
  r2 <- round(summ$r.squared,3)
  rsq = append(rsq, r2)
  
  coef = round(coef(summ)[2],3)
  coefs = append(coefs, coef)
  
  pval <- format_pval(coef(summ)[2, 4])
  p_vals = append(p_vals, pval)
}
data.frame(pc = pc_names, rsq = rsq, coefficients = coefs, p_values = p_vals) %>%
write.csv("pc14_scna_reg.csv", row.names = FALSE)

#table w/o laml
p_vals = c()
coefs = c()
rsq = c()
for (name in pc_names) {
  summ = summary(lm(as.formula(paste(name, "~ weighted_cin")), temp[temp$cancer_type != "LAML",]))
  r2 <- round(summ$r.squared,3)
  rsq = append(rsq, r2)
  
  coef = round(coef(summ)[2],3)
  coefs = append(coefs, coef)
  
  pval <- format_pval(coef(summ)[2, 4])
  p_vals = append(p_vals, pval)
}
data.frame(pc = pc_names, rsq = rsq, coefficients = coefs, p_values = p_vals) %>%
  write.csv("pc14_scna_NOLAMLreg.csv", row.names = FALSE)

pc_regression_plots = list()

pc1_scna_reg = ggplot(temp, aes(x = weighted_cin, y = pc1)) +
  geom_point(aes(color = cancer_type)) +  
  geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC1 ~ Weighted\nSCNA Burden", x = "Weighted SCNA Burden", y = "PC1", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
pc_regression_plots[[1]] = pc1_scna_reg
ggsave("pc1_scna regression.svg", pc1_scna_reg, dpi = 300)
ggsave("pc1_scna regression.png", pc1_scna_reg, dpi = 300)

ggplot(temp, aes(x = weighted_cin, y = pc1, color = cancer_type)) + geom_point() + geom_smooth(method = "lm")

summary(lm(pc1~weighted_cin, temp[temp$cancer_type != "LAML",])) # r^2 = 0.01

pc1_scna_nolaml = ggplot(temp[temp$cancer_type != "LAML",], aes(x = weighted_cin, y = pc1, color = cancer_type)) + geom_point() + geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC1 ~ Weighted\nSCNA Burden With LAML Removed", x = "Weighted SCNA Burden", y = "PC1", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
ggsave("pc1_scna_regression_noLAML.svg", pc1_scna_nolaml, dpi = 300)
ggsave("pc1_scna_regression_noLAML.png", pc1_scna_nolaml, dpi = 300)


summary(lm(pc2~weighted_cin, temp)) # r^2 = 0.06, significant
ggplot(temp, aes(x = weighted_cin, y = pc2)) + geom_point() + geom_smooth(method = "lm")

pc2_scna_reg = ggplot(temp, aes(x = weighted_cin, y = pc2)) +
  geom_point(aes(color = cancer_type)) +   
  geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC2 ~ Weighted\nSCNA Burden", x = "Weighted SCNA Burden", y = "PC2", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
pc_regression_plots[[2]] = pc2_scna_reg
ggsave("pc2_scna regression.svg", pc2_scna_reg, dpi = 300)
ggsave("pc2_scna regression.png", pc2_scna_reg, dpi = 300)

ggplot(temp, aes(x = weighted_cin, y = pc2, color = cancer_type)) + geom_point() + geom_smooth(method = "lm")

summary(lm(pc2~weighted_cin, temp[temp$cancer_type != "LAML",])) # r^2 = 0.15, even better r^2 w/o laml

pc2_scna_nolaml = ggplot(temp[temp$cancer_type != "LAML",], aes(x = weighted_cin, y = pc2, color = cancer_type)) + geom_point() + geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC2 ~ Weighted\nSCNA Burden With LAML Removed", x = "Weighted SCNA Burden", y = "PC2", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
ggsave("pc2_scna_regression_noLAML.svg", pc2_scna_nolaml, dpi = 300)
ggsave("pc2_scna_regression_noLAML.png", pc2_scna_nolaml, dpi = 300)

summary(lm(pc3~weighted_cin, temp)) # r^2 = 0.03, significant
summary(lm(pc4~weighted_cin, temp)) # r^2 = 0.10, significant

pc3_scna_reg = ggplot(temp, aes(x = weighted_cin, y = pc3)) +
  geom_point(aes(color = cancer_type)) +   
  geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC3 ~ Weighted\nSCNA Burden", x = "Weighted SCNA Burden", y = "PC3", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
pc_regression_plots[[3]] = pc3_scna_reg
ggsave("pc3_scna regression.svg", pc3_scna_reg, dpi = 300)
ggsave("pc3_scna regression.png", pc3_scna_reg, dpi = 300)

pc3_scna_nolaml = ggplot(temp[temp$cancer_type != "LAML",], aes(x = weighted_cin, y = pc3, color = cancer_type)) + geom_point() + geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC3 ~ Weighted\nSCNA Burden With LAML Removed", x = "Weighted SCNA Burden", y = "PC3", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
ggsave("pc3_scna_regression_noLAML.svg", pc3_scna_nolaml, dpi = 300)
ggsave("pc3_scna_regression_noLAML.png", pc3_scna_nolaml, dpi = 300)

pc4_scna_reg = ggplot(temp, aes(x = weighted_cin, y = pc4)) +
  geom_point(aes(color = cancer_type)) +   
  geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC4 ~ Weighted\nSCNA Burden", x = "Weighted SCNA Burden", y = "PC4", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
pc_regression_plots[[4]] = pc4_scna_reg
ggsave("pc4_scna regression.svg", pc4_scna_reg, dpi = 300)
ggsave("pc4_scna regression.png", pc4_scna_reg, dpi = 300)

pc4_scna_nolaml = ggplot(temp[temp$cancer_type != "LAML",], aes(x = weighted_cin, y = pc4, color = cancer_type)) + geom_point() + geom_smooth(method = "lm", color = "black") + 
  labs(title = "Regression of PC4 ~ Weighted\nSCNA Burden With LAML Removed", x = "Weighted SCNA Burden", y = "PC4", fill = "Cancer Type") +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)
  )
ggsave("pc4_scna_regression_noLAML.svg", pc4_scna_nolaml, dpi = 300)
ggsave("pc4_scna_regression_noLAML.png", pc4_scna_nolaml, dpi = 300)

pc14_regr = wrap_plots(pc_regression_plots, ncol = 2, guides = 'collect', axes_titles = 'collect_x') + plot_annotation(tag_levels = "A")
ggsave("pc1-4_reg.svg", pc14_regr, dpi = 300, width = 8, height = 8)
ggsave("pc1-4_reg.png", pc14_regr, dpi = 300, width = 8, height = 8)

pc14_noLAML_reg = wrap_plots(
  list(pc1_scna_nolaml,pc2_scna_nolaml,pc3_scna_nolaml,pc4_scna_nolaml),
  ncol = 2, guides = 'collect', axes_titles = 'collect_x') + plot_annotation(tag_levels = "A")
ggsave("pc1-4_reg_noLAML.svg", pc14_noLAML_reg, dpi = 300, width = 8, height = 8)
ggsave("pc1-4_reg_noLAML.png", pc14_noLAML_reg, dpi = 300, width = 8, height = 8)

#done with pc1-4 regressions



#some conclusion points from above: While yes, as expected, high CIN tumors tend to not express the top PCs, they actually
#tend to express negative values in those pcs, suggesting that how CIN affects behavior is driven by some underlying pattern
#this suggests that CIN could be some other kind of thing to stratify cancer upon, especially considering that negative patterns
#remained even when controlling for LAML.

summary(lm(pc1~cancer_type, temp)) # r^2 = 0.6861, significant
summary(lm(pc2~cancer_type, temp)) # r^2 = 0.8333, significant
summary(lm(pc3~cancer_type, temp)) # r^2 = 0.7573, significant
summary(lm(pc4~cancer_type, temp)) # r^2 = 0.716, significant

summary(lm(pc1~cancer_type + weighted_cin, temp)) # r^2 = 0.6949, significant
summary(lm(pc2~cancer_type + weighted_cin, temp)) # r^2 = 0.8534, significant
summary(lm(pc3~cancer_type + weighted_cin, temp)) # r^2 = 0.7575, significant
summary(lm(pc4~cancer_type + weighted_cin, temp)) # r^2 = 0.7161, significant

anova(lm(pc1~weighted_cin, temp), lm(pc1~cancer_type + weighted_cin, temp), test='F')#sanity check lmfao

anova(lm(pc1~cancer_type, temp), lm(pc1~cancer_type + weighted_cin, temp), test='F')
anova(lm(pc2~cancer_type, temp), lm(pc2~cancer_type + weighted_cin, temp), test='F')
anova(lm(pc3~cancer_type, temp), lm(pc3~cancer_type + weighted_cin, temp), test='F')#sig but less so
anova(lm(pc4~cancer_type, temp), lm(pc4~cancer_type + weighted_cin, temp), test='F')#not sig
#GO should clear this up but I think pc4 mostly cancer type



# Clearly although cin does significantly correlate with pc1 and 2, cancer_type has a greater correlation. 
# CIN seems to add a factor not originally addressed in cancer type however

rm(temp)

#within cancer analysis of regression------------------------------------------------
for (type in names(pc_list)) {
  temp = data.frame(pc1 = pc_list[[type]]$ind$coord[, 1], 
                    pc2 = pc_list[[type]]$ind$coord[, 2], 
                    pc3 = pc_list[[type]]$ind$coord[, 3], 
                    pc4 = pc_list[[type]]$ind$coord[, 4], 
                    weighted_cin = cin_by_cancer[[type]]$weighted_cin)
  cat("running analysis for :", type)
  print(summary(lm(pc1~weighted_cin, temp)))
  print(summary(lm(pc2~weighted_cin, temp)))
  print(summary(lm(pc3~weighted_cin, temp)))
  print(summary(lm(pc4~weighted_cin, temp)))
  
  rm(temp)
}


results_list <- list()

for (type in names(pc_list)) {
  temp <- data.frame(
    pc1 = pc_list[[type]]$ind$coord[, 1], 
    pc2 = pc_list[[type]]$ind$coord[, 2], 
    pc3 = pc_list[[type]]$ind$coord[, 3], 
    pc4 = pc_list[[type]]$ind$coord[, 4], 
    weighted_cin = cin_by_cancer[[type]]$weighted_cin
  )
  
  for (pc in paste0("pc", 1:4)) {
    fit <- lm(as.formula(paste(pc, "~ weighted_cin")), data = temp)
    summary_fit <- summary(fit)
    
    r2 <- summary_fit$r.squared
    pval <- coef(summary_fit)[2, 4] 
    
    results_list[[length(results_list) + 1]] <- data.frame(
      cancer_type = type,
      pc = pc,
      r_squared = r2,
      p_value = pval
    )
  }
  
  rm(temp)
}

results_df <- do.call(rbind, results_list)

results_df$fdr <- p.adjust(results_df$p_value, method = "BH")

results_df <- results_df %>%
  mutate(fdr_sig = case_when(
    fdr < 0.001 ~ "***",
    fdr < 0.01  ~ "**",
    fdr < 0.05  ~ "*",
    TRUE ~ ""
  ))

heatmap_r2 = ggplot(results_df, aes(x = pc, y = cancer_type, fill = r_squared)) +
  geom_tile(color = "white") +
  geom_text(aes(label = fdr_sig), color = "black", size = 5) +
  scale_fill_gradient(low = "white", high = "red") +
  theme_minimal(base_size = 12) +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10, angle = 45, hjust = 0.5),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)) +
  labs(
    title = "R² of SCNA Burden vs PC1–4 by Cancer Type",
    x = "Principal Component",
    y = "Cancer Type",
    fill = expression(R^2)
  )
ggsave("heatmap_r2.svg", heatmap_r2, dpi = 300, width = 5, height = 4)
ggsave("heatmap_r2.png", heatmap_r2, dpi = 300, width = 5, height = 4)


regression_summary <- results_df %>%
  dplyr::group_by(cancer_type) %>%
  dplyr::summarise(
    mean_R2 = round(mean(r_squared), 3),#wha
    max_R2 = round(max(r_squared), 3),
    n_significant = sum(fdr < 0.05),
    .groups = "drop"
  ) %>%
  dplyr::arrange(desc(mean_R2)) %>%
  dplyr::rename(Cancer = cancer_type) %>%
  tibble::as_tibble()

print(regression_summary)
write.csv(regression_summary, "scna_pc_summary_by_cancer.csv", row.names = FALSE)

#-------------------------------------------------------------------------------
#results: essentially for most cancers at least 2-3 pcs are significantly correlated with CIN
#sometimes the pcs arent significantly correlated, or they are small R^2
rm(all_explained, cancer_types, cumulative, explained, max_pcs, pc_range, top_genes, type)
rm(bar_positions, loadings, mat, result)

#Let's calculate the rank of each cancer type. (purpose of seeing how CIN could affect dimensionality)
eigenvalues <- pca_result$eig[, 1]
p <- eigenvalues / sum(eigenvalues)
entropy <- -sum(p * log(p), na.rm = TRUE) 
er <- exp(entropy)

cat("effective rank:", er, "\n")

rank_by_cancer = c(er)
for (cancer in names(pc_list)) {
  eig = pc_list[[cancer]]$eig[,1]
  p = eig/sum(eig)
  ent = -sum(p * log(p), na.rm = TRUE)
  rank = exp(ent)
  rank_by_cancer = append(rank_by_cancer, rank)
}

rank_by_cancer

barplot(names.arg = append("all types", names(df_by_cancer)), height = rank_by_cancer, xlab = "cancer type", ylab = "effective rank", ylim = c(0,200))

effective_rank <- function(mat) {
  s <- svd(scale(mat, center = TRUE, scale = FALSE))$d
  p <- s^2 / sum(s^2)
  entropy <- -sum(p * log(p))
  return(exp(entropy))
}

df_with_cin <- as.data.frame(rna_final)
df_with_cin$CIN <- cin_matched[, 1]


cin_quants <- quantile(df_with_cin$CIN, probs = seq(0, 1, 0.25), na.rm = TRUE)

cin_quants_unique <- unique(cin_quants)

df_with_cin$CIN_quartile <- cut(df_with_cin$CIN,
                                breaks = quantile(df_with_cin$CIN, probs = seq(0, 1, 0.25), na.rm = TRUE),
                                include.lowest = TRUE,
                                labels = c("Q1 (Low)", "Q2", "Q3", "Q4 (High)"))

quartiles <- unique(df_with_cin$CIN_quartile)
eff_ranks <- data.frame(Quartile = character(), EffectiveRank = numeric())

for (q in quartiles) {
  subset <- df_with_cin[df_with_cin$CIN_quartile == q, ]
  
  if (nrow(subset) >= 50) {
    sampled_rows <- subset[sample(nrow(subset), 50), ]
  } else {
    sampled_rows <- subset 
  }
  
  mat <- sampled_rows[, !(colnames(sampled_rows) %in% c("CIN", "CIN_quartile"))]
  rank_val <- effective_rank(as.matrix(mat))
  
  eff_ranks <- rbind(eff_ranks, data.frame(Quartile = as.character(q), EffectiveRank = rank_val))
}

ggplot(eff_ranks, aes(x = Quartile, y = EffectiveRank, fill = Quartile)) +
  geom_bar(stat = "identity", width = 0.6) +
  labs(title = "Effective Transcriptomic Dimensionality vs. CIN Quartile",
       x = "CIN Quartile", y = "Effective Rank") +
  theme_minimal() +
  scale_fill_brewer(palette = "YlGnBu") +
  theme(legend.position = "none")
results <- data.frame()


#try 100 iterations
iterations = 100
samples_per_quartile = 50
results <- data.frame()

for (quartile in levels(df_with_cin$CIN_quartile)) {
  group_data <- df_with_cin[df_with_cin$CIN_quartile == quartile, ]
  
  if (nrow(group_data) < samples_per_quartile) {
    cat("skip", quartile)
    next
  }
  
  for (i in 1:iterations) {
    sampled <- group_data[sample(nrow(group_data), samples_per_quartile), ]
    expr_data <- sampled[, !(colnames(sampled) %in% c("CIN", "CIN_quartile"))]
    
    erank <- effective_rank(as.matrix(expr_data))
    
    results <- rbind(results, data.frame(
      Quartile = quartile,
      Iteration = i,
      EffectiveRank = erank
    ))
  }
}
er_plot = ggplot(results, aes(x = Quartile, y = EffectiveRank, fill = Quartile)) +
  geom_boxplot() +
  theme_minimal() +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold"),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)) +
  labs(title = "Effective Rank by weighted SCNA burden Quartile", y = "Effective Rank (Dimensionality)", x = "Weighted SCNA burden quartile")

ggsave("er_plot.svg", er_plot, dpi = 300, width = 5, height = 4)
ggsave("er_plot.png", er_plot, dpi = 300, width = 5, height = 4)

#CIN generally increases dimensionality(effective rank)

library(pls)

#doing pcr manually
pc_df <- data.frame(pca_result$ind$coord[, 1:100])
pc_df$CIN <- cin_matched$weighted_cin

pcr_model <- lm(CIN ~ ., data = pc_df)
pcr_summary = summary(pcr_model)

coef_df <- as.data.frame(pcr_summary$coefficients)
pvals <- coef_df$`Pr(>|t|)`[-which(rownames(coef_df) == "(Intercept)")]
adj_pvals <- p.adjust(pvals, method = "BH")

# PLS Regression to see what line correlates most with CIN
pls_model <- plsr(weighted_cin ~ ., data = data.frame(weighted_cin = cin_matched$weighted_cin, rna_final), ncomp = 14,
                  validation = "CV", segments = 5)

#retraining model on optimal num components(14)

pls_loadings <- pls_model$loadings
pls_top_genes <- sort(abs(pls_loadings[, 1]), decreasing = TRUE)[1:20]
pls_top_genes_names <- names(pls_top_genes)

scores <- scores(pls_model)
scores_df <- data.frame(
  PLS1 = scores[, 1],
  PLS2 = scores[, 2],
  SCNA_burden = cin_matched$weighted_cin,
  cancer_type = cancer_types
)
scores_df$SCNA <- cin_matched$weighted_cin
scores_df$CancerType <- cancer_types

pls_plot = ggplot(scores_df, aes(x = PLS1, y = PLS2, color = SCNA)) +
  geom_point(alpha = 0.7) +
  scale_color_gradient(low = "blue", high = "red") +
  theme_minimal() +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold", hjust = 0.5),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)) +
  labs(
    title = "PLS Component 1 by Component 2 scores",
    x = "Component 1",
    y = "Component 2",
    color = "Weighted\nSCNA Burden"
  )
pls_plot_cancer = ggplot(scores_df, aes(x = PLS1, y = PLS2, fill = CancerType)) +
  geom_point(alpha = 1, color = "black", stroke = 0.5, shape = 21) +
  theme_minimal() +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold", hjust = 0.5),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)) +
  labs(
    title = "PLS Component 1 by Component 2 scores",
    x = "Component 1",
    y = "Component 2",
    color = "Cancer Type"
  )
ggsave("pls_plot.svg", pls_plot, dpi = 300, width = 5, height = 4)
ggsave("pls_plot.png", pls_plot, dpi = 300, width = 5, height = 4)

combined_pls_plot <- wrap_plots(list(pls_plot, pls_plot_cancer), ncol = 2) + plot_annotation(tag_levels = "A")
ggsave("pls_plot.svg", combined_pls_plot, dpi = 300, width = 10, height = 4)
ggsave("pls_plot.png", combined_pls_plot, dpi = 300, width = 10, height = 4)

library("plsVarSel")
vip_scores <- VIP(pls_model, 14)

top_vip_genes <- sort(vip_scores, decreasing = TRUE)[1:20] #ok so basically everythin gis important, genes >0.8 are important

sum(vip_scores > 1)

summary(lm(cin_matched$weighted_cin ~ scores(pls_model)[, 1]))
for (num in 1:14) {
  print(summary(lm(cin_matched$weighted_cin ~ scores(pls_model)[, num])))
}
# 1:+, 2:+, 3:+, 4:+, 5:+, 6: +, 7:+, 8:+, 9:+, 10:+, 11:+, 12:+, 13:+, 14+ 

# -------------------------------Gene ontology---------------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"))
library(clusterProfiler)
library(org.Hs.eg.db)


#first four pcs from large PCA -- figure out where CIN is making a large impact
pca_ego_list = list()
for (num in 1:4) {
  pc_genes = names(sort(abs(pca_result$var$coord[, num]), decreasing = TRUE))[1:200]
  pc_genes = sapply(strsplit(pc_genes, split = "\\|"), `[`, 1)
  pc_gene_df = bitr(pc_genes, fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)
  pca_ego <- enrichGO(gene = pc_gene_df$ENTREZID,
                      OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID",
                      ont = "BP",  # or "MF", "CC"
                      pAdjustMethod = "BH",
                      qvalueCutoff = 0.05,
                      readable = TRUE)
  pca_ego_list = append(pca_ego_list, pca_ego)
}

head(pca_ego_list[[1]])
head(pca_ego_list[[2]])
head(pca_ego_list[[3]])
head(pca_ego_list[[4]])

#lets try gsea
pca_gsea_list = list()
for (num in 1:4) {
  named_pca = pca_result$var$coord[, num]
  names(named_pca) = sapply(strsplit(names(named_pca), split = "\\|"), `[`, 1)
  gene_df = bitr(names(named_pca), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

  scores = named_pca[gene_df$SYMBOL]
  names(scores) = gene_df$ENTREZID
  scores = sort(scores, decreasing = TRUE)

  gsea_result = gseGO(geneList = scores,
                     OrgDb = org.Hs.eg.db,
                     keyType = "ENTREZID",
                     ont = "BP",  # or "MF", "CC"
                     pAdjustMethod = "BH",
                     verbose = FALSE)
  pca_gsea_list = append(pca_gsea_list, gsea_result)
}

head(pca_gsea_list[[1]])
tail(pca_gsea_list[[1]])

head(pca_gsea_list[[2]])

head(pca_gsea_list[[3]])
head(pca_gsea_list[[4]])
tail(pca_gsea_list[[4]])


dotplot(pca_gsea_list[[2]], showCategory = 20)
ridgeplot(pca_gsea_list[[2]])

#checking out other pcs found from the pcr
do_ego = function(number) {
  num <- as.numeric(number)
  
  pc_genes = names(sort(abs(pca_result$var$coord[, num]), decreasing = TRUE))[1:200]
  pc_genes = sapply(strsplit(pc_genes, split = "\\|"), `[`, 1)
  pc_gene_df = bitr(pc_genes, fromType = "SYMBOL",
                    toType = "ENTREZID",
                    OrgDb = org.Hs.eg.db)
  pca_ego <- enrichGO(gene = pc_gene_df$ENTREZID,
                      OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID",
                      ont = "BP",  # or "MF", "CC"
                      pAdjustMethod = "BH",
                      qvalueCutoff = 0.05,
                      readable = TRUE)
  return(pca_ego)
}

do_gsea = function(number) {
  num <- as.numeric(number)
  
  named_pca = pca_result$var$coord[, num]
  names(named_pca) = sapply(strsplit(names(named_pca), split = "\\|"), `[`, 1)
  gene_df = bitr(names(named_pca), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  scores = named_pca[gene_df$SYMBOL]
  names(scores) = gene_df$ENTREZID
  scores = sort(scores, decreasing = TRUE)
  
  gsea_result = gseGO(geneList = scores,
                      OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID",
                      ont = "BP",  # or "MF", "CC"
                      pAdjustMethod = "BH",
                      verbose = FALSE)
  return(gsea_result)
}

coef_df <- as.data.frame(pcr_summary$coefficients)
pvals <- coef_df$`Pr(>|t|)`[-which(rownames(coef_df) == "(Intercept)")]
adj_pvals <- p.adjust(pvals, method = "BH")

r_squared <- sapply(1:100, function(i) {
  summary(lm(cin_matched$weighted_cin ~ pca_result$ind$coord[,i]))$r.squared
})
names(r_squared) = 1:100

anova = sapply(1:100, function(i) {
    result = anova(lm(pca_result$ind$coord[,i] ~ cancer_types), lm(pca_result$ind$coord[,i] ~ cancer_types + cin_matched$weighted_cin))$p
    result$`Pr(>F)`[2]#not working
})

sig_pcs <- names(r_squared)[(adj_pvals < 0.05) & (r_squared > 0.01)]
r_squared[(adj_pvals < 0.05) & (r_squared > 0.01)]

print(sig_pcs)

sig_pc_ego_list = list()
sig_pc_gsea_list = list()
for (pc in sig_pcs) {
  sig_pc_ego_list = append(sig_pc_ego_list, do_ego(pc))
  sig_pc_gsea_list = append(sig_pc_gsea_list, do_gsea(pc))
} 

head(sig_pc_gsea_list[[1]][order(sig_pc_gsea_list[[1]]$NES, decreasing = FALSE), ], 10)
head(sig_pc_gsea_list[[1]][order(sig_pc_gsea_list[[1]]$NES, decreasing = TRUE), ], 10)




top_pct = 0.05
num_top = round(length(vip_scores) * top_pct)
pls_important_genes = names(sort(vip_scores, decreasing = TRUE))[1:num_top]

pls_gene_names = sapply(strsplit(pls_important_genes, split = "\\."), `[`, 1)

pls_gene_df = bitr(pls_gene_names, fromType = "SYMBOL",
                  toType = "ENTREZID",
                  OrgDb = org.Hs.eg.db)
pls_ego <- enrichGO(gene = pls_gene_df$ENTREZID,
                    OrgDb = org.Hs.eg.db,
                    keyType = "ENTREZID",
                    ont = "BP",  # or "MF", "CC"
                    pAdjustMethod = "BH",
                    qvalueCutoff = 0.05,
                    readable = TRUE)
head(pls_ego)

do_gsea_pls = function(list) {
  names(list) = sapply(strsplit(names(list), split = "\\."), `[`, 1)
  gene_df = bitr(names(named_pca), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  
  scores = named_pca[gene_df$SYMBOL]
  names(scores) = gene_df$ENTREZID
  scores = sort(scores, decreasing = TRUE)
  
  gsea_result = gseGO(geneList = scores,
                      OrgDb = org.Hs.eg.db,
                      keyType = "ENTREZID",
                      ont = "BP",  # or "MF", "CC"
                      pAdjustMethod = "BH",
                      verbose = FALSE)
  return(gsea_result)
}

pls_gsea_list = list()
for (num in 1:14) {
  pls_gsea_list = append(pls_gsea_list, do_gsea_pls(pls_loadings[,num]))
} 



# additional stuff

gene_variances <- apply(rna_final, 1, var)

df_var <- data.frame(Variance = gene_variances)

var_plot = ggplot(df_var, aes(x = Variance)) +
  geom_histogram(bins = 50, fill = "skyblue", color = "black") +
  theme_minimal() +
  theme(
    text = element_text(family = "Times New Roman", size = 10),
    plot.title = element_text(family = "Times New Roman", size = 12, face = "bold", hjust = 0.5),
    axis.title = element_text(family = "Times New Roman", size = 10),
    axis.text = element_text(family = "Times New Roman", size = 10),
    legend.title = element_text(family = "Times New Roman", size = 10),
    legend.text = element_text(family = "Times New Roman", size = 10)) +
  labs(title = "Distribution of Gene Expression Variances",
       x = "Variance",
       y = "Number of Genes")
ggsave("var_plot.svg", var_plot, dpi = 300, width = 5, height = 4)
ggsave("var_plot.png", var_plot, dpi = 300, width = 5, height = 4)

