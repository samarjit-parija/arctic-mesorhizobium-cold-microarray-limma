# Project: Arctic Mesorhizobium sp. N33 - Cold adaptation
# Dataset: GSE60710 (Microarray)
# Method: limma differential expression - cold vs control
# Author: Samarjit Parija
library(GEOquery)
library(Biobase)
gse_list <- getGEO("GSE60710", GSEMatrix = TRUE, getGPL = FALSE)
eset <- gse_list[[1]]
expr_mat <- exprs(eset)
pheno_df <- pData(eset)
#rows (probes/features) and columns (samples)
dim(expr_mat)
# to check for missing values (TRUE means there are NAs)
any(is.na(expr_mat))
sum(is.na(expr_mat))
# Check overall spread of expression values
summary(as.vector(expr_mat))

# to view first 5 rows of key sample columns
head(pheno_df[, c("geo_accession", "title", "source_name_ch1", "source_name_ch2", "characteristics_ch1")], 5)
# See all 42 sample titles to spot every condition and dye label
pheno_df$title

# to count how many arrays have "cy3" vs "cy5" in the title
table(grepl("cy3", pheno_df$title, ignore.case = TRUE))
table(grepl("cy5", pheno_df$title, ignore.case = TRUE))
# Check unique labels in channel 1 and channel 2
unique(pheno_df$source_name_ch1)
unique(pheno_df$source_name_ch2)

# Check if ch1 and ch2 are exact opposites across all 42 samples
all(pheno_df$source_name_ch1 != pheno_df$source_name_ch2)
# Pull the condition code from before " vs " in each sample title
cond_code <- sub(" vs .*", "", pheno_df$title)

# to Map codes to clear, readable condition names
cond_map <- c(
  "GT4"  = "Const_4C",
  "T1"   = "Shock_2min",
  "T2"   = "Shock_4min",
  "T3"   = "Shock_8min",
  "T4"   = "Shock_1hr",
  "T5"   = "Shock_4hr",
  "GT10" = "Const_10C"
)

pheno_df$condition <- factor(cond_map[cond_code])
pheno_df$dye <- factor(ifelse(grepl("cy5", pheno_df$title, ignore.case = TRUE), "cy5", "cy3"))

# Check sample counts per condition and dye
table(pheno_df$condition)
table(pheno_df$condition, pheno_df$dye)
library(limma)
# to check if columns of expr_mat match rows of pheno_df
expr_mat <- expr_mat[, rownames(pheno_df)]
# Design matrix: condition + dye
design <- model.matrix(~ 0 + condition + dye, data = pheno_df)

# Clean column names
colnames(design) <- gsub("^condition", "", colnames(design))

# Fit linear model and empirical Bayes moderation
fit <- lmFit(expr_mat, design)
contrast_mat <- makeContrasts(Cold4_vs_Cold10 = Const_4C - Const_10C, levels = design)
fit2 <- contrasts.fit(fit, contrast_mat)
fit2 <- eBayes(fit2)

# Extract full results table sorted by adjusted p-value
res_de <- topTable(fit2, coef = "Cold4_vs_Cold10", number = Inf, adjust.method = "BH")
res_de$ProbeID <- rownames(res_de)

head(res_de, 10)

# Count significant genes (adjusted p < 0.05 and |logFC| >= 1), just like your DESeq2 cutoff
sig_de <- subset(res_de, adj.P.Val < 0.05 & abs(logFC) >= 1)
dim(sig_de)
# Count probes passing nominal p < 0.05 and |logFC| >= 1
cand_de <- subset(res_de, P.Value < 0.05 & abs(logFC) >= 1)
dim(cand_de)
head(cand_de, 10)

# Save full limma table (similar to saving result tables in class)
write.table(res_de, file = "limma_Cold4_vs_Cold10_all.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
library(ggplot2)
library(pheatmap)
library(RColorBrewer)

# 1. Label points for a simple volcano plot (using nominal p < 0.05 & |logFC| >= 1)
res_de$status <- "Not significant"
res_de$status[res_de$P.Value < 0.05 & res_de$logFC >= 1]  <- "Up (p < 0.05)"
res_de$status[res_de$P.Value < 0.05 & res_de$logFC <= -1] <- "Down (p < 0.05)"

# Drop rows with NA p-values or logFC before plotting
plot_df <- subset(res_de, !is.na(P.Value) & !is.na(logFC))

p_volcano <- ggplot(plot_df, aes(x = logFC, y = -log10(P.Value), color = status)) +
  geom_point(alpha = 0.7, size = 1.6) +
  scale_color_manual(values = c("Down (p < 0.05)" = "#00BFFF",
                                "Not significant" = "grey70",
                                "Up (p < 0.05)" = "#FF3030")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "black") +
  theme_bw() +
  labs(
    title = "Volcano Plot: Constant 4°C vs. Constant 10°C",
    subtitle = "Mesorhizobium sp. strain N33 (GSE60710, limma)",
    x = "log2 Fold Change (Const_4C vs. Const_10C)",
    y = "-log10(Nominal P-value)",
    color = "Candidate Status"
  )

print(p_volcano)
ggsave("volcano_Cold4_vs_Cold10.png", plot = p_volcano, width = 7, height = 5, dpi = 300)

# 2. Heatmap of top 15 probes across Const_4C and Const_10C samples
target_samples <- rownames(pheno_df)[pheno_df$condition %in% c("Const_4C", "Const_10C")]
top_probes <- head(plot_df$ProbeID, 15)

heat_mat <- expr_mat[top_probes, target_samples, drop = FALSE]
# Replace any NA with 0 only for visual clustering so pheatmap doesn't error
heat_mat_clean <- heat_mat
heat_mat_clean[is.na(heat_mat_clean)] <- 0

annot_col <- data.frame(
  Condition = pheno_df[target_samples, "condition"],
  Dye = pheno_df[target_samples, "dye"],
  row.names = target_samples
)

heat_colors <- colorRampPalette(rev(brewer.pal(9, "RdBu")))(100)

pheatmap(
  heat_mat_clean,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = TRUE,
  show_colnames = FALSE,
  annotation_col = annot_col,
  col = heat_colors,
  main = "Top 15 Probes: Constant 4°C vs. Constant 10°C",
  filename = "heatmap_top15_Cold4_vs_Cold10.png",
  width = 7,
  height = 5
)
table(cand_de$logFC > 0)
print(pheatmap)