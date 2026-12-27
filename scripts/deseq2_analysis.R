# ==============================================================================
# DESeq2 Differential Expression Analysis
# Author: Antonio C. Picornell
#
# Data: GSE107011 (Monaco et al., Cell Reports 2019). Three T cell types sorted
# from the blood of four healthy donors: regulatory T cells (Treg), naive CD4
# and naive CD8. Counts from nf-core/rnaseq (STAR + Salmon, GENCODE v50).
# ==============================================================================

# Run it from the folder of the practical, with the environment active:
#
#   mamba activate deseq2
#   Rscript scripts/deseq2_analysis.R
#
# It takes about five minutes and writes every table and figure to out/.

# R version info
R.version.string

# ==============================================================================
# 1. LOAD LIBRARIES
# ==============================================================================

# Use only the packages of the active environment. A personal R library on the
# same computer (~/R, ~/Library/R) may hold other versions of the same packages
# and R would load those first
.libPaths(.Library)

conda_prefix <- Sys.getenv("CONDA_PREFIX")
if (conda_prefix == "" ||
    !startsWith(normalizePath(R.home()), normalizePath(conda_prefix))) {
  message("NOTE: this R is not the one of the environment of the practical.\n",
          "  Activate it first: mamba activate deseq2 (see 01_INSTALACION.md).\n",
          "  With other package versions the results can differ from the guide.")
}

libraries <- c("DESeq2", "limma", "tidyverse", "pheatmap", "RColorBrewer",
               "ggplot2", "hexbin", "ggvenn", "cluster", "factoextra",
               "ggplotify", "patchwork", "clusterProfiler", "enrichplot",
               "org.Hs.eg.db", "ggrepel", "here")

# Stop with a clear message when the environment of the practical is not active
missing_libraries <- libraries[!vapply(libraries, requireNamespace, logical(1),
                                       quietly = TRUE)]
if (length(missing_libraries) > 0) {
  stop("Packages not found: ", paste(missing_libraries, collapse = ", "),
       ".\n  Activate the environment first: mamba activate deseq2",
       "\n  (see 01_INSTALACION.md)", call. = FALSE)
}

suppressPackageStartupMessages({
  for (i in libraries) {
    library(i, character.only = TRUE)
  }
})

# Print package versions for reproducibility
versions <- sapply(libraries, getNamespaceVersion)
print(versions)

# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================

## PNG device: cairo gives the same figures on Linux, macOS and Windows
get_png_type <- function() {
  if (capabilities("cairo")) "cairo" else getOption("bitmapType")
}

## Say which step is running
step <- function(...) message("\n== ", ..., " ==")

# ==============================================================================
# 3. SETUP DIRECTORIES
# ==============================================================================

dataDir <- here("data")
resultsDir <- here("out")

# Create output directories
dir.create(file.path(resultsDir, "plots"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(resultsDir, "plots/qc"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(resultsDir, "plots/clustering"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(resultsDir, "plots/ORA"), recursive = TRUE, showWarnings = FALSE)

# Colors used in every plot
condition_colors <- c("Treg" = "#FFA040", "CD4_naive" = "#00C000", "CD8_naive" = "#B856D7")
batch_colors <- c("925L" = "#bec100", "9JD4" = "#00cbff", "DZQV" = "#e76f51", "G4YW" = "#577590")

# ==============================================================================
# 4. LOAD DATA
# ==============================================================================

step("1/8 Loading the data")

# Read length-scaled counts from Salmon/tximport
cts_raw <- read.delim(file.path(dataDir, "salmon.merged.gene_counts_length_scaled.tsv"),
                      check.names = FALSE)

# One row per gene symbol: a few symbols are shared by several gene IDs of the
# annotation, so their counts are added up
cts <- cts_raw %>%
  dplyr::select(-gene_id, -gene_name) %>%
  as.matrix() %>%
  rowsum(group = cts_raw$gene_name) %>%
  round()

# Read metadata
coldata <- read.csv(file.path(dataDir, "metadata.csv"), row.names = 1)

# Process metadata
coldata <- coldata %>%
  mutate_at(vars(condition, batch), factor)

# Verify sample names match
stopifnot(all(rownames(coldata) %in% colnames(cts)))
stopifnot(all(rownames(coldata) == colnames(cts)))

# ==============================================================================
# 5. CREATE DESEQ2 DATASET
# ==============================================================================

# Create DESeqDataSet with no intercept model.
# batch is the donor: each donor gave the three cell types (paired design)
dds <- DESeqDataSetFromMatrix(
  countData = cts,
  colData = coldata,
  design = ~ 0 + batch + condition
)

# Pre-filtering: keep genes with at least 10 counts in at least 4 samples
# (4 = size of the smallest group). A gene seen in one or two samples only
# cannot be tested and gives extreme, meaningless fold changes.
smallest_group <- 4
keep <- rowSums(counts(dds) >= 10) >= smallest_group
dds <- dds[keep, ]
print(paste("Genes kept after filtering:", nrow(dds)))

# ==============================================================================
# 6. QUALITY CONTROL
# ==============================================================================

step("2/8 Quality control")

# Library size evaluation
print("Library sizes:")
print(colSums(assay(dds)))

png(file.path(resultsDir, "plots/qc/library_sizes.png"), width = 2400, height = 1800, res = 300, type = get_png_type())
par(mar = c(9, 4, 3, 1))
barplot(colSums(assay(dds)),
        names = colnames(dds),
        las = 2,
        main = "Barplot of library sizes")
abline(h = 10e6, lty = 2)
dev.off()

# Variance stabilizing transformation
vsd <- vst(dds, blind = TRUE)

# PCA plot
pcaData <- plotPCA(vsd, intgroup = c("batch", "condition"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

pca_plot <- ggplot(pcaData, aes(PC1, PC2, color = condition, shape = batch)) +
  geom_point(size = 3) +
  scale_color_manual(values = condition_colors) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed()

ggsave(file.path(resultsDir, "plots/qc/PCA_plot.png"),
       plot = pca_plot, dpi = 300, width = 6, height = 6, units = "in")

# Sample distance heatmap
sampleDists <- dist(t(assay(vsd)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$batch, vsd$condition, sep = "-")
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette(rev(brewer.pal(9, "Blues")))(255)

png(file.path(resultsDir, "plots/qc/sample_distances_by_condition.png"),
    width = 2400, height = 2400, res = 300, type = get_png_type())
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colors)
dev.off()

# Is any sample an outlier? Same heatmap with the sample names
rownames(sampleDistMatrix) <- vsd@colData@rownames

png(file.path(resultsDir, "plots/qc/sample_distances_with_names.png"),
    width = 2400, height = 2400, res = 300, type = get_png_type())
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colors)
dev.off()

# No sample is an outlier, so none is removed.
# The second component does not separate cell types but donors: two are men
# and two are women. Look at one gene of the Y chromosome and one that only
# women express:
print(round(counts(dds)[c("RPS4Y1", "XIST"), ]))

# The donor is already in the design (batch), so DESeq2 will account for it.
# Only to LOOK at the data, the donor effect is removed from the transformed
# counts. These corrected values are never used for the statistics.
vsd_donor <- vsd
assay(vsd_donor) <- limma::removeBatchEffect(
  assay(vsd),
  batch = vsd$batch,
  design = model.matrix(~ condition, data = colData(vsd))
)

pcaData <- plotPCA(vsd_donor, intgroup = c("batch", "condition"), returnData = TRUE)
percentVar <- round(100 * attr(pcaData, "percentVar"))

pca_donor <- ggplot(pcaData, aes(PC1, PC2, color = condition, shape = batch)) +
  geom_point(size = 3) +
  scale_color_manual(values = condition_colors) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  coord_fixed()

ggsave(file.path(resultsDir, "plots/qc/PCA_donor_removed.png"),
       plot = pca_donor, dpi = 300, width = 6, height = 6, units = "in")

sampleDists <- dist(t(assay(vsd_donor)))
sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$batch, vsd$condition, sep = "-")
colnames(sampleDistMatrix) <- NULL

png(file.path(resultsDir, "plots/qc/sample_distances_donor_removed.png"),
    width = 2400, height = 2400, res = 300, type = get_png_type())
pheatmap(sampleDistMatrix,
         clustering_distance_rows = sampleDists,
         clustering_distance_cols = sampleDists,
         col = colors)
dev.off()

# ==============================================================================
# 7. DIFFERENTIAL EXPRESSION ANALYSIS
# ==============================================================================

step("3/8 DESeq2 (about half a minute)")

# Run DESeq2
dds2 <- DESeq(dds, test = "Wald")

# Save DESeq2 object
saveRDS(dds2, file = file.path(resultsDir, "dds2.rds"))

# ==============================================================================
# 8. MODEL DIAGNOSTICS
# ==============================================================================

step("4/8 Model diagnostics")

# Dispersion estimates
png(file.path(resultsDir, "plots/qc/dispersion_estimates.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
plotDispEsts(dds2)
dev.off()

# Variance stabilization check: after the VST the standard deviation of a gene
# should no longer depend on its mean expression (flat red line)
msd <- data.frame(rank_mean = rank(rowMeans(assay(vsd))),
                  sd = rowSds(assay(vsd)))
msd_plot <- ggplot(msd, aes(x = rank_mean, y = sd)) +
  geom_hex(bins = 50) +
  geom_smooth(color = "red", se = FALSE) +
  labs(x = "rank(mean)", y = "sd") +
  theme_minimal()
ggsave(file.path(resultsDir, "plots/qc/variance_stabilization.png"),
       plot = msd_plot, dpi = 300, width = 8, height = 6, units = "in", bg = "white")

# Cook's distance outliers
png(file.path(resultsDir, "plots/qc/cooks_distance.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
par(mar = c(9, 4, 1, 1))
boxplot(log10(assays(dds2)[["cooks"]]), range = 0, las = 2)
dev.off()

# Available coefficients
print("Model coefficients:")
print(resultsNames(dds2))

# ==============================================================================
# 9. EXTRACT DIFFERENTIAL EXPRESSION RESULTS
# ==============================================================================

step("5/8 Contrasts")

# --- Contrast 1: Treg vs CD4_naive ---
res_Treg_vs_CD4 <- results(dds2,
                           contrast = c("condition", "Treg", "CD4_naive"),
                           alpha = 0.05,
                           pAdjustMethod = "BH")

summary(res_Treg_vs_CD4)
print(paste("Genes with padj < 0.05:", sum(res_Treg_vs_CD4$padj < 0.05, na.rm = TRUE)))

# MA plot. DESeq2:: is written out because limma has a plotMA of its own
png(file.path(resultsDir, "plots/MA_plot_Treg_vs_CD4.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
DESeq2::plotMA(res_Treg_vs_CD4, ylim = c(-3, 3))
dev.off()

# P-value histogram
png(file.path(resultsDir, "plots/pvalue_hist_Treg_vs_CD4.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
hist(res_Treg_vs_CD4$pvalue[res_Treg_vs_CD4$baseMean > 1],
     breaks = 20, col = "grey",
     main = "Non-adjusted p-value distribution (Treg vs CD4 naive)",
     xlab = "pvalue")
dev.off()

# Filter and export DEGs
sign_res_Treg_vs_CD4 <- as.data.frame(res_Treg_vs_CD4) %>%
  arrange(padj) %>%
  filter(padj < 0.05 & abs(log2FoldChange) >= 1)

write.csv(sign_res_Treg_vs_CD4,
          file = file.path(resultsDir, "DEG_results_Treg_vs_CD4.csv"),
          row.names = TRUE)

print(paste("Treg vs CD4 naive DEGs:", nrow(sign_res_Treg_vs_CD4)))

# --- Contrast 2: Treg vs CD8_naive ---
res_Treg_vs_CD8 <- results(dds2,
                           contrast = c("condition", "Treg", "CD8_naive"),
                           alpha = 0.05,
                           pAdjustMethod = "BH")

summary(res_Treg_vs_CD8)
print(paste("Genes with padj < 0.05:", sum(res_Treg_vs_CD8$padj < 0.05, na.rm = TRUE)))

png(file.path(resultsDir, "plots/MA_plot_Treg_vs_CD8.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
DESeq2::plotMA(res_Treg_vs_CD8, ylim = c(-3, 3))
dev.off()

png(file.path(resultsDir, "plots/pvalue_hist_Treg_vs_CD8.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
hist(res_Treg_vs_CD8$pvalue[res_Treg_vs_CD8$baseMean > 1],
     breaks = 20, col = "grey",
     main = "Non-adjusted p-value distribution (Treg vs CD8 naive)",
     xlab = "pvalue")
dev.off()

sign_res_Treg_vs_CD8 <- as.data.frame(res_Treg_vs_CD8) %>%
  arrange(padj) %>%
  filter(padj < 0.05 & abs(log2FoldChange) >= 1)

write.csv(sign_res_Treg_vs_CD8,
          file = file.path(resultsDir, "DEG_results_Treg_vs_CD8.csv"),
          row.names = TRUE)

print(paste("Treg vs CD8 naive DEGs:", nrow(sign_res_Treg_vs_CD8)))

# --- Contrast 3: CD4_naive vs CD8_naive ---
res_CD4_vs_CD8 <- results(dds2,
                          contrast = c("condition", "CD4_naive", "CD8_naive"),
                          alpha = 0.05,
                          pAdjustMethod = "BH")

summary(res_CD4_vs_CD8)
print(paste("Genes with padj < 0.05:", sum(res_CD4_vs_CD8$padj < 0.05, na.rm = TRUE)))

png(file.path(resultsDir, "plots/MA_plot_CD4_vs_CD8.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
DESeq2::plotMA(res_CD4_vs_CD8, ylim = c(-3, 3))
dev.off()

png(file.path(resultsDir, "plots/pvalue_hist_CD4_vs_CD8.png"),
    width = 2400, height = 1800, res = 300, type = get_png_type())
hist(res_CD4_vs_CD8$pvalue[res_CD4_vs_CD8$baseMean > 1],
     breaks = 20, col = "grey",
     main = "Non-adjusted p-value distribution (CD4 naive vs CD8 naive)",
     xlab = "pvalue")
dev.off()

sign_res_CD4_vs_CD8 <- as.data.frame(res_CD4_vs_CD8) %>%
  arrange(padj) %>%
  filter(padj < 0.05 & abs(log2FoldChange) >= 1)

write.csv(sign_res_CD4_vs_CD8,
          file = file.path(resultsDir, "DEG_results_CD4_vs_CD8.csv"),
          row.names = TRUE)

print(paste("CD4 naive vs CD8 naive DEGs:", nrow(sign_res_CD4_vs_CD8)))

# ==============================================================================
# 10. VISUALIZATIONS
# ==============================================================================

step("6/8 Venn diagram and volcano plots")

# --- Venn diagram of upregulated genes ---
up_Treg_vs_CD4 <- sign_res_Treg_vs_CD4 %>%
  filter(padj < 0.05 & log2FoldChange >= 1) %>%
  rownames()

up_Treg_vs_CD8 <- sign_res_Treg_vs_CD8 %>%
  filter(padj < 0.05 & log2FoldChange >= 1) %>%
  rownames()

Treg_genes_up <- unique(c(up_Treg_vs_CD4, up_Treg_vs_CD8))

up_CD4_vs_CD8 <- sign_res_CD4_vs_CD8 %>%
  filter(padj < 0.05 & log2FoldChange >= 1) %>%
  rownames()

up_CD4_vs_Treg <- sign_res_Treg_vs_CD4 %>%
  filter(padj < 0.05 & log2FoldChange <= -1) %>%
  rownames()

CD4_genes_up <- unique(c(up_CD4_vs_CD8, up_CD4_vs_Treg))

up_CD8_vs_CD4 <- sign_res_CD4_vs_CD8 %>%
  filter(padj < 0.05 & log2FoldChange <= -1) %>%
  rownames()

up_CD8_vs_Treg <- sign_res_Treg_vs_CD8 %>%
  filter(padj < 0.05 & log2FoldChange <= -1) %>%
  rownames()

CD8_genes_up <- unique(c(up_CD8_vs_CD4, up_CD8_vs_Treg))

venn_list <- list(Treg = Treg_genes_up, CD4_naive = CD4_genes_up, CD8_naive = CD8_genes_up)

venn_plot <- ggvenn(venn_list, fill_color = unname(condition_colors))
ggsave(file.path(resultsDir, "plots/venn_diagram_upregulated_genes.png"),
       plot = venn_plot, dpi = 300, width = 8, height = 6, units = "in", bg = "white")

# --- Volcano plots ---
comparisons <- list(
  Treg_vs_CD4 = res_Treg_vs_CD4,
  Treg_vs_CD8 = res_Treg_vs_CD8,
  CD4_vs_CD8 = res_CD4_vs_CD8
)

for (i in names(comparisons)) {
  comparison <- comparisons[[i]]

  # Label differential expression: UP means higher in the first group
  group <- strsplit(i, "_vs_")[[1]][1]
  comparison$diffexpressed <- "NO"
  comparison$diffexpressed[comparison$log2FoldChange > 1 & comparison$padj < 0.05] <-
    paste0(group, "_UP")
  comparison$diffexpressed[comparison$log2FoldChange < -1 & comparison$padj < 0.05] <-
    paste0(group, "_DOWN")

  # Top 10 genes
  comparison <- comparison[order(comparison$padj), ]
  top10_genes <- head(comparison, 10)

  # Colors
  mycolors <- c("red", "blue", "black")
  names(mycolors) <- c(paste0(group, "_UP"), paste0(group, "_DOWN"), "NO")

  # Create plot
  v <- ggplot(as.data.frame(comparison),
              aes(x = log2FoldChange, y = -log10(padj), col = diffexpressed)) +
    geom_point() +
    geom_text_repel(data = as.data.frame(top10_genes),
                    aes(label = rownames(top10_genes)),
                    size = 3, box.padding = 0.3, max.overlaps = Inf,
                    show.legend = FALSE) +
    theme_minimal() +
    scale_colour_manual(values = mycolors) +
    ggtitle(gsub("_", " ", i))

  ggsave(file.path(resultsDir, paste0("plots/volcano_plot_", i, ".png")),
         plot = v, dpi = 300, width = 8, height = 6, units = "in")
}

# ==============================================================================
# 11. CLUSTERING ANALYSIS
# ==============================================================================

step("7/8 Clustering (about two minutes)")

# Prepare annotation
annotation <- data.frame(
  Condition = dds2$condition,
  Batch = dds2$batch,
  row.names = row.names(dds2@colData)
)

# Get all DEGs
deg_use <- unique(c(
  rownames(sign_res_Treg_vs_CD4),
  rownames(sign_res_Treg_vs_CD8),
  rownames(sign_res_CD4_vs_CD8)
))

# Extract the transformed counts without the donor effect (the same values of the
# second PCA) and scale each gene (z-score)
mat <- assay(vsd_donor)[deg_use, row.names(annotation)]
scaled_mat <- t(scale(t(mat)))

# Determine optimal number of clusters
set.seed(123)

p1 <- fviz_nbclust(scaled_mat, kmeans, method = "wss")
ggsave(file.path(resultsDir, "plots/clustering/kmeans_wss.png"),
       plot = p1, dpi = 300, width = 8, height = 6, units = "in")

p2 <- fviz_nbclust(scaled_mat, kmeans, method = "silhouette", iter.max = 1000)
ggsave(file.path(resultsDir, "plots/clustering/kmeans_silhouette.png"),
       plot = p2, dpi = 300, width = 8, height = 6, units = "in")

gap_stat <- clusGap(scaled_mat, FUN = kmeans, nstart = 25,
                    K.max = 10, B = 50, iter.max = 1000)
p3 <- fviz_gap_stat(gap_stat)
ggsave(file.path(resultsDir, "plots/clustering/kmeans_gap_stat.png"),
       plot = p3, dpi = 300, width = 8, height = 6, units = "in")

set.seed(123)

p4 <- fviz_nbclust(scaled_mat, pam, method = "wss")
ggsave(file.path(resultsDir, "plots/clustering/pam_wss.png"),
       plot = p4, dpi = 300, width = 8, height = 6, units = "in")

p5 <- fviz_nbclust(scaled_mat, pam, method = "silhouette")
ggsave(file.path(resultsDir, "plots/clustering/pam_silhouette.png"),
       plot = p5, dpi = 300, width = 8, height = 6, units = "in")

# Generate heatmap with k clusters of genes
k <- 5

annotation_col <- list(
  Condition = condition_colors,
  Batch = batch_colors
)

p <- pheatmap(mat,
              scale = "row",
              cluster_rows = TRUE,
              cluster_cols = TRUE,
              cutree_cols = 3,
              cutree_rows = k,
              annotation = annotation,
              annotation_colors = annotation_col,
              show_rownames = FALSE,
              color = colorRampPalette(c("navy", "white", "red"))(50),
              silent = TRUE)

ggsave(filename = file.path(resultsDir, "plots/clustering/heatmap_DEGs.png"),
       plot = p, width = 10, height = 15, units = "in", dpi = 300)

# Extract gene clusters, numbered as they appear in the heatmap from top to bottom
tree_clus <- cutree(tree = p$tree_row, k = k)
heatmap_order <- unique(tree_clus[p$tree_row$order])
my_gene_clus <- factor(match(tree_clus, heatmap_order), levels = 1:k)
names(my_gene_clus) <- names(tree_clus)

print("Genes per cluster:")
print(table(my_gene_clus))

write.csv(data.frame(gene = names(my_gene_clus), cluster = my_gene_clus),
          file = file.path(resultsDir, "plots/clustering/gene_clusters.csv"),
          row.names = FALSE)

# Violin plots by cluster
cluster_plots <- list()

for (i in 1:k) {
  df_scaled <- data.frame(
    Expression = as.vector(scaled_mat[names(my_gene_clus[my_gene_clus == i]), ]),
    Condition = rep(colData(dds2)$condition,
                    each = nrow(scaled_mat[names(my_gene_clus[my_gene_clus == i]), ])),
    Gene = rep(rownames(scaled_mat[names(my_gene_clus[my_gene_clus == i]), ]),
               times = ncol(scaled_mat[names(my_gene_clus[my_gene_clus == i]), ]))
  )

  df_scaled$Condition <- factor(df_scaled$Condition, levels = names(condition_colors))

  violin <- ggplot(df_scaled, aes(x = Condition, y = Expression, fill = Condition)) +
    geom_violin(trim = FALSE, color = "black", linewidth = 0.5) +
    theme_bw() +
    labs(title = paste("Cluster", i),
         subtitle = paste0(length(my_gene_clus[my_gene_clus == i]), " genes"),
         x = NULL, y = NULL) +
    scale_fill_manual(values = condition_colors) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
          legend.position = "right")

  cluster_plots[[i]] <- violin

  ggsave(filename = file.path(resultsDir, "plots/clustering",
                              paste0("cluster_", i, "_violin_plot.png")),
         plot = violin, width = 6, height = 4, dpi = 300)
}

# Combined heatmap and violin plots
p_grob <- as.ggplot(p$gtable)

for (i in 1:k) {
  cluster_plots[[i]] <- cluster_plots[[i]] + theme(legend.position = "none")
}

combined_plot <- p_grob | wrap_plots(cluster_plots, ncol = 1)
combined_plot <- combined_plot + plot_layout(widths = c(4, 1))

ggsave(combined_plot,
       filename = file.path(resultsDir, "plots/clustering/combined_heatmap_with_violins.png"),
       width = 11, height = 12, units = "in", dpi = 300)

# ==============================================================================
# 12. FUNCTIONAL ENRICHMENT ANALYSIS (ORA)
# ==============================================================================

step("8/8 Functional enrichment (about two minutes)")

# Create gene lists by cluster
comparelist <- list()

for (i in 1:k) {
  genes <- my_gene_clus[my_gene_clus == i] %>%
    names() %>%
    unique()
  comparelist[[paste0("Cluster", i)]] <- genes
}

# Background: the genes that were tested, not the whole genome. All the samples
# are T cells; against the whole genome every list would look "immune"
universe_genes <- rownames(dds2)

# --- GO Biological Process ---
cclust_bp <- compareCluster(
  geneCluster = comparelist,
  fun = enrichGO,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "BP",
  universe = universe_genes,
  minGSSize = 15,
  maxGSSize = 500,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

res_bp <- as.data.frame(cclust_bp)
write.csv(res_bp,
          file = file.path(resultsDir, "plots/ORA/GOBP_clusters_results.csv"),
          row.names = FALSE)

dp_bp <- dotplot(cclust_bp, showCategory = 10) +
  theme(axis.text.y = element_text(size = 10),
        axis.title.x = element_blank())

ggsave(dp_bp,
       filename = file.path(resultsDir, "plots/ORA/dotplot_GOBP_clusters.png"),
       width = 16, height = 16, units = "in", dpi = 300)

# --- GO Molecular Function ---
cclust_mf <- compareCluster(
  geneCluster = comparelist,
  fun = enrichGO,
  OrgDb = org.Hs.eg.db,
  keyType = "SYMBOL",
  ont = "MF",
  universe = universe_genes,
  minGSSize = 15,
  maxGSSize = 500,
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

res_mf <- as.data.frame(cclust_mf)
write.csv(res_mf,
          file = file.path(resultsDir, "plots/ORA/GOMF_clusters_results.csv"),
          row.names = FALSE)

dp_mf <- dotplot(cclust_mf, showCategory = 10) +
  theme(axis.text.y = element_text(size = 10),
        axis.title.x = element_blank())

ggsave(dp_mf,
       filename = file.path(resultsDir, "plots/ORA/dotplot_GOMF_clusters.png"),
       width = 16, height = 16, units = "in", dpi = 300)

# --- KEGG Pathway (needs an Internet connection) ---
# Convert to Entrez IDs
comparelist_entrez <- list()

for (i in 1:k) {
  ann <- bitr(comparelist[[i]],
              fromType = "SYMBOL",
              toType = c("SYMBOL", "ENTREZID"),
              OrgDb = org.Hs.eg.db) %>%
    filter(!duplicated(SYMBOL))

  comparelist_entrez[[i]] <- ann$ENTREZID
}

names(comparelist_entrez) <- names(comparelist)

universe_entrez <- bitr(universe_genes,
                        fromType = "SYMBOL",
                        toType = "ENTREZID",
                        OrgDb = org.Hs.eg.db)$ENTREZID

# KEGG is downloaded from its web site: without a connection this part is
# skipped and the rest of the results stay valid
cclust_kegg <- tryCatch(
  compareCluster(
    geneCluster = comparelist_entrez,
    fun = enrichKEGG,
    organism = "hsa",
    universe = universe_entrez,
    minGSSize = 15,
    maxGSSize = 500,
    pAdjustMethod = "BH",
    pvalueCutoff = 0.05,
    qvalueCutoff = 0.05
  ),
  error = function(e) {
    message("KEGG skipped (no Internet connection?): ", conditionMessage(e))
    NULL
  }
)

if (!is.null(cclust_kegg)) {
  res_kegg <- as.data.frame(cclust_kegg)
  write.csv(res_kegg,
            file = file.path(resultsDir, "plots/ORA/KEGG_clusters_results.csv"),
            row.names = FALSE)

  dp_kegg <- dotplot(cclust_kegg, showCategory = 10)

  ggsave(dp_kegg,
         filename = file.path(resultsDir, "plots/ORA/dotplot_KEGG_clusters.png"),
         width = 16, height = 16, units = "in", dpi = 300)
}

# ==============================================================================
# 13. SESSION INFO
# ==============================================================================

sessionInfo()

message("\nDone. Tables and figures are in: ", resultsDir)
