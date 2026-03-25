#!/usr/bin/env Rscript
# deseq2_analysis.R
# Differential expression analysis using DESeq2
# Input:  data/counts_matrix.csv, data/sample_metadata.csv
# Output: results/DE_results.csv, results/volcano_plot.png, results/heatmap_top50.png

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(dplyr)
})

# ── Configuration ────────────────────────────────────────────────────────────
COUNTS_FILE   <- "data/counts_matrix.csv"
META_FILE     <- "data/sample_metadata.csv"
RESULTS_DIR   <- "results/"
PADJ_CUTOFF   <- 0.05
LFC_CUTOFF    <- 1.5

dir.create(RESULTS_DIR, showWarnings = FALSE)

# ── Load data ─────────────────────────────────────────────────────────────────
cat("Loading count matrix and metadata...\n")
counts <- read.csv(COUNTS_FILE, row.names = 1)
meta   <- read.csv(META_FILE,   row.names = 1)

# Ensure sample order matches
counts <- counts[, rownames(meta)]
stopifnot(all(colnames(counts) == rownames(meta)))

# ── DESeq2 ───────────────────────────────────────────────────────────────────
cat("Running DESeq2...\n")
dds <- DESeqDataSetFromMatrix(
  countData = round(counts),
  colData   = meta,
  design    = ~ condition
)

# Pre-filter: keep genes with >= 10 counts in at least 3 samples
keep <- rowSums(counts(dds) >= 10) >= 3
dds  <- dds[keep, ]
cat(sprintf("  Genes after filtering: %d\n", nrow(dds)))

dds <- DESeq(dds)
res <- results(dds, contrast = c("condition", "treatment", "control"),
               alpha = PADJ_CUTOFF)
res <- lfcShrink(dds, coef = "condition_treatment_vs_control", type = "apeglm")

# ── Summary & export ──────────────────────────────────────────────────────────
cat("\n--- DESeq2 Results Summary ---\n")
summary(res, alpha = PADJ_CUTOFF)

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column("gene_id") %>%
  arrange(padj)

write.csv(res_df, file.path(RESULTS_DIR, "DE_results.csv"), row.names = FALSE)
cat(sprintf("\nResults saved to %s\n", file.path(RESULTS_DIR, "DE_results.csv")))

# DE gene counts
sig_up   <- sum(res_df$padj < PADJ_CUTOFF & res_df$log2FoldChange >  LFC_CUTOFF, na.rm = TRUE)
sig_down <- sum(res_df$padj < PADJ_CUTOFF & res_df$log2FoldChange < -LFC_CUTOFF, na.rm = TRUE)
cat(sprintf("Upregulated:   %d genes\n", sig_up))
cat(sprintf("Downregulated: %d genes\n", sig_down))

# ── Volcano plot ──────────────────────────────────────────────────────────────
cat("\nGenerating volcano plot...\n")
plot_df <- res_df %>%
  filter(!is.na(padj)) %>%
  mutate(
    neg_log10_padj = -log10(padj),
    Significance = case_when(
      padj < PADJ_CUTOFF & log2FoldChange >  LFC_CUTOFF ~ "Up",
      padj < PADJ_CUTOFF & log2FoldChange < -LFC_CUTOFF ~ "Down",
      TRUE ~ "NS"
    )
  )

volcano <- ggplot(plot_df, aes(x = log2FoldChange, y = neg_log10_padj, color = Significance)) +
  geom_point(alpha = 0.6, size = 1.2) +
  scale_color_manual(values = c("Up" = "#d73027", "Down" = "#4575b4", "NS" = "grey70")) +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", color = "black") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF),         linetype = "dashed", color = "black") +
  labs(
    title    = "Volcano Plot: Treatment vs. Control",
    x        = expression(log[2]~"Fold Change"),
    y        = expression(-log[10]~"(adjusted p-value)"),
    color    = "DE Status"
  ) +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(file.path(RESULTS_DIR, "volcano_plot.png"), volcano, width = 8, height = 6, dpi = 150)
cat(sprintf("Volcano plot saved to %s\n", file.path(RESULTS_DIR, "volcano_plot.png")))

# ── PCA plot ──────────────────────────────────────────────────────────────────
cat("Generating PCA plot...\n")
vsd <- vst(dds, blind = FALSE)
pca_data <- plotPCA(vsd, intgroup = "condition", returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"), 1)

pca_plot <- ggplot(pca_data, aes(PC1, PC2, color = condition)) +
  geom_point(size = 4) +
  xlab(paste0("PC1: ", pct_var[1], "% variance")) +
  ylab(paste0("PC2: ", pct_var[2], "% variance")) +
  labs(title = "PCA of VST-normalized counts") +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(file.path(RESULTS_DIR, "pca_plot.png"), pca_plot, width = 7, height = 5, dpi = 150)

# ── Heatmap top 50 DE genes ───────────────────────────────────────────────────
cat("Generating heatmap of top 50 DE genes...\n")
top50 <- res_df %>%
  filter(!is.na(padj), padj < PADJ_CUTOFF) %>%
  slice_min(padj, n = 50) %>%
  pull(gene_id)

if (length(top50) > 0) {
  mat <- assay(vsd)[top50, ]
  mat <- mat - rowMeans(mat)

  anno <- as.data.frame(colData(vsd)[, "condition", drop = FALSE])

  png(file.path(RESULTS_DIR, "heatmap_top50.png"), width = 800, height = 1000, res = 120)
  pheatmap(
    mat,
    annotation_col = anno,
    color          = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    show_rownames  = TRUE,
    show_colnames  = TRUE,
    fontsize_row   = 7,
    main           = "Top 50 DE Genes (VST, row-centered)"
  )
  dev.off()
  cat(sprintf("Heatmap saved to %s\n", file.path(RESULTS_DIR, "heatmap_top50.png")))
} else {
  cat("Not enough significant genes for heatmap.\n")
}

cat("\nDone! All results saved to results/\n")
