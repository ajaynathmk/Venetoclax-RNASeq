#!/usr/bin/env Rscript
# 07_deseq2.R: gene-level differential expression, venetoclax vs DMSO.
#
# Salmon quant.sf files -> tximport (gene level) -> DESeq2 (~ cell_line + treatment)
# -> apeglm-shrunken results, QC and result figures.
#
# Usage (from the repository root; all arguments optional):
#   Rscript workflow/scripts/07_deseq2.R [samples_csv] [quant_dir] [tx2gene_tsv] [out_dir]

suppressPackageStartupMessages({
  library(tximport)
  library(readr)
  library(DESeq2)
  library(pheatmap)
  library(patchwork)
})

# ---- arguments and paths ----------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
arg  <- function(i, default) if (length(args) >= i) args[i] else default

samples_csv <- arg(1, "config/samples.csv")
quant_dir   <- arg(2, "results/quant")
tx2gene_tsv <- arg(3, "resources/gencode_v46/tx2gene.tsv")
out_dir     <- arg(4, "results/DESeq2")
fig_dir     <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

this_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "workflow/scripts"
})
source(file.path(this_dir, "plot_style.R"))

set.seed(1)
padj_cut <- 0.05
lfc_cut  <- 0.3      # display cut-off for the figures only, not used to call DE genes

# ---- sample table (one row per sample; Salmon merged the two lanes) -----------
runs    <- read_csv(samples_csv, show_col_types = FALSE)
coldata <- unique(as.data.frame(runs[, setdiff(colnames(runs), "run")]))
rownames(coldata) <- coldata$sample
stopifnot(nrow(coldata) == 12)
coldata$cell_line <- factor(coldata$cell_line)
coldata$treatment <- factor(coldata$treatment, levels = c("DMSO", "Venetoclax"))
message("Samples:\n", paste(capture.output(print(table(coldata$cell_line, coldata$treatment))),
                            collapse = "\n"))

# ---- tximport: transcripts -> genes ----------------------------------------------
files <- file.path(quant_dir, coldata$sample, "quant.sf")
names(files) <- coldata$sample
stopifnot(all(file.exists(files)))

tx2gene <- read_tsv(tx2gene_tsv, show_col_types = FALSE)
txi <- tximport(files, type = "salmon", tx2gene = tx2gene[, 1:2],
                ignoreTxVersion = FALSE)
message("tximport: ", nrow(txi$counts), " genes x ", ncol(txi$counts), " samples")

# ---- DESeq2 --------------------------------------------------------------------
dds <- DESeqDataSetFromTximport(txi, colData = coldata,
                                design = ~ cell_line + treatment)
keep <- rowSums(counts(dds) >= 10) >= 2     # >= 10 counts in >= 2 samples
message("Genes kept after low-count filter: ", sum(keep), " of ", length(keep))
dds <- dds[keep, ]
dds <- DESeq(dds)

res     <- results(dds, name = "treatment_Venetoclax_vs_DMSO", alpha = padj_cut)
res_shr <- lfcShrink(dds, coef = "treatment_Venetoclax_vs_DMSO",
                     type = "apeglm", res = res)
print(summary(res))

# ---- result tables -----------------------------------------------------------------
gene_info <- unique(as.data.frame(tx2gene[, c("gene_id", "gene_name", "gene_type")]))

res_df <- as.data.frame(res_shr)
res_df$gene_id <- rownames(res_df)
res_df <- merge(res_df, gene_info, by = "gene_id", all.x = TRUE)
res_df <- res_df[order(res_df$padj), ]
stopifnot(nrow(res_df) == nrow(res))        # merge must not duplicate genes
message("Genes with padj < ", padj_cut, ": ", sum(res_df$padj < padj_cut, na.rm = TRUE))

# the apeglm table has no Wald statistic; the enrichment step ranks genes by it
wald_df <- as.data.frame(res)
wald_df$gene_id <- rownames(wald_df)
wald_df <- merge(wald_df, gene_info, by = "gene_id", all.x = TRUE)
wald_df <- wald_df[order(wald_df$padj), ]
stopifnot(nrow(wald_df) == nrow(res))

write.csv(res_df, file.path(out_dir, "deseq2_venetoclax_vs_DMSO.csv"), row.names = FALSE)
write.csv(res_df[which(res_df$padj < padj_cut), ],
          file.path(out_dir, "deseq2_venetoclax_vs_DMSO_sig.csv"), row.names = FALSE)
write.csv(wald_df, file.path(out_dir, "deseq2_unshrunken_wald.csv"), row.names = FALSE)
write.csv(counts(dds, normalized = TRUE), file.path(out_dir, "normalized_counts.csv"))
saveRDS(dds, file.path(out_dir, "dds.rds"))

key <- c("BCL2", "MCL1", "BCL2L1", "BCL2L11", "BAX", "BAK1", "BBC3", "PMAIP1")
key_df <- res_df[res_df$gene_name %in% key,
                 c("gene_name", "baseMean", "log2FoldChange", "pvalue", "padj")]
write.csv(key_df, file.path(out_dir, "key_apoptosis_genes.csv"), row.names = FALSE)
print(key_df)

# ---- sample-level QC figures -----------------------------------------------------------
vsd <- vst(dds, blind = TRUE)      # visualisation only; tests use raw counts

pca <- plotPCA(vsd, intgroup = c("cell_line", "treatment"), returnData = TRUE)
pct <- round(100 * attr(pca, "percentVar"), 1)

# cell-line effect removed: centre each gene within its cell line
mat   <- assay(vsd)
cl    <- colData(vsd)$cell_line
mat_c <- mat
for (l in levels(cl)) {
  i <- cl == l
  mat_c[, i] <- mat[, i] - rowMeans(mat[, i, drop = FALSE])
}
top   <- order(apply(mat_c, 1, var), decreasing = TRUE)[1:500]
pc    <- prcomp(t(mat_c[top, ]))
pct_c <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
pca_c <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], name = colnames(vsd),
                    cell_line = colData(vsd)$cell_line,
                    treatment = colData(vsd)$treatment)

pca_layers <- function(labels = TRUE) {
  c(list(
      geom_point(size = 2.2, colour = "black", stroke = 0.3, alpha = 0.8),
      scale_fill_manual(values = pal_cell, name = "Cell line"),
      scale_colour_manual(values = pal_cell, guide = "none"),
      scale_shape_manual(values = c(DMSO = 21, Venetoclax = 24), name = "Treatment"),
      guides(fill  = guide_legend(override.aes = list(shape = 21)),
             shape = guide_legend(override.aes = list(fill = "grey70"))),
      scale_x_continuous(expand = expansion(mult = 0.15)),
      scale_y_continuous(expand = expansion(mult = 0.15))),
    if (labels) list(
      geom_text_repel(aes(label = name, colour = cell_line), size = 5 * pt_to_mm,
                      family = base_family, show.legend = FALSE,
                      min.segment.length = 0, segment.size = 0.2,
                      box.padding = 0.4, max.overlaps = Inf, seed = 1)))
}

p_pca_a <- ggplot(pca, aes(PC1, PC2, fill = cell_line, shape = treatment)) +
  pca_layers(labels = FALSE) +
  labs(x = paste0("PC1: ", pct[1], "% variance"),
       y = paste0("PC2: ", pct[2], "% variance")) +
  theme_pub()
p_pca_b <- ggplot(pca_c, aes(PC1, PC2, fill = cell_line, shape = treatment)) +
  pca_layers(labels = TRUE) +
  labs(x = paste0("PC1: ", pct_c[1], "% variance"),
       y = paste0("PC2: ", pct_c[2], "% variance")) +
  theme_pub()

fig_pca <- p_pca_a + p_pca_b + plot_layout(guides = "collect") +
  plot_annotation(
    title = "Principal component analysis of samples",
    subtitle = paste0("Variance-stabilised counts, 500 most variable of ", nrow(vsd),
                      " genes (total count >= 10); b: gene means within each cell line removed"),
    tag_levels = "a",
    theme = theme(plot.title    = element_text(size = 8, face = "bold", family = base_family),
                  plot.subtitle = element_text(size = 6, colour = "grey30", family = base_family))) &
  theme(legend.position = "bottom")
save_fig(fig_pca, "pca_panels", 183, 78, fig_dir)

# sample-to-sample distances
sd_mat  <- as.matrix(dist(t(assay(vsd))))
ann     <- data.frame(`Cell line` = colData(vsd)$cell_line,
                      Treatment   = colData(vsd)$treatment,
                      row.names   = colnames(vsd), check.names = FALSE)
ann_col <- list(`Cell line` = pal_cell, Treatment = pal_trt)
mx   <- max(sd_mat)
brks <- pretty(c(0, mx), n = 4)
brks <- brks[brks <= mx & (mx - brks) > 0.1 * mx]

ph <- pheatmap(sd_mat,
               clustering_distance_rows = as.dist(sd_mat),
               clustering_distance_cols = as.dist(sd_mat),
               annotation_col = ann, annotation_row = ann, annotation_colors = ann_col,
               color = colorRampPalette(rev(RColorBrewer::brewer.pal(9, "Blues")))(255),
               border_color = NA, fontsize = 6,
               treeheight_row = 15, treeheight_col = 15,
               legend_breaks = c(brks, mx),
               legend_labels = c(brks, "Euclidean\ndistance"),
               main = "Sample-to-sample distances (Euclidean, VST counts)", silent = TRUE)
i <- which(ph$gtable$layout$name == "main")
if (length(i)) ph$gtable$grobs[[i]]$gp <- gpar(fontsize = 8, fontface = "bold")
gt <- gtable::gtable_add_padding(ph$gtable, unit(c(3, 2, 2, 2), "mm"))
save_grid(gt, "sample_distance", 125, 105, fig_dir)

# ---- diagnostic and result figures --------------------------------------------------------
n_tested <- sum(!is.na(res_df$padj))
sub_txt  <- paste0("apeglm-shrunken log2 fold change; cut-offs: padj < ", padj_cut,
                   ", |log2FC| > ", lfc_cut, "\n",
                   format(n_tested, big.mark = ","),
                   " of ", format(nrow(res_df), big.mark = ","),
                   " genes tested after independent filtering")

# raw p-value histogram
pv <- as.data.frame(res)
pv <- pv[!is.na(pv$pvalue) & pv$baseMean > 1, ]
p_pv <- ggplot(pv, aes(pvalue)) +
  geom_histogram(binwidth = 0.05, boundary = 0, fill = "#0072B2",
                 colour = "white", linewidth = 0.2) +
  labs(title = "Distribution of raw p-values",
       subtitle = paste0(nrow(pv), " genes with mean normalised count > 1; ",
                         "a peak near 0 on a flat background is expected"),
       x = "Raw p-value", y = "Number of genes") +
  theme_pub()
save_fig(p_pv, "pvalue_histogram", 100, 70, fig_dir)

# dispersion estimates
md <- as.data.frame(mcols(dds))
md <- md[!is.na(md$dispGeneEst) & !is.na(md$dispFit) & md$baseMean > 0, ]
disp_pts <- rbind(
  data.frame(baseMean = md$baseMean, disp = pmax(md$dispGeneEst, 1e-8),
             type = "Gene-wise estimate"),
  data.frame(baseMean = md$baseMean, disp = md$dispersion, type = "Final (shrunken)"))
trend <- data.frame(baseMean = md$baseMean, disp = md$dispFit, type = "Fitted trend")
trend <- trend[order(trend$baseMean), ]

p_disp <- ggplot(disp_pts, aes(baseMean, disp, colour = type)) +
  geom_point(size = 0.5, alpha = 0.5, stroke = 0) +
  geom_line(data = trend, linewidth = 0.8) +
  scale_x_log10(labels = lab_pow10) +
  scale_y_log10(labels = lab_pow10) +
  scale_colour_manual(values = c(`Gene-wise estimate` = "grey50",
                                 `Final (shrunken)`  = "#0072B2",
                                 `Fitted trend`      = "#D55E00"),
                      breaks = c("Final (shrunken)", "Fitted trend", "Gene-wise estimate"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
  labs(title = "Dispersion estimates",
       subtitle = paste0(nrow(md), " genes; design ", format(design(dds))),
       x = "Mean of normalised counts", y = "Dispersion") +
  theme_pub()
save_fig(p_disp, "dispersion", 120, 82, fig_dir)

# MA plot
ma <- res_df[!is.na(res_df$padj), ]
ma$sig <- ma$padj < padj_cut & abs(ma$log2FoldChange) > lfc_cut
ma <- ma[order(ma$sig), ]
ylim <- ceiling(max(abs(ma$log2FoldChange)) * 10) / 10

p_ma <- ggplot(ma, aes(baseMean, log2FoldChange, colour = sig)) +
  geom_hline(yintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
             linewidth = 0.3, colour = "grey35") +
  geom_point(size = 0.7, alpha = 0.6, stroke = 0) +
  scale_x_log10(breaks = c(1e1, 1e2, 1e3, 1e4, 1e5), labels = lab_pow10) +
  scale_y_continuous(limits = c(-ylim, ylim)) +
  scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = col_up),
                      labels = c("Not significant", "Significant"), name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1))) +
  labs(title = "MA plot, venetoclax vs DMSO", subtitle = sub_txt,
       x = "Mean of normalised counts",
       y = expression("Shrunken"~log[2]~"fold change (venetoclax / DMSO)")) +
  theme_pub()
save_fig(p_ma, "ma_plot", 120, 82, fig_dir)

# volcano plot
vol <- res_df[!is.na(res_df$padj), ]
big_fc <- abs(vol$log2FoldChange) > lfc_cut
sig_p  <- vol$padj < padj_cut
vol$status <- factor(ifelse(sig_p & big_fc, "both",
                     ifelse(sig_p, "p", ifelse(big_fc, "fc", "ns"))),
                     levels = c("ns", "fc", "p", "both"))
vol <- vol[order(vol$status), ]
both <- vol[vol$status == "both", ]
lab  <- head(both[order(both$padj), ], 10)
xlim <- ceiling(max(abs(vol$log2FoldChange)) * 10) / 10

p_vol <- ggplot(vol, aes(log2FoldChange, -log10(padj), colour = status)) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
             linewidth = 0.3, colour = "grey20") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed",
             linewidth = 0.3, colour = "grey20") +
  geom_point(size = 0.8, alpha = 0.6, stroke = 0) +
  geom_text_repel(data = lab, aes(label = gene_name),
                  size = 6 * pt_to_mm, family = base_family, fontface = "italic",
                  colour = "black", min.segment.length = 0, segment.size = 0.2,
                  box.padding = 0.3, max.overlaps = Inf, seed = 1) +
  scale_x_continuous(limits = c(-xlim, xlim)) +
  scale_colour_manual(
    values = c(ns = "grey30", fc = "forestgreen", p = "royalblue", both = "red2"),
    labels = expression(NS, Log[2]~FC, "Adj. p-value", "Adj. p-value and"~log[2]~FC),
    name = NULL) +
  guides(colour = guide_legend(nrow = 2, override.aes = list(size = 1.8, alpha = 1))) +
  labs(title = "Venetoclax vs DMSO", subtitle = sub_txt,
       x = expression(Log[2]~"fold change"),
       y = expression(-Log[10]~"adjusted"~italic(p))) +
  theme_pub()
save_fig(p_vol, "volcano", 100, 90, fig_dir)

# ---- provenance -------------------------------------------------------------------------------
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("07_deseq2.R finished: results in ", out_dir)
