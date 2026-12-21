#!/usr/bin/env Rscript
# 09_validate_vs_geo.R: compare this pipeline with the authors' public counts.
#
# The authors (GSE161939) aligned with STAR and counted with featureCounts on an
# older Ensembl/GENCODE annotation; this pipeline used Salmon + tximport on
# GENCODE v46. Two questions:
#   1. Do the gene counts of the 12 venetoclax/DMSO samples agree?
#   2. Does the same DESeq2 model (~ cell_line + treatment) on THEIR counts give
#      the same venetoclax effect (Wald statistic, log2 fold change) as on OURS?
#
# Usage (repository root; arguments optional):
#   Rscript workflow/scripts/09_validate_vs_geo.R [dds_rds] [wald_csv] [geo_counts_gz] [out_dir]

suppressPackageStartupMessages(library(DESeq2))

args     <- commandArgs(trailingOnly = TRUE)
arg      <- function(i, default) if (length(args) >= i) args[i] else default
dds_rds  <- arg(1, "results/DESeq2/dds.rds")
wald_csv <- arg(2, "results/DESeq2/deseq2_unshrunken_wald.csv")
geo_file <- arg(3, "resources/GSE161939_24Sample_NovaSeq_readcount_matrix.tsv.gz")
out_dir  <- arg(4, "results/validation")
fig_dir  <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

this_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "workflow/scripts"
})
source(file.path(this_dir, "plot_style.R"))
set.seed(1)

strip_version <- function(x) sub("\\.[0-9]+$", "", x)

# ---- our counts (gene level, tximport, low-count filter already applied) -------------
dds <- readRDS(dds_rds)
m   <- counts(dds)
m   <- m[!grepl("_PAR_Y$", rownames(m)), , drop = FALSE]   # PAR copies duplicate the X genes
rownames(m) <- strip_version(rownames(m))
stopifnot(!anyDuplicated(rownames(m)))
samples <- colnames(m)

# ---- authors' counts ------------------------------------------------------------------
geo <- read.delim(gzfile(geo_file), check.names = FALSE, stringsAsFactors = FALSE)
if (ncol(geo) == 25) {                 # gene IDs came in as the first column
  rownames(geo) <- geo[[1]]
  geo <- geo[, -1, drop = FALSE]
}
stopifnot(ncol(geo) == 24)
geo <- as.matrix(geo)
rownames(geo) <- strip_version(rownames(geo))
if (anyDuplicated(rownames(geo))) {
  message("Dropping ", sum(duplicated(rownames(geo))), " duplicated gene IDs in the authors' matrix")
  geo <- geo[!duplicated(rownames(geo)), , drop = FALSE]
}
colnames(geo) <- gsub(".", "_", colnames(geo), fixed = TRUE)  # MHHCALL4.Ven.1 -> MHHCALL4_Ven_1
stopifnot(all(samples %in% colnames(geo)))
geo <- geo[, samples, drop = FALSE]   # the 12 venetoclax / DMSO samples, same order as ours

common <- intersect(rownames(m), rownames(geo))
message("Genes: ours (filtered) ", nrow(m), "; authors ", nrow(geo),
        "; in common ", length(common))

# ---- 1. count agreement ------------------------------------------------------------------
per_sample <- do.call(rbind, lapply(samples, function(s) {
  a <- m[common, s]; b <- geo[common, s]
  keep <- (a + b) > 0
  data.frame(sample = s,
             pearson_log2   = cor(log2(a[keep] + 1), log2(b[keep] + 1)),
             spearman       = cor(a[keep], b[keep], method = "spearman"),
             total_ours_M   = sum(m[, s]) / 1e6,
             total_authors_M = sum(geo[, s]) / 1e6)
}))
write.csv(per_sample, file.path(out_dir, "count_agreement_per_sample.csv"), row.names = FALSE)

df_c <- data.frame(ours    = log10(rowMeans(m[common, , drop = FALSE]) + 1),
                   authors = log10(rowMeans(geo[common, , drop = FALSE]) + 1))
r_c <- cor(df_c$ours, df_c$authors)

p_c <- ggplot(df_c, aes(authors, ours)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              linewidth = 0.3, colour = "grey30") +
  geom_point(size = 0.4, alpha = 0.25, stroke = 0, colour = "#0072B2") +
  labs(title = "Gene counts: this pipeline vs authors",
       subtitle = sprintf("mean of 12 samples; %s genes; Pearson r = %.3f",
                          format(nrow(df_c), big.mark = ","), r_c),
       x = expression(log[10]~"(authors' mean count + 1)"),
       y = expression(log[10]~"(Salmon mean count + 1)")) +
  theme_pub()
save_fig(p_c, "count_correlation", 89, 89, fig_dir)

# ---- 2. same model on the authors' counts -----------------------------------------------------
cd <- as.data.frame(colData(dds))[samples, c("cell_line", "treatment")]
gm <- round(geo[, samples])
storage.mode(gm) <- "integer"
dds_g <- DESeqDataSetFromMatrix(gm, cd, design = ~ cell_line + treatment)
dds_g <- dds_g[rowSums(counts(dds_g) >= 10) >= 2, ]
dds_g <- DESeq(dds_g)
res_g <- as.data.frame(results(dds_g, name = "treatment_Venetoclax_vs_DMSO", alpha = 0.05))
res_g$id <- rownames(res_g)

wald <- read.csv(wald_csv, stringsAsFactors = FALSE)
wald <- wald[!grepl("_PAR_Y$", wald$gene_id), ]
wald$id <- strip_version(wald$gene_id)

cmp <- merge(wald[, c("id", "gene_name", "log2FoldChange", "stat", "pvalue", "padj")],
             res_g[, c("id", "log2FoldChange", "stat", "pvalue", "padj")],
             by = "id", suffixes = c("_ours", "_authors"))
cmp <- cmp[!is.na(cmp$stat_ours) & !is.na(cmp$stat_authors), ]
cmp$de_ours    <- !is.na(cmp$padj_ours)    & cmp$padj_ours    < 0.05
cmp$de_authors <- !is.na(cmp$padj_authors) & cmp$padj_authors < 0.05
write.csv(cmp[order(cmp$padj_ours), ], file.path(out_dir, "de_comparison.csv"), row.names = FALSE)

r_stat_p <- cor(cmp$stat_ours, cmp$stat_authors)
r_stat_s <- cor(cmp$stat_ours, cmp$stat_authors, method = "spearman")
r_lfc_s  <- cor(cmp$log2FoldChange_ours, cmp$log2FoldChange_authors, method = "spearman")

our_de   <- cmp[cmp$de_ours, ]
same_dir <- mean(sign(our_de$stat_ours) == sign(our_de$stat_authors))
nom_sig  <- sum(our_de$pvalue_authors < 0.05, na.rm = TRUE)

lab <- head(our_de[order(-abs(our_de$stat_ours)), ], 8)
cmp_plot <- cmp[order(cmp$de_ours), ]
p_w <- ggplot(cmp_plot, aes(stat_authors, stat_ours, colour = de_ours)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              linewidth = 0.3, colour = "grey30") +
  geom_point(size = 0.5, alpha = 0.4, stroke = 0) +
  geom_text_repel(data = lab, aes(label = gene_name), colour = "black",
                  size = 6 * pt_to_mm, family = base_family, fontface = "italic",
                  min.segment.length = 0, segment.size = 0.2, max.overlaps = Inf, seed = 1) +
  scale_colour_manual(values = c(`FALSE` = "grey65", `TRUE` = col_up),
                      labels = c("Other genes", "DE in this pipeline (padj < 0.05)"),
                      name = NULL) +
  guides(colour = guide_legend(override.aes = list(size = 1.8, alpha = 1))) +
  labs(title = "Venetoclax effect: this pipeline vs authors' counts",
       subtitle = sprintf("Wald statistic, same DESeq2 model; %s genes; Pearson r = %.2f",
                          format(nrow(cmp), big.mark = ","), r_stat_p),
       x = "Wald statistic (authors' counts)", y = "Wald statistic (Salmon counts)") +
  theme_pub()
save_fig(p_w, "wald_agreement", 100, 95, fig_dir)

# ---- summary ------------------------------------------------------------------------------------------
summary_txt <- c(
  "Validation against GSE161939 (authors' featureCounts matrix; 12 venetoclax/DMSO samples)",
  "",
  sprintf("Genes in our filtered set: %d; in authors' matrix: %d; in common (version-stripped IDs): %d (%.1f%% of ours)",
          nrow(m), nrow(geo), length(common), 100 * length(common) / nrow(m)),
  sprintf("Mean-count correlation across genes (log10): Pearson r = %.3f", r_c),
  sprintf("Per-sample correlation of counts: Spearman %.3f-%.3f (median %.3f); Pearson on log2(count+1) %.3f-%.3f",
          min(per_sample$spearman), max(per_sample$spearman), median(per_sample$spearman),
          min(per_sample$pearson_log2), max(per_sample$pearson_log2)),
  "",
  sprintf("Same DESeq2 model on their counts: %d genes tested after filtering; %d with padj < 0.05",
          nrow(dds_g), sum(res_g$padj < 0.05, na.rm = TRUE)),
  sprintf("Genes compared (statistic available in both): %d", nrow(cmp)),
  sprintf("Wald statistic: Pearson r = %.3f, Spearman rho = %.3f", r_stat_p, r_stat_s),
  sprintf("Unshrunken log2 fold change: Spearman rho = %.3f", r_lfc_s),
  sprintf("Our DE genes (padj < 0.05) in the comparison: %d; same direction with their counts: %.0f%%; nominal p < 0.05 with their counts: %d",
          nrow(our_de), 100 * same_dir, nom_sig),
  sprintf("DE in both pipelines (padj < 0.05): %d (ours %d, theirs %d)",
          sum(cmp$de_ours & cmp$de_authors), sum(cmp$de_ours), sum(cmp$de_authors)),
  "",
  "Note: the authors' own analysis used limma-voom with FDR < 0.1 and |log2FC| > 1 on",
  "protein-coding genes, a different test and threshold; it is not reproduced here."
)
writeLines(summary_txt, file.path(out_dir, "validation_summary.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat(summary_txt, sep = "\n")
message("09_validate_vs_geo.R finished: results in ", out_dir)