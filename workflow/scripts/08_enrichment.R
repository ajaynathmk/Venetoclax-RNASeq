#!/usr/bin/env Rscript
# 08_enrichment.R: gene set enrichment (fgsea) on the DESeq2 Wald statistic.
#
# Genes are ranked by the unshrunken Wald statistic (the apeglm table has no
# `stat` column). Negative NES = set is lower with venetoclax.
# Note: fgsea's gene-label permutation p-values are optimistic with only
# 2 replicates per condition; treat padj as a ranking aid, not a strict error rate.
#
# Usage (repository root; arguments optional):
#   Rscript workflow/scripts/08_enrichment.R [wald_csv] [out_dir]
#
# msigdbr downloads the MSigDB data on first use (~33 MB), so the first run
# needs network access.

suppressPackageStartupMessages({
  library(fgsea)
  library(msigdbr)
  library(readr)
})

args     <- commandArgs(trailingOnly = TRUE)
arg      <- function(i, default) if (length(args) >= i) args[i] else default
wald_csv <- arg(1, "results/DESeq2/deseq2_unshrunken_wald.csv")
enr_dir  <- arg(2, "results/enrichment")
enr_fig  <- file.path(enr_dir, "figures")
dir.create(enr_fig, recursive = TRUE, showWarnings = FALSE)

this_dir <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else "workflow/scripts"
})
source(file.path(this_dir, "plot_style.R"))k
set.seed(1)

BiocParallel::register(BiocParallel::SerialParam(RNGseed = 1))

# ---- ranking: one value per gene symbol (largest |stat| if several IDs) ---------
wald <- read_csv(wald_csv, show_col_types = FALSE)
stopifnot(all(c("gene_id", "gene_name", "stat", "padj") %in% colnames(wald)))
stopifnot(!anyDuplicated(wald$gene_id))

rk <- wald[!is.na(wald$stat) & !is.na(wald$gene_name) & wald$gene_name != "", ]
rk <- rk[order(-abs(rk$stat)), ]
rk <- rk[!duplicated(rk$gene_name), ]
ranks <- setNames(rk$stat, rk$gene_name)

write.csv(data.frame(gene_name = names(ranks), stat = ranks),
          file.path(enr_dir, "ranked_genes_wald_stat.csv"), row.names = FALSE)
message("Ranked genes: ", length(ranks))
print(summary(ranks))
message("msigdbr version: ", as.character(packageVersion("msigdbr")))

# ---- helpers -----------------------------------------------------------------------
# works with both msigdbr APIs (collection/subcollection and category/subcategory)
get_sets <- function(collection, subcollection = NULL) {
  df <- tryCatch(
    msigdbr(species = "Homo sapiens", collection = collection,
            subcollection = subcollection),
    error = function(e)
      msigdbr(species = "Homo sapiens", category = collection,
              subcategory = subcollection))
  split(df$gene_symbol, df$gs_name)
}

run_fgsea <- function(sets, ranks, min_size = 15, max_size = 500) {
  set.seed(1)
  out <- fgsea(pathways = sets, stats = ranks, minSize = min_size, maxSize = max_size)
  as.data.frame(out[order(out$padj), ])
}

save_fgsea <- function(x, name) {
  x$leadingEdge <- vapply(x$leadingEdge, paste, character(1), collapse = ";")
  write.csv(x, file.path(enr_dir, paste0(name, ".csv")), row.names = FALSE)
}

# "GOBP_CELLULAR_RESPONSE_TO_LIPID" -> "Cellular response to lipid"
nice <- function(x) {
  x <- tolower(gsub("_", " ", x))
  x <- paste0(toupper(substring(x, 1, 1)), substring(x, 2))
  fixes <- c("^p53" = "p53", "^uv " = "UV ", "pi3k akt mtor" = "PI3K-AKT-mTOR",
             "mtorc1" = "mTORC1", "g2m" = "G2M", "^myc " = "MYC ",
             "il6 jak stat3" = "IL6-JAK-STAT3", "^e2f" = "E2F",
             "epithelial mesenchymal" = "Epithelial-mesenchymal")
  for (i in seq_along(fixes))
    x <- sub(names(fixes)[i], fixes[i], x, ignore.case = TRUE)
  x
}

# ---- Hallmark and GO BP ----------------------------------------------------------------
sets_h <- get_sets("H")
fg_h   <- run_fgsea(sets_h, ranks)
save_fgsea(fg_h, "fgsea_hallmark")
message("Hallmark: ", nrow(fg_h), " sets tested, ", sum(fg_h$padj < 0.05, na.rm = TRUE),
        " with padj < 0.05")

sets_go <- get_sets("C5", "GO:BP")
fg_go   <- run_fgsea(sets_go, ranks)
save_fgsea(fg_go, "fgsea_go_bp")
message("GO BP: ", sum(fg_go$padj < 0.05, na.rm = TRUE), " sets with padj < 0.05")

# ---- checks before interpreting -------------------------------------------------------------
# (i) leading-edge overlap between significant Hallmark sets
top_h <- fg_h[fg_h$padj < 0.05, ]
if (nrow(top_h) > 1) {
  le  <- setNames(top_h$leadingEdge, nice(sub("HALLMARK_", "", top_h$pathway)))
  jac <- sapply(le, function(a) sapply(le, function(b)
                 length(intersect(a, b)) / length(union(a, b))))
  write.csv(round(jac, 3), file.path(enr_dir, "hallmark_leading_edge_jaccard.csv"))
}

# (ii) robustness: all genes vs median-centred vs genes that passed independent filtering
ranks_c <- ranks - median(ranks)
pass    <- wald$gene_name[!is.na(wald$padj)]
ranks_f <- ranks[names(ranks) %in% pass]
fg_h_c  <- run_fgsea(sets_h, ranks_c)
fg_h_f  <- run_fgsea(sets_h, ranks_f)

pick <- function(x, suffix) setNames(x[, c("pathway", "NES", "padj")],
                                     c("pathway", paste0(c("NES_", "padj_"), suffix)))
cmp <- Reduce(function(a, b) merge(a, b, by = "pathway"),
              list(pick(fg_h, "all"), pick(fg_h_c, "centred"), pick(fg_h_f, "filtered")))
cmp <- cmp[order(cmp$padj_all), ]
write.csv(cmp, file.path(enr_dir, "hallmark_robustness.csv"), row.names = FALSE)
print(head(cmp, 15))
print(c(all      = sum(fg_h$padj   < 0.05, na.rm = TRUE),
        centred  = sum(fg_h_c$padj < 0.05, na.rm = TRUE),
        filtered = sum(fg_h_f$padj < 0.05, na.rm = TRUE)))

# ---- exploratory ATF4 test (chosen after seeing the data: hypothesis-generating) ----------------
# ATF4_Q2 is a legacy promoter-motif set in MSigDB C3, not a ChIP target list.
sets_c3   <- get_sets("C3")
sets_atf4 <- sets_c3[grep("^ATF4_", names(sets_c3))]
if (!"ATF4_Q2" %in% names(sets_atf4))
  stop("ATF4_Q2 not found in MSigDB C3 (msigdbr ", as.character(packageVersion("msigdbr")),
       "); the set was renamed or removed in this release.")

fg_atf4 <- run_fgsea(sets_atf4, ranks, min_size = 10)
write.csv(fg_atf4[, c("pathway", "size", "NES", "pval", "padj")],
          file.path(enr_dir, "atf4_exploratory.csv"), row.names = FALSE)
sig_genes <- wald$gene_name[which(wald$padj < 0.05)]
print(lapply(sets_atf4, function(s) intersect(s, sig_genes)))

stress <- "INTEGRATED_STRESS|ENDOPLASMIC_RETICULUM_STRESS|PERK|AMINO_ACID_STARVATION"
write.csv(fg_go[grepl(stress, fg_go$pathway), c("pathway", "size", "NES", "pval", "padj")],
          file.path(enr_dir, "go_stress_sets.csv"), row.names = FALSE)

# ---- collapse redundant GO terms --------------------------------------------------------------------
set.seed(1)
fg_go_sig <- fg_go[fg_go$padj < 0.05, ]
collapsed <- collapsePathways(data.table::as.data.table(fg_go_sig),
                              sets_go, ranks, pval.threshold = 0.05)
fg_go_main <- fg_go[fg_go$pathway %in% collapsed$mainPathways, ]
save_fgsea(fg_go_main, "fgsea_go_bp_collapsed")
message("GO BP after collapsing: ", length(collapsed$mainPathways), " independent terms")

# ---- figures ------------------------------------------------------------------------------------------
# Hallmark
h <- fg_h[fg_h$padj < 0.05, ]
lab_h <- nice(sub("HALLMARK_", "", h$pathway))
h$label <- factor(lab_h, levels = rev(lab_h))      # most significant on top
h$mlogp <- -log10(h$padj)

p_h <- ggplot(h, aes(NES, label, fill = mlogp)) +
  geom_col(width = 0.7, colour = "black", linewidth = 0.2) +
  geom_vline(xintercept = 0, linewidth = 0.3) +
  scale_fill_gradient(low = "#9ECAE1", high = "#08519C",
                      name = expression(-log[10]~"adj. p"),
                      guide = guide_colourbar(barwidth = 0.5, barheight = 4)) +
  labs(title = "Hallmark gene sets",
       subtitle = paste0("fgsea on the Wald statistic; ", nrow(fg_h),
                         " sets tested; padj < 0.05\nnegative NES = lower with venetoclax"),
       x = "Normalised enrichment score (NES)", y = NULL) +
  theme_pub() + theme(legend.position = "right")
save_fig(p_h, "fgsea_hallmark", 110, 80, enr_fig)

# GO BP (collapsed)
g <- head(fg_go_main, 15)
lab_g <- nice(sub("GOBP_", "", g$pathway))
g$label <- factor(lab_g, levels = rev(lab_g))
g$mlogp <- -log10(g$padj)

p_g <- ggplot(g, aes(NES, label, fill = mlogp, size = size)) +
  geom_point(shape = 21, colour = "black", stroke = 0.3) +
  scale_fill_gradient(low = "#9ECAE1", high = "#08519C",
                      name = expression(-log[10]~"adj. p"),
                      guide = guide_colourbar(order = 1, barwidth = 0.5, barheight = 4)) +
  scale_size_continuous(range = c(1.5, 5), name = "Genes in set") +
  scale_y_discrete(labels = scales::label_wrap(45)) +
  labs(title = "GO biological process (redundant terms collapsed)",
       subtitle = paste0("fgsea on the Wald statistic; top ", nrow(g), " of ",
                         length(collapsed$mainPathways), " terms after collapsing (",
                         nrow(fg_go_sig), " with padj < 0.05)"),
       x = "Normalised enrichment score (NES)", y = NULL) +
  theme_pub() + theme(legend.position = "right")
save_fig(p_g, "fgsea_go_bp", 150, 105, enr_fig)

# ATF4 enrichment curve
a  <- fg_atf4[fg_atf4$pathway == "ATF4_Q2", ]
ed <- plotEnrichmentData(sets_atf4[["ATF4_Q2"]], ranks)

p_a <- ggplot(ed$curve, aes(rank, ES)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_hline(yintercept = c(ed$posES, ed$negES), linetype = "dashed",
             linewidth = 0.3, colour = "grey60") +
  geom_line(colour = "#0072B2", linewidth = 0.5) +
  geom_rug(data = ed$ticks, aes(x = rank), inherit.aes = FALSE,
           sides = "b", linewidth = 0.15, alpha = 0.7) +
  scale_x_continuous(labels = scales::comma) +
  scale_y_continuous(expand = expansion(mult = c(0.08, 0.05))) +
  labs(title = "ATF4 motif gene set (ATF4_Q2)",
       subtitle = paste0("exploratory; NES = ", round(a$NES, 2), ", p = ",
                         signif(a$pval, 2), "; ",
                         length(intersect(sets_atf4[["ATF4_Q2"]], sig_genes)),
                         " of ", length(sig_genes), " DE genes in the set"),
       x = "Gene rank (left: higher with venetoclax, right: lower)",
       y = "Enrichment score") +
  theme_pub()
save_fig(p_a, "fgsea_atf4", 89, 66, enr_fig)

writeLines(capture.output(sessionInfo()), file.path(enr_dir, "sessionInfo.txt"))
message("08_enrichment.R finished: results in ", enr_dir)
