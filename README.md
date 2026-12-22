# Venetoclax RNA-seq: a reproducible Snakemake pipeline

[![CI](https://github.com/ajaynathmk/Venetoclax-RNASeq/actions/workflows/ci.yml/badge.svg)](https://github.com/ajaynathmk/Venetoclax-RNASeq/actions/workflows/ci.yml)

An RNA-seq pipeline that compares **venetoclax with DMSO** in three Ph-like acute lymphoblastic leukaemia (ALL) cell lines (MHH-cALL-4, MUTZ-5, TVA-1), starting from public raw reads (GEO GSE161939 / BioProject PRJNA679952) and ending in differential expression, pathway enrichment and a comparison with the original authors' count matrix. It uses GENCODE v46, Salmon, tximport, DESeq2 and fgsea, runs under Snakemake, and is packaged as a pinned micromamba environment and a Docker image.

---

## Main problem with this analysis

**There are only two biological replicates per condition, and the result does not reproduce the original paper's gene list.** The design is 3 cell lines × 2 treatments × 2 replicates (12 samples, 24 sequencing runs). With so few replicates, dispersion estimates are noisy and the DESeq2 call finds only **41 genes** at padj < 0.05. The original authors used a different pipeline (STAR, featureCounts, limma-voom, FDR < 0.1, |log2FC| > 1, protein-coding genes) and I did not try to match it. Counts from the two pipelines agree well (per-sample Spearman 0.93 to 0.94) and the direction of change is the same for every one of my DE genes that is present in their data, but the two DE *lists* overlap in only 24 genes. Treat the results below as a documented, re-runnable analysis of a small dataset, not as a new biological finding.

---

## Report

The write-up (LaTeX sources) is in [`LaTeX/`](LaTeX/). Build it with `make -C LaTeX`; tables, numbers and figures are generated from `results/` by the scripts in `LaTeX/scripts/`. The exploratory R Markdown notebook is in [`Notebooks/`](Notebooks/). The notebook is not part of the workflow: the scripts and Snakemake are the source of truth, because knitting the notebook overwrites files in `results/` and makes Snakemake re-run the later stages.

---

## Contents

1. [Dataset](#dataset)
2. [Workflow overview](#workflow-overview)
3. [How to run it](#how-to-run-it)
4. [Methods and parameters](#methods-and-parameters)
5. [Quality control findings](#quality-control-findings)
6. [Results](#results)
7. [Limitations](#limitations)
8. [Reproducibility checks](#reproducibility-checks)
9. [Repository layout](#repository-layout)
10. [Troubleshooting](#troubleshooting)
11. [Planned work](#planned-work)
12. [Tools and references](#tools-and-references)

---

## Dataset

| | |
|---|---|
| Study | GEO GSE161939 (BioProject PRJNA679952) |
| Organism | *Homo sapiens* |
| Cell lines | MHH-cALL-4, MUTZ-5, TVA-1 (Ph-like ALL) |
| Comparison used here | venetoclax vs DMSO |
| Samples used | 12 (3 cell lines × 2 treatments × 2 replicates) |
| Sequencing runs | 24 (two runs per sample, quantified together) |
| Reads | NovaSeq, paired-end 2 × 150 bp, unstranded, Nextera adapters |
| Not used | combination, ruxolitinib and dasatinib arms (present in the authors' 24-sample matrix) |
| Run table and sample sheet | `metadata/`, `config/samples.csv` |

The authors also deposited a read-count matrix (`GSE161939_24Sample_NovaSeq_readcount_matrix.tsv.gz`). It is used only for validation (stage 9), never as input to the main analysis.

---

## Workflow overview

```
  ENA run table (metadata/)
          │  curl / wget  (max 2 downloads at a time)
          ▼
   raw FASTQ ──► FastQC ──► MultiQC
          │
          ▼  fastp (trimming)
   trimmed FASTQ
          │
          ▼  Salmon 1.10.3  (GENCODE v46 transcriptome, no decoys)
   per-sample quant.sf
          │
          ▼  tximport  (gene level, length offsets)
          ▼  DESeq2    ~ cell_line + treatment     ──► tables + QC figures
          ▼  fgsea     (Wald statistic ranking)    ──► Hallmark, GO BP, ATF4 check
          ▼
   validation against the authors' GEO counts      ──► summary + figures
```

| Stage | Script / rule | Tool |
|---|---|---|
| Sample sheet, reference, tx2gene, index | `00`–`03` shell scripts | GENCODE v46, Salmon |
| Fetch reads | `04_fetch_fastq.sh` | curl, wget |
| Read QC and trimming | `05_qc_trim.sh` | FastQC, fastp, MultiQC |
| Quantification | `06_salmon_quant.sh` | Salmon |
| Differential expression | `07_deseq2.R` (rule `deseq2`) | tximport, DESeq2, apeglm |
| Enrichment | `08_enrichment.R` (rule `enrichment`) | fgsea, msigdbr |
| Validation | `09_validate_vs_geo.R` (rules `download_geo_counts`, `validate_vs_geo`) | DESeq2 |

All figures share one theme, `workflow/scripts/plot_style.R`.

---

## How to run it

Allow roughly 7 GB of disk for the Docker image, and more for reads, the reference and Salmon output. The enrichment stage takes about four minutes.

### Option 1: Docker

```bash
# build the image (MSigDB gene sets are cached inside it at build time)
docker build -t venetoclax-rnaseq .

# dry run against your working copy, as your own user ID
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache \
  -e XDG_DATA_HOME=/tmp/.local/share -e XDG_CONFIG_HOME=/tmp/.config \
  -v "$PWD":/pipeline -w /pipeline \
  venetoclax-rnaseq snakemake -n --resources net=2
```

- Replace `snakemake -n --resources net=2` with `snakemake -c6 --resources net=2 --rerun-incomplete` for a real run.
- `--user` makes files written to the mounted folder belong to you instead of the container user.
- The `-e` variables point the container user's cache and config folders at `/tmp`, because that user ID has no home directory.
- On Windows, use WSL2 with Docker Desktop and turn on its WSL integration.

### Option 2: micromamba

```bash
# use the lock file: environment.yml is currently missing some packages (see below)
micromamba create -n venetoclax-rnaseq -f envs/environment.lock.yml
micromamba activate venetoclax-rnaseq

snakemake -n                                              # dry run
snakemake -c4 --resources net=2 --config test_mode=true   # small smoke test
snakemake -c6 --resources net=2 --rerun-incomplete        # full run
```

- Do not pass `Snakefile` as a target. Snakemake reads it as a rule name and stops with `MissingRuleException`.
- `--forcerun <rule>` re-runs one stage (for example `--forcerun enrichment`).

### Environment files

| File | Purpose |
|---|---|
| `envs/environment.yml` | Short, hand-maintained package list. **Known gap:** it does not list `patchwork`, `gtable`, `scales`, `RColorBrewer`, `data.table` or `BiocParallel`, which the R scripts need, and it contains an absolute `prefix:` line. |
| `envs/environment.lock.yml` | Full resolved export (419 packages). The Docker image installs from this, and it is the file to use for an exact environment. |

### Settings

Edit `config/config.yaml`.

| Key | Meaning |
|---|---|
| `samples` | sample sheet path |
| `reference_dir` | where the GENCODE reference is built (`resources/gencode_v46`) |
| `gencode_release` | 46 |
| `index_mode` | `nodecoy` (transcriptome-only index) |
| `threads` | threads per job |
| `test_mode` | `true` uses a small subset of reads |
| `test_pairs` | read pairs per run in test mode (200000) |
| `geo_counts_url` | URL of the authors' count matrix |

Optional, not in the file: `--config test_stats=true` also runs the statistics stages in test mode (off by default, because a subset gives meaningless statistics).

---

## Methods and parameters

**Reference.** GENCODE release 46 transcriptome, **no genomic decoys**. 889 transcripts with duplicate sequences were removed before building the Salmon index.

**Trimming and quantification (fastp, Salmon).** Reads are trimmed with fastp 0.23.4 (Nextera adapter on both mates, minimum length 36) and quantified with Salmon 1.10.3 (`-l A --validateMappings --seqBias --gcBias`) against the transcriptome-only index. Both lanes of a sample are quantified together.

**Gene-level counts (tximport).** Transcript estimates are summarised to genes with length offsets, which enter DESeq2 as `normalizationFactors`.

**Differential expression (DESeq2).** Model `~ cell_line + treatment`, with the cell line as a blocking factor. Genes need at least 10 counts in at least 2 samples (19,346 genes kept). Significance is **padj < 0.05 with no fold-change threshold**. A display cut-off of |log2FC| > 0.3 (`lfc_cut`) is used for figures only. apeglm shrunken fold changes are used for plotting only. The variance-stabilising transform (`blind = TRUE`) is used for PCA and distance plots only, never for testing.

**Enrichment (fgsea).** Genes are ranked by the **unshrunken Wald statistic** (19,267 genes, one value per gene symbol). Gene sets are MSigDB Hallmark and GO Biological Process (msigdbr 25.1.1), with `collapsePathways` applied to GO. `BiocParallel::SerialParam(RNGseed = 1)` makes the result deterministic. An exploratory test of the ATF4 target set (`ATF4_Q2`, MSigDB C3) is included. Hallmark robustness is checked under alternative gene filters, and leading-edge overlap is measured with the Jaccard index.

**Validation.** Gene IDs in the authors' matrix are versioned and come from an older annotation, so versions are stripped, `_PAR_Y` duplicates are dropped and sample names are mapped (`MHHCALL4.Ven.1` becomes `MHHCALL4_Ven_1`). The same DESeq2 model is then run on their counts for the same 12 samples.

**Figures.** 89 mm and 183 mm widths, Arial, 5 to 8 pt text, vector PDF (`cairo_pdf`) plus 300 dpi PNG, Okabe-Ito colours.

---

## Quality control findings

QC outputs are the FastQC/MultiQC reports and, from DESeq2, a PCA, a sample-to-sample distance heatmap, a p-value histogram and a dispersion plot (`results/DESeq2/`).

- **Reads.** 454.6 M read pairs in 24 runs, 98.2 % passed fastp; Q30 92.4 to 94.3 %, GC 50.4 to 51.6 %. After trimming, Nextera adapter content is at most 0.007 % (raw: up to 30.3 %).
- **Salmon.** Library type IU (unstranded) in all 12 samples; mapping rate 89.5 to 91.9 %; 26.3 to 41.6 M assigned fragments per sample. No sample was an outlier and none was excluded.
- **Independent filtering is substantial.** 8,627 genes were set aside because their mean count was below about 173, which is expected when most genes have low counts.
- **Quantification agrees with the authors' counts.** Per-sample Spearman correlation 0.934 to 0.941, and mean-count agreement (log10, Pearson) 0.920.
- **Gene matching.** 93.1 % of my genes (18,011 of 19,346) are found in the authors' matrix after stripping versions.
- **MultiQC limitation.** Raw and trimmed FastQC files share sample names, so the MultiQC report shows only the trimmed ones. Raw-read adapter content was read from the FastQC files directly.

The PCA, distance and dispersion figures are produced for every run. Read them before trusting the DE call; they are the main check that the cell line, not the treatment, dominates the variance.

---

## Results

Overview: DESeq2 tested 19,346 genes and called **41 differentially expressed genes** (**12 up, 29 down**) at padj < 0.05. Enrichment analysis found a small, robust core of down-regulated Hallmark sets, and the ATF4 hypothesis was not confirmed.

| Item | Result |
|---|---|
| Genes tested | 19,346 |
| DE genes (padj < 0.05) | 41 (12 up, 29 down) |
| Significant Hallmark sets | 11 (all genes) / 11 (centred) / 4 (filtered) |
| Significant GO BP terms | 306, collapsed to 123 |
| `ATF4_Q2` target set | NES about -1.22, p about 0.093, 0 of 41 DE genes in the set: **not confirmed** |
| *BBC3* | p = 0.0157, padj = 0.406: does not pass multiple-testing correction |

- **Robust core.** Four Hallmark sets stay significant under every variant: p53 pathway, hypoxia, UV response (up) and PI3K-AKT-mTOR signalling. The other significant sets are suggestive only.
- **GO themes are broad.** They add little beyond Hallmark.
- **Apoptosis genes.** BCL-2-family genes are listed in `key_apoptosis_genes.csv`; none is significant.

These are patterns in a small dataset, not a mechanism.

### Validation against the authors' counts

| Check | Result |
|---|---|
| Same DESeq2 model on the authors' counts | 73 genes at padj < 0.05 |
| Wald statistic agreement | Pearson 0.767, Spearman 0.748 |
| log2 fold-change agreement | Spearman 0.657 |
| My DE genes present in their table | 39 |
| Same direction of change | 39 of 39 |
| Nominally significant in their data | 38 of 39 |
| DE in both pipelines | 24 |

![Volcano plot](LaTeX/figures/volcano.png)

### Output files

| File | Content |
|---|---|
| `deseq2_venetoclax_vs_DMSO.csv`, `_sig.csv` | DE results (shrunken log2FC) and the significant subset |
| `deseq2_unshrunken_wald.csv` | Wald statistics used for ranking |
| `normalized_counts.csv`, `dds.rds` | normalised counts, DESeq2 object |
| `fgsea_hallmark.csv`, `fgsea_go_bp.csv`, `fgsea_go_bp_collapsed.csv` | enrichment results |
| `hallmark_robustness.csv`, `hallmark_leading_edge_jaccard.csv` | robustness checks |
| `atf4_exploratory.csv`, `go_stress_sets.csv` | exploratory gene-set tests |
| `validation_summary.txt`, `de_comparison.csv`, `count_agreement_per_sample.csv` | validation |
| `sessionInfo.txt` | R session for each stage |

`results/` is not stored in git. Run the workflow to recreate it.

---

## Limitations

- **Two replicates per condition.** Dispersion is poorly estimated and fgsea's gene-label permutation p-values are optimistic. Enrichment results are hypothesis-generating.
- **Only 41 DE genes.** Over-representation analysis would not be meaningful, so rank-based fgsea is used.
- **No decoys in the Salmon index.** The decoy-aware build did not fit in 14 GB of RAM. Some multi-mapping or intronic reads may be assigned to transcripts.
- **Different pipeline from the paper.** Gene lists will not match the publication. Directional agreement and count correlation are the right reference points. The paper's cut-offs (FDR < 0.1, |log2FC| > 1, protein-coding only) were not applied.
- **Unused experimental arms.** Combination, ruxolitinib and dasatinib samples are not analysed.
- **Dose and exposure.** The venetoclax dose may differ between cell lines in the source study, and 72 h is long for an apoptosis-inducing drug, so part of the signal may reflect dying cells. Neither is checked here.
- **No batch or surrogate-variable correction.** Two replicates are too few to estimate extra factors safely.
- **Technical replicate question.** The two runs per sample are sequencing runs of one sample. I treated each sample as one biological replicate, using the authors' labels; the metadata do not show whether the replicates are independent cultures.
- **CI does not test the numbers.** It shows that the image builds and the workflow parses, not that the statistics reproduce.
- **Unused packages remain in the environment** (clusterProfiler, org.Hs.eg.db, dplyr, tidyr, aria2). They are left from exploration and no script uses them.

---

## Reproducibility checks

| Check | How | Status |
|---|---|---|
| Scripts 07 and 08 give the same numbers standalone and through Snakemake | compared output tables | passed |
| Numbers match the notebook | compared 41 DE genes, 11 Hallmark, 306 GO | passed |
| Collapsed GO count is stable | fixed seed, serial fgsea | 123 on repeated runs |
| Docker image tools and R packages load | run inside the container | passed |
| MSigDB works offline | `--network none`, `nrow > 5000` (7,333 Hallmark rows) | passed |
| Workflow dry run inside the container | `snakemake -n` as host user | "Nothing to be done" |
| CI on every push | GitHub Actions (build, versions, R packages, parse scripts, offline MSigDB, dry run) | passing |

The full pipeline was run in the native micromamba environment. Inside the container only the dry run was done.

---

## Repository layout

```
Snakefile                  workflow entry point
config/config.yaml         samples, reference, threads, test mode, GEO URL
workflow/scripts/          numbered shell and R scripts
  00-06                    sample sheet, reference, tx2gene, index, fetch, QC/trim, quantification
  plot_style.R             shared figure theme
  07_deseq2.R              DESeq2 and QC figures
  08_enrichment.R          fgsea (Hallmark, GO BP, ATF4)
  09_validate_vs_geo.R     comparison with the authors' counts
envs/
  environment.yml          short package list (see known gap above)
  environment.lock.yml     full resolved export (used by Docker)
metadata/                  ENA run table
Notebooks/                 exploratory R Markdown notebook
LaTeX/                     report sources, figures, tables
Dockerfile                 image built from the lock file
.dockerignore
.github/workflows/ci.yml   continuous integration
```

Raw FASTQ files, the reference, Salmon output and `results/` are excluded from version control. The Docker image also excludes `Notebooks/`, `LaTeX/`, `data/`, `resources/` and `logs/` through `.dockerignore`.

---

## Troubleshooting

- **`MissingRuleException` after `snakemake -np Snakefile`.** Snakemake treated the file name as a target. Use `snakemake -n`.
- **Docker: cannot connect to `dockerDesktopLinuxEngine`.** Docker Desktop is not running, or WSL integration is off. Start it and enable the integration.
- **`PermissionError` on `.snakemake` inside the container.** The container user does not own the mounted folder. Add `--user "$(id -u):$(id -g)"`.
- **`PermissionError` on the Snakemake cache in `HOME`.** That user ID has no home directory. Set `HOME` and the `XDG_*` variables to `/tmp/...` as in the Docker example.
- **GO collapsed term count changes between runs (124 vs 123).** Parallel fgsea is not deterministic. The script registers `SerialParam(RNGseed = 1)`; make sure that line is present.
- **msigdbr tries to download data and fails offline.** It fetches data on first use. The Docker build caches it. For native installs, run it once online.
- **`08_enrichment.R` or the Snakefile will not parse.** Check for stray characters or a lost closing parenthesis (`STATS_TARGETS`). `Rscript -e 'invisible(parse("workflow/scripts/08_enrichment.R"))'` finds R syntax errors quickly.
- **A script fails with a missing R package (for example `patchwork`).** The package is in `environment.lock.yml` but not in `environment.yml`. Create the environment from the lock file, or add the package to `environment.yml`.
- **Downloads hang or fail under WSL2 with eduVPN connected.** Disconnect the VPN for the fetch step and keep `--resources net=2`.
- **Authors' matrix does not read cleanly.** Its header has one field fewer than the data rows. The validation script handles this; do not edit the file.
- **GEO pages are unreachable from some environments** (CAPTCHA, robots rules). Download the matrix with `wget` using `geo_counts_url`.
- **Knitting the notebook triggers re-runs.** It overwrites files in `results/`. Treat the scripts as the source of truth.

---

## Planned work

- Add the missing R packages to `environment.yml`, remove its `prefix:` line, and rebuild a lean lock file from it.
- Add a short test dataset so CI can run a real, tiny end-to-end analysis.
- Compare a decoy-aware index against the current transcriptome-only one.
- Per-line and interaction models, and a check of the venetoclax dose per cell line.
- Tag a first release (`v1.0.0`) for a citable snapshot.

---

## Tools and references

Python 3.11, R 4.3.3, Snakemake 9.27.1, Salmon 1.10.3, fastp 0.23.4, FastQC 0.12.1, MultiQC 1.25.2, tximport 1.30.0, DESeq2 1.42.0, apeglm 1.24.0, fgsea 1.28.0, msigdbr 25.1.1. Exact versions are in `envs/environment.lock.yml`.

- Original dataset: GEO GSE161939 (BioProject PRJNA679952). Publication: Ding Y-Y, et al. Network analysis reveals synergistic genetic dependencies for rational combination therapy in Philadelphia chromosome-like acute lymphoblastic leukemia. *Clin Cancer Res* 27:5109 (2021), doi:10.1158/1078-0432.CCR-21-0553 (PMC8448976).
- Frankish A, et al. GENCODE 2021. *Nucleic Acids Research* 49:D916 (2021).
- Patro R, et al. Salmon provides fast and bias-aware quantification of transcript expression. *Nature Methods* 14:417 (2017).
- Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research* 4:1521 (2015).
- Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biology* 15:550 (2014).
- Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences (apeglm). *Bioinformatics* 35:2084 (2019).
- Korotkevich G, et al. Fast gene set enrichment analysis. *bioRxiv* (2021), doi:10.1101/060012.
- Liberzon A, et al. The Molecular Signatures Database Hallmark gene set collection. *Cell Systems* 1:417 (2015).
- Chen S, et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34:i884 (2018).
- Ewels P, et al. MultiQC: summarize analysis results for multiple tools and samples in a single report. *Bioinformatics* 32:3047 (2016).
- Mölder F, et al. Sustainable data analysis with Snakemake. *F1000Research* 10:33 (2021).
- Law CW, et al. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. *Genome Biology* 15:R29 (2014).

Licence: MIT (see `LICENSE`). This is an independent re-analysis and is not affiliated with the authors of the original study.
