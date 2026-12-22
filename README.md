# Venetoclax-RNASeq

A reproducible RNA-seq pipeline that compares **venetoclax with DMSO** in three Ph-like acute lymphoblastic leukaemia (ALL) cell lines (MHH-cALL-4, MUTZ-5, TVA-1). It goes from public raw reads to differential expression and pathway enrichment, and it checks the result against the original authors' count matrix.

- **Data:** GEO [GSE161939](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE161939) / BioProject PRJNA679952. This repo uses 12 samples (3 cell lines × DMSO / venetoclax × 2 replicates; 24 sequencing runs).
- **Pipeline:** GENCODE v46 → Salmon → tximport → DESeq2 (`~ cell_line + treatment`) → fgsea → validation against the authors' GEO counts.
- **Workflow engine:** Snakemake. **Environment:** pinned micromamba environment, also packaged as a Docker image. **CI:** GitHub Actions.
- **Licence:** MIT.

This is a learning and portfolio project. The aim is a pipeline that someone else can re-run, and a record of what was done and what was left out. It does not aim to overturn the original paper.

---

## Study and design

The data come from Ding et al., *Clin Cancer Res* 2021 (PMC8448976), which tested venetoclax (BCL-2 inhibitor) with the kinase inhibitors ruxolitinib or dasatinib in Ph-like B-ALL. The question here is smaller: **what does venetoclax alone change at the RNA level after 72 h, and is it shared by the three lines?**

| Cell line | Background (from the paper) |
|---|---|
| MUTZ5, MHH-CALL4 | Ph-like, *CRLF2*-rearranged, JAK-pathway mutation |
| TVA-1 | *ABL1*-rearranged, derived from a patient-derived xenograft |

3 lines × 2 conditions × 2 replicates = 12 samples. Each sample was sequenced on two lanes (24 runs, NovaSeq, 2 × 150 bp, unstranded, Nextera adapters). Both lanes are quantified together, so DESeq2 sees 12 samples. "Replicates" follows the authors' labels; the metadata do not show whether they are independent cultures. The venetoclax dose may differ between lines in the source study, which is not checked here.

---

## Results at a glance

**Quality control and quantification** (all 12 samples, no outlier, none excluded)

| Item | Result |
|---|---|
| Read pairs (24 runs) | 454.6 M, 98.2 % passed fastp |
| Q30 / GC | 92.4–94.3 % / 50.4–51.6 % |
| Adapter after trimming (FastQC) | at most 0.007 % Nextera (raw: up to 30.3 %) |
| Library type | IU (unstranded) in all samples |
| Salmon mapping rate | 89.5–91.9 % |
| Assigned fragments per sample | 26.3–41.6 M |
| Transcript-level reproducibility (one sample, two runs) | up to 78 reads per isoform, 2.7 reads per gene, so analysis is at gene level |

**Differential expression and enrichment**


| Step | Result |
|---|---|
| Genes tested (≥10 counts in ≥2 samples) | 19,346 |
| Differentially expressed genes (padj < 0.05, no fold-change cut-off) | **41** (12 up, 29 down) |
| Genes set aside by independent filtering | 8,627 (mean count < 173) |
| Hallmark gene sets significant | 11 (all genes) / 11 (centred) / 4 (filtered): see robustness below |
| GO Biological Process terms significant | 306, collapsed to 123 |
| ATF4 target set (MSigDB `ATF4_Q2`) | not confirmed: NES ≈ −1.22, p ≈ 0.093, 0 of the 41 DE genes in the set |

**Robust enrichment core.** Four Hallmark sets stay significant under every ranking and filter variant I tried: *p53 pathway*, *hypoxia*, *UV response (up)* and *PI3K-AKT-mTOR signalling*. Treat the other significant Hallmark sets as suggestive only. The GO themes are broad and add little beyond Hallmark.

**Apoptosis genes.** The BCL-2-family genes are in `key_apoptosis_genes.csv`. Example: *BBC3* has p = 0.0157 but padj = 0.406, so it does not pass the multiple-testing threshold.

### Validation against the authors' counts

The authors deposited their own read-count matrix (STAR + featureCounts). I compared it with mine for the same 12 samples.

| Check | Result |
|---|---|
| Genes matched by Ensembl ID (version stripped) | 93.1 % (18,011 of 19,346) |
| Per-sample count agreement (Spearman) | 0.934 – 0.941 |
| Mean-count agreement (log10, Pearson) | 0.920 |
| Same DESeq2 model run on *their* counts | 73 genes at padj < 0.05 |
| Wald statistic agreement | Pearson 0.767, Spearman 0.748 |
| log2 fold-change agreement | Spearman 0.657 |
| Direction of change for my 39 DE genes found in their table | **all 39 agree**, 38 nominally significant in theirs |
| Genes DE in both pipelines | 24 |

**Reading this honestly.** The counts agree well, and the treatment effect replicates in direction. The two DE *lists* only partly overlap (24 genes). The paper's own call was made with limma-voom at FDR < 0.1 and |log2FC| > 1 on protein-coding genes. **I did not reproduce that exact call**, and I did not try to. With two replicates per condition, gene lists near the threshold are unstable. Different aligners, annotations and models will move genes across it.

---

## Repository layout

```
Snakefile                 workflow entry point (repo root)
config/config.yaml        samples, reference, threads, test mode, GEO counts URL
workflow/scripts/         shell and R scripts, numbered by stage
  00-06                   sample sheet, reference, tx2gene, Salmon index, FASTQ fetch, QC/trim, quantification
  plot_style.R            shared figure theme (sizes, fonts, palettes)
  07_deseq2.R             DESeq2 + QC figures
  08_enrichment.R         fgsea (Hallmark, GO BP, ATF4 check)
  09_validate_vs_geo.R    comparison with the authors' counts
envs/
  environment.yml         clean, pinned package list (edit this one)
  environment.lock.yml    full resolved export (what the Docker image installs)
metadata/                 ENA run table and sample sheet (12 samples, 24 runs)
Notebooks/                exploratory R Markdown notebook (not part of the workflow)
LaTeX/                    research-article sources (main.tex, sections/, scripts/)
Dockerfile, .dockerignore
.github/workflows/ci.yml  continuous integration
```

Not in the repo (gitignored or too large): raw FASTQ files, the reference, Salmon quantifications and `results/`. The workflow downloads or rebuilds all of them.

---

## How to run it

### Option A: native (micromamba)

```bash
micromamba create -n venetoclax-rnaseq -f envs/environment.yml
micromamba activate venetoclax-rnaseq

# quick smoke test on a small subset of reads (see config: test_pairs)
snakemake -c4 --resources net=2 --config test_mode=true

# full run
snakemake -c6 --resources net=2 --rerun-incomplete
```

- `snakemake -n` is a dry run. Do not pass `Snakefile` as a target; Snakemake reads it as a rule name and fails with `MissingRuleException`.
- `--resources net=2` limits concurrent downloads to two, to be polite to ENA.
- In test mode the statistics stages are skipped by default (the subset is too small to be meaningful). Switch them on with `--config test_mode=true test_stats=true`.
- Force one stage with `--forcerun <rule>`, for example `--forcerun enrichment`.

### Option B: Docker

```bash
docker build -t venetoclax-rnaseq .

# dry run against your working copy, as your own user ID
docker run --rm \
  --user "$(id -u):$(id -g)" \
  -e HOME=/tmp -e XDG_CACHE_HOME=/tmp/.cache \
  -e XDG_DATA_HOME=/tmp/.local/share -e XDG_CONFIG_HOME=/tmp/.config \
  -v "$PWD":/pipeline -w /pipeline \
  venetoclax-rnaseq snakemake -n --resources net=2
```

Replace `snakemake -n …` with the real command to run the pipeline. The `--user` and `-e` flags matter: without them the container user cannot write into your mounted folder (see *Problems we hit*). On Windows, run Docker through WSL2 with Docker Desktop's WSL integration enabled.

The image is built from `envs/environment.lock.yml`, so package versions are fixed. The MSigDB gene-set data are downloaded **at build time** and cached in the image, so enrichment runs offline.

---

## Report

`LaTeX/` holds the article. Tables, numbers and figures are generated from `results/` by `LaTeX/scripts/make_tables.py` and `make_de_tables.py`. Build with `make -C LaTeX` (needs `pdflatex`, `bibtex`, `latexmk`). Open to-do items appear as yellow boxes in the PDF. `LaTeX/PROJECT_CONTEXT.md` is the fact sheet for the text.

---

## What was done

1. **Data and metadata.** Built the ENA run table and sample sheet for 12 samples (24 runs). FASTQ files are fetched by script with `curl`/`wget`.
2. **Reference.** GENCODE release 46 transcriptome, **no genomic decoys**. 889 duplicate transcript sequences were removed before indexing.
3. **Quantification.** Salmon 1.10.3 on fastp-trimmed reads; FastQC and MultiQC for read quality.
4. **Differential expression.** tximport → DESeq2 with `~ cell_line + treatment` (the cell line is a blocking factor). tximport length offsets enter as `normalizationFactors`. Genes need ≥10 counts in ≥2 samples. Significance is padj < 0.05 with **no fold-change threshold**.
5. **Shrinkage and transforms.** apeglm shrunken fold changes are used for plotting and ranking displays only. The variance-stabilising transform (`blind = TRUE`) is used for PCA and heatmaps only, never for testing.
6. **Enrichment.** fgsea on the *unshrunken* Wald statistic (19,267 genes, one value per symbol): Hallmark, GO Biological Process (with `collapsePathways`), and an exploratory ATF4 target-set test. Hallmark robustness is checked under alternative filters and with leading-edge overlap (Jaccard).
7. **Validation.** Compared counts and DE results with the authors' GEO matrix (see above).
8. **Figures.** One shared theme: 89 mm / 183 mm widths, Arial, 5–8 pt text, vector PDF (`cairo_pdf`) plus 300 dpi PNG, Okabe-Ito colours.
9. **Reproducibility.** Pinned environment, Docker image, `sessionInfo.txt` written by each R stage, GitHub Actions CI.

---

## What was deliberately left out

- **Genomic decoys in the Salmon index.** The index is transcriptome-only (`index_mode: nodecoy`). Decoys can reduce spurious assignments, but they need the full genome and more memory. This is a known limitation.
- **A fold-change threshold in the DE call.** The call is padj < 0.05 only. A display cut-off of |log2FC| > 0.3 (`lfc_cut`) is used **for figures only**.
- **The paper's DE method and cut-offs.** I did not run STAR/featureCounts or limma-voom, and I did not apply FDR < 0.1, |log2FC| > 1 or a protein-coding-only filter.
- **The other arms of the original experiment.** Combination, ruxolitinib and dasatinib arms are in the authors' matrix (24 samples) but are not analysed here. Only the venetoclax and DMSO samples are used.
- **Batch correction / surrogate variables.** With 2 replicates per condition, there is not enough information to estimate extra factors safely.
- **clusterProfiler, org.Hs.eg.db, dplyr, tidyr.** They were used while exploring, then replaced by fgsea + msigdbr. They remain in the lock file only because I chose not to re-solve it, and no pipeline script uses them.
- **aria2.** Dropped from the environment once I confirmed no script used it.
- **The full pipeline in CI.** CI builds the image and runs only cheap checks (see below). It does not download reads or run Salmon.
- **Notebooks, LaTeX, data and results in the Docker image.** They are excluded through `.dockerignore`.
- **Large files in git.** Raw data, the reference, quantifications and `results/` are not versioned.

---

## Problems we hit, and how they were solved

| Problem | Cause | Fix |
|---|---|---|
| `MissingRuleException` on `snakemake -np Snakefile` | The file name was parsed as a target | Use `snakemake -n` |
| Number of significant collapsed GO terms changed between runs (124 vs 123) | Parallel fgsea is not deterministic | `BiocParallel::register(SerialParam(RNGseed = 1))` in `08_enrichment.R`, so the count is stable at 123 |
| Snakemake would not parse | A closing `)` was lost on the `STATS_TARGETS` list | Restored the parenthesis |
| `08_enrichment.R` failed to parse | A stray character after the `source(...)` line | Removed it, and added a parse check |
| Environment export was not clean | micromamba's `--from-history` was ignored and a full export came out | Split into a hand-written `environment.yml` and a full `environment.lock.yml` |
| Scripts needed packages the clean file lacked | `patchwork`, `gtable`, `scales`, `RColorBrewer`, `data.table`, `BiocParallel` had only been present as dependencies of packages that were later removed | Added them explicitly |
| Docker CLI could not connect (`dockerDesktopLinuxEngine` pipe) | Docker Desktop was not running or WSL integration was off | Start Docker Desktop and enable WSL integration |
| `PermissionError` in `/pipeline/.snakemake` inside the container | The container user (`mambauser`) is not the owner of the mounted folder | Run with `--user "$(id -u):$(id -g)"` |
| `PermissionError` on the Snakemake cache in `HOME` | That user ID has no home directory | Set `HOME` and the `XDG_*` folders to `/tmp` |
| MSigDB data download failed offline | `msigdbr` fetches data on first use | The Docker build triggers the download once and caches it; CI checks the data offline (more than 5,000 rows) |
| GEO pages and the FTP listing were not reachable from the sandbox used for development | CAPTCHA and robots restrictions | Downloaded the matrix locally with `wget` |
| The authors' matrix would not read cleanly | The header has one field fewer than the data rows (the row-name column has no header) | The validation script handles the shift explicitly |
| Gene IDs would not match | Their IDs are versioned and from an older annotation; some are `_PAR_Y` duplicates | Strip versions and drop `_PAR_Y` genes; 93.1 % still match |
| Notebook and scripts disagreed | The notebook writes to the same `results/` files and makes Snakemake re-run later stages | The scripts and Snakemake are the source of truth. Re-knit the notebook only for exploration |
| Downloads from ENA were unreliable on WSL2 while eduVPN was connected | VPN routing/DNS inside WSL2 | Disconnect the VPN for the fetch step; downloads are capped at 2 at a time (`net=2`) |

---

## Limitations and cautions

- **Two replicates per condition.** Dispersion estimates are noisy and gene-label permutation p-values in fgsea are optimistic. Read enrichment results as hypothesis-generating.
- **Only 41 DE genes.** Over-representation analysis is not meaningful at this size, which is why the pipeline uses rank-based fgsea.
- **Transcriptome-only index (no decoys).** Some multi-mapping or intronic reads may be assigned to transcripts.
- **Different pipeline from the paper.** Gene lists will not match the publication. Directional agreement and count correlation are the right reference points.
- **MultiQC shows only the trimmed FastQC results.** Raw and trimmed files share sample names, so the raw reports are overwritten. Adapter checks read the FastQC files directly.
- **`envs/environment.yml` has an absolute `prefix:` line** left from the export; it can be deleted.
- **No FASTQ-level reproducibility test in CI.** CI shows that the environment builds and the workflow parses. It does not prove the numbers. The numbers were checked by running the pipeline locally (and in the container for the dry run).

---

## Continuous integration

On every push to `main` and on pull requests (documentation-only changes are ignored), GitHub Actions:

1. builds the Docker image (with layer caching),
2. prints the tool versions,
3. loads every R package,
4. parses every R script,
5. checks that the MSigDB data work **offline** (`--network none`),
6. runs `snakemake -n` (dry run).

---

## Software versions

Python 3.11, R 4.3.3, Snakemake 9.27.1, Salmon 1.10.3, fastp 0.23.4, FastQC 0.12.1, MultiQC 1.25.2, DESeq2 1.42.0, tximport 1.30.0, apeglm 1.24.0, fgsea 1.28.0, msigdbr 25.1.1. The authoritative list is `envs/environment.yml`; the exact resolved set is `envs/environment.lock.yml`.

---

## Data source and credit

Raw data and the authors' count matrix come from GEO GSE161939 (BioProject PRJNA679952). Please cite the original publication when using the data: Ding *et al.*, Network analysis reveals synergistic genetic dependencies for rational combination therapy in Philadelphia chromosome-like acute lymphoblastic leukemia, *Clin Cancer Res* 27(18):5109–5122, 2021, doi:10.1158/1078-0432.CCR-21-0553. This repository is an independent re-analysis and is not affiliated with the authors.

## Licence

MIT. See `LICENSE`.