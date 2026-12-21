"""
Venetoclax response RNA-seq pipeline (GSE161939, Ph-like ALL cell lines).

FASTQ (ENA) -> fastp/FastQC -> Salmon -> MultiQC
                                      \-> tximport/DESeq2 -> fgsea

Full run:   snakemake -c6 --resources net=2 --rerun-incomplete
Test run:   snakemake -c6 --resources net=2 --config test_mode=true
            (first `test_pairs` read pairs only, separate output folders; the
             statistics are skipped unless you add test_stats=true, because a
             subsampled dataset gives meaningless DESeq2 results)
"""

import pandas as pd

configfile: "config/config.yaml"

# --- sample sheet: one row per run; a sample has two runs (lanes) ---
SAMPLES = pd.read_csv(config["samples"])
RUNS_OF = SAMPLES.groupby("sample")["run"].apply(list).to_dict()
ALL_RUNS = SAMPLES["run"].tolist()

# --- test mode: first N read pairs only, separate output folders ---
TEST = config["test_mode"]
RAW = "data/raw_test" if TEST else "data/raw"
OUT = "results_test/workflow" if TEST else "results"
NPAIRS = config["test_pairs"] if TEST else ""

# --- reference files ---
REF = config["reference_dir"]
REL = config["gencode_release"]
GTF = f"{REF}/gencode.v{REL}.annotation.gtf.gz"
TXFA = f"{REF}/gencode.v{REL}.transcripts.fa.gz"
GENOME = f"{REF}/GRCh38.primary_assembly.genome.fa.gz"
TX2GENE = f"{REF}/tx2gene.tsv"
INDEX = f"{REF}/salmon_index_{config['index_mode']}"

# --- statistics outputs ---
DESEQ = OUT + "/DESeq2"
ENRICH = OUT + "/enrichment"
VALID = OUT + "/validation"
GEO_COUNTS = "resources/GSE161939_24Sample_NovaSeq_readcount_matrix.tsv.gz"
RUN_STATS = (not TEST) or bool(config.get("test_stats", False))

DESEQ_FIGS = expand(
    DESEQ + "/figures/{fig}.{ext}",
    fig=["pca_panels", "sample_distance", "pvalue_histogram",
         "dispersion", "ma_plot", "volcano"],
    ext=["pdf", "png"],
)
ENRICH_FIGS = expand(
    ENRICH + "/figures/{fig}.{ext}",
    fig=["fgsea_hallmark", "fgsea_go_bp", "fgsea_atf4"],
    ext=["pdf", "png"],
)
VALID_FIGS = expand(
    VALID + "/figures/{fig}.{ext}",
    fig=["count_correlation", "wald_agreement"],
    ext=["pdf", "png"],
)
STATS_TARGETS = (
    [DESEQ + "/deseq2_venetoclax_vs_DMSO.csv",
     ENRICH + "/fgsea_hallmark.csv",
     VALID + "/validation_summary.txt"]
    if RUN_STATS else []
)

rule all:
    input:
        expand(OUT + "/quant/{sample}/quant.sf", sample=RUNS_OF),
        TX2GENE,
        OUT + "/multiqc/multiqc_report.html",
        STATS_TARGETS,


# ---------------------------------------------------------------------------
# Reference
# ---------------------------------------------------------------------------
rule download_reference:
    output:
        GTF,
        TXFA,
        GENOME,
    params:
        release = REL,
        outdir = REF,
    shell:
        "bash workflow/scripts/01_download_reference.sh {params.release} {params.outdir}"


rule make_tx2gene:
    input:
        GTF,
    output:
        TX2GENE,
    shell:
        "bash workflow/scripts/02_make_tx2gene.sh {input} {output}"


rule salmon_index:
    input:
        TXFA,
        GENOME,
    output:
        INDEX + "/.complete",
    params:
        refdir = REF,
        mode = config["index_mode"],
    threads: config["threads"]
    shell:
        "bash workflow/scripts/03_salmon_index.sh {params.refdir} {params.mode} {threads}"


# ---------------------------------------------------------------------------
# Reads: download, trim, QC
# ---------------------------------------------------------------------------
rule fetch_fastq:
    output:
        r1 = temp(RAW + "/{run}_1.fastq.gz"),
        r2 = temp(RAW + "/{run}_2.fastq.gz"),
    params:
        outdir = RAW,
        npairs = NPAIRS,
    resources:
        net = 1
    shell:
        'bash workflow/scripts/04_fetch_fastq.sh {wildcards.run} {params.outdir} "{params.npairs}"'


rule qc_trim:
    input:
        r1 = RAW + "/{run}_1.fastq.gz",
        r2 = RAW + "/{run}_2.fastq.gz",
    output:
        t1 = temp(OUT + "/trimmed/{run}_1.trim.fastq.gz"),
        t2 = temp(OUT + "/trimmed/{run}_2.trim.fastq.gz"),
        json = OUT + "/fastp/{run}.fastp.json",
        html = OUT + "/fastp/{run}.fastp.html",
        raw1 = OUT + "/fastqc_raw/{run}_1_fastqc.zip",
        raw2 = OUT + "/fastqc_raw/{run}_2_fastqc.zip",
        trim1 = OUT + "/fastqc_trimmed/{run}_1.trim_fastqc.zip",
        trim2 = OUT + "/fastqc_trimmed/{run}_2.trim_fastqc.zip",
    params:
        fqdir = RAW,
        out = OUT,
    threads: config["threads"]
    shell:
        "bash workflow/scripts/05_qc_trim.sh {wildcards.run} {params.fqdir} {params.out} {threads}"


# ---------------------------------------------------------------------------
# Quantification and QC report
# ---------------------------------------------------------------------------
def trimmed_reads(wildcards):
    # both lanes (runs) of the sample, both mates
    return expand(OUT + "/trimmed/{run}_{mate}.trim.fastq.gz",
                  run=RUNS_OF[wildcards.sample], mate=[1, 2])


rule salmon_quant:
    input:
        reads = trimmed_reads,
        index = INDEX + "/.complete",
    output:
        OUT + "/quant/{sample}/quant.sf",
    params:
        runs = lambda wc: ",".join(RUNS_OF[wc.sample]),
        index = INDEX,
        trimdir = OUT + "/trimmed",
        outdir = OUT + "/quant",
    threads: config["threads"]
    shell:
        "bash workflow/scripts/06_salmon_quant.sh {wildcards.sample} {params.runs} "
        "{params.index} {params.trimdir} {params.outdir} {threads}"


rule multiqc:
    input:
        expand(OUT + "/fastqc_raw/{run}_{mate}_fastqc.zip", run=ALL_RUNS, mate=[1, 2]),
        expand(OUT + "/fastqc_trimmed/{run}_{mate}.trim_fastqc.zip", run=ALL_RUNS, mate=[1, 2]),
        expand(OUT + "/fastp/{run}.fastp.json", run=ALL_RUNS),
        expand(OUT + "/quant/{sample}/quant.sf", sample=RUNS_OF),
    output:
        OUT + "/multiqc/multiqc_report.html",
    params:
        scan = OUT,
        outdir = OUT + "/multiqc",
    shell:
        "multiqc {params.scan} -o {params.outdir} -n multiqc_report.html -f"


# ---------------------------------------------------------------------------
# Statistics: tximport + DESeq2, then fgsea
# ---------------------------------------------------------------------------
rule deseq2:
    input:
        quants = expand(OUT + "/quant/{sample}/quant.sf", sample=RUNS_OF),
        samples = config["samples"],
        tx2gene = TX2GENE,
        style = "workflow/scripts/plot_style.R",
    output:
        table = DESEQ + "/deseq2_venetoclax_vs_DMSO.csv",
        sig = DESEQ + "/deseq2_venetoclax_vs_DMSO_sig.csv",
        wald = DESEQ + "/deseq2_unshrunken_wald.csv",
        norm = DESEQ + "/normalized_counts.csv",
        dds = DESEQ + "/dds.rds",
        key = DESEQ + "/key_apoptosis_genes.csv",
        info = DESEQ + "/sessionInfo.txt",
        figs = DESEQ_FIGS,
    params:
        quantdir = OUT + "/quant",
        outdir = DESEQ,
    log:
        OUT + "/logs/deseq2.log",
    shell:
        "Rscript workflow/scripts/07_deseq2.R {input.samples} {params.quantdir} "
        "{input.tx2gene} {params.outdir} &> {log}"


rule enrichment:
    input:
        wald = DESEQ + "/deseq2_unshrunken_wald.csv",
        style = "workflow/scripts/plot_style.R",
    output:
        ranks = ENRICH + "/ranked_genes_wald_stat.csv",
        hallmark = ENRICH + "/fgsea_hallmark.csv",
        go = ENRICH + "/fgsea_go_bp.csv",
        go_collapsed = ENRICH + "/fgsea_go_bp_collapsed.csv",
        robust = ENRICH + "/hallmark_robustness.csv",
        atf4 = ENRICH + "/atf4_exploratory.csv",
        stress = ENRICH + "/go_stress_sets.csv",
        info = ENRICH + "/sessionInfo.txt",
        figs = ENRICH_FIGS,
    params:
        outdir = ENRICH,
    resources:
        net = 1          # msigdbr downloads MSigDB on first use (~33 MB)
    log:
        OUT + "/logs/enrichment.log",
    shell:
        "Rscript workflow/scripts/08_enrichment.R {input.wald} {params.outdir} &> {log}"


rule download_geo_counts:
    output:
        GEO_COUNTS,
    params:
        url = config["geo_counts_url"],
    resources:
        net = 1
    shell:
        "wget -nv -O {output} {params.url}"
 
 
rule validate_vs_geo:
    input:
        dds = DESEQ + "/dds.rds",
        wald = DESEQ + "/deseq2_unshrunken_wald.csv",
        geo = GEO_COUNTS,
        style = "workflow/scripts/plot_style.R",
    output:
        summary = VALID + "/validation_summary.txt",
        per_sample = VALID + "/count_agreement_per_sample.csv",
        comparison = VALID + "/de_comparison.csv",
        info = VALID + "/sessionInfo.txt",
        figs = VALID_FIGS,
    params:
        outdir = VALID,
    log:
        OUT + "/logs/validate_vs_geo.log",
    shell:
        "Rscript workflow/scripts/09_validate_vs_geo.R {input.dds} {input.wald} "
        "{input.geo} {params.outdir} &> {log}"
 
