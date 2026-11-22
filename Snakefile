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


rule all:
    input:
        expand(OUT + "/quant/{sample}/quant.sf", sample=RUNS_OF),
        TX2GENE,
        OUT + "/multiqc/multiqc_report.html",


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