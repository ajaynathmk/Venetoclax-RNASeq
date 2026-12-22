#!/usr/bin/env python3
"""Tables, number macros and figure copies for the DESeq2 / fgsea results.
Reads results/DESeq2, results/enrichment, results/validation (workflow/scripts/07-09),
the FastQC zips (adapter content);
writes into LaTeX/tables and LaTeX/figures. Usage: python3 LaTeX/scripts/make_de_tables.py"""
import csv, re, shutil, statistics as st, zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
T = ROOT / "LaTeX" / "tables"; F = ROOT / "LaTeX" / "figures"
T.mkdir(exist_ok=True); F.mkdir(exist_ok=True)
D = ROOT / "results/DESeq2"; E = ROOT / "results/enrichment"

def num(x):
    return None if x in ("NA", "") else float(x)
def th(n): return f"{n:,}".replace(",", "{,}")
def sci(x):
    if x >= 0.01: return f"{x:.3f}"
    m, e = f"{x:.1e}".split("e"); return f"${m}\\times10^{{{int(e)}}}$"
def sg(v, f):
    t = format(v, f); return t.replace('-', '$-$')
def esc(s): return s.replace("_", "\\_")

def tab(spec, header, rows):
    return ("\\begin{tabular}{" + spec + "}\n\\toprule\n" + header + " \\\\\n\\midrule\n"
            + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")

def nice(x):
    x = x.lower().replace("_", " "); x = x[0].upper() + x[1:]
    for a, b in [("uv ", "UV "), ("pi3k akt mtor", "PI3K-AKT-mTOR"), ("mtorc1", "mTORC1"), ("g2m", "G2M"),
                 ("myc ", "MYC "), ("il6 jak stat3", "IL6-JAK-STAT3")]:
        x = re.sub(a, b, x, flags=re.I)
    return re.sub(r"^P53", "p53", x)

res = list(csv.DictReader(open(D / "deseq2_venetoclax_vs_DMSO.csv")))
tested = [r for r in res if num(r["padj"]) is not None]
sig = sorted([r for r in tested if num(r["padj"]) < 0.05], key=lambda r: num(r["padj"]))
up = sum(num(r["log2FoldChange"]) > 0 for r in sig)
sig_lfc = sum(abs(num(r["log2FoldChange"])) > 0.3 for r in sig)

# top genes
rows = [f"\\textit{{{esc(r['gene_name'])}}} & {num(r['baseMean']):.0f} & {sg(num(r['log2FoldChange']), '+.2f')} & {sci(num(r['padj']))} \\\\"
        for r in sig[:15]]
(T / "de_top_table.tex").write_text(tab("@{}lrrr@{}", "Gene & Mean count & Shrunken log$_2$FC & Adj.\\ $p$", rows))

# BCL-2 family genes
key = "BCL2 MCL1 BCL2L1 BCL2L11 BAX BAK1 BBC3 PMAIP1".split()
by = {r["gene_name"]: r for r in res}
rows = []
for g in key:
    r = by[g]
    rows.append(f"\\textit{{{g}}} & {num(r['baseMean']):.0f} & {sg(num(r['log2FoldChange']), '+.3f')} & {num(r['pvalue']):.3f} & {num(r['padj']):.2f} \\\\")
(T / "de_key_table.tex").write_text(tab("@{}lrrrr@{}", "Gene & Mean count & Shrunken log$_2$FC & Raw $p$ & Adj.\\ $p$", rows))

# Hallmark and GO
hm = list(csv.DictReader(open(E / "fgsea_hallmark.csv")))
hs = [r for r in hm if float(r["padj"]) < 0.05]
rows = [f"{nice(r['pathway'].replace('HALLMARK_', ''))} & {r['size']} & {sg(float(r['NES']), '+.2f')} & {sci(float(r['padj']))} \\\\" for r in hs]
(T / "hallmark_table.tex").write_text(tab("@{}lrrr@{}", "Gene set & Genes & NES & Adj.\\ $p$", rows))

go = list(csv.DictReader(open(E / "fgsea_go_bp.csv")))
go_sig = [r for r in go if float(r["padj"]) < 0.05]
col = list(csv.DictReader(open(E / "fgsea_go_bp_collapsed.csv")))
rows = [f"{nice(r['pathway'].replace('GOBP_', ''))} & {r['size']} & {sg(float(r['NES']), '+.2f')} & {sci(float(r['padj']))} \\\\" for r in col[:12]]
(T / "go_table.tex").write_text(tab("@{}lrrr@{}", "GO biological process & Genes & NES & Adj.\\ $p$", rows))

ranked = sum(1 for _ in open(E / "ranked_genes_wald_stat.csv")) - 1
M = dict(deGenes=th(len(res)), deTested=th(len(tested)), deSig=len(sig), deUp=up, deDown=len(sig) - up,
         deSigLfc=sig_lfc, nRanked=th(ranked), hmTested=len(hm), hmSig=len(hs),
         goTested=th(len(go)), goSig=len(go_sig), goDown=sum(float(r["NES"]) < 0 for r in go_sig),
         goCollapsed=len(col))
(T / "de_numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))

# --- Hallmark robustness, leading-edge overlap, ranking shift ---
rb = list(csv.DictReader(open(E / "hallmark_robustness.csv")))
nsig = {k: sum(float(r["padj_" + k]) < 0.05 for r in rb) for k in ("all", "centred", "filtered")}
rows = []
for r in [r for r in rb if float(r["padj_all"]) < 0.05]:
    cells = " & ".join(f"{sg(float(r['NES_'+k]), '+.2f')} & {sci(float(r['padj_'+k]))}" for k in ("all", "centred", "filtered"))
    rows.append(f"{nice(r['pathway'].replace('HALLMARK_', ''))} & {cells} \\\\")
head = (" & \\multicolumn{2}{c}{All genes} & \\multicolumn{2}{c}{Median-centred} & \\multicolumn{2}{c}{Tested genes only} \\\\\n"
        "Gene set & NES & Adj.\\ $p$ & NES & Adj.\\ $p$ & NES & Adj.\\ $p$")
(T / "robust_table.tex").write_text(tab("@{}p{4.2cm}rrrrrr@{}", head, rows))

jac = list(csv.reader(open(E / "hallmark_leading_edge_jaccard.csv")))
pairs = sorted([(float(jac[i][j]), jac[i][0], jac[0][j]) for i in range(1, len(jac)) for j in range(1, len(jac[i])) if j > i], reverse=True)
ranks = {r["gene_name"]: float(r["stat"]) for r in csv.DictReader(open(E / "ranked_genes_wald_stat.csv"))}
tnames = {r["gene_name"] for r in tested}
rt = [v for g, v in ranks.items() if g in tnames]
stress = {r["pathway"]: r for r in csv.DictReader(open(E / "go_stress_sets.csv"))}
er, isr = stress["GOBP_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS"], stress["GOBP_INTEGRATED_STRESS_RESPONSE_SIGNALING"]
M.update(hmCentred=nsig["centred"], hmFiltered=nsig["filtered"], jacMax=f"{pairs[0][0]:.2f}", jacSecond=f"{pairs[1][0]:.2f}",
         medAll=sg(st.median(ranks.values()), ".2f"), medTested=sg(st.median(rt), ".2f"),
         negTested=f"{100*sum(v < 0 for v in rt)/len(rt):.1f}",
         erNES=sg(float(er["NES"]), ".2f"), erP=sci(float(er["padj"])), isrNES=sg(float(isr["NES"]), ".2f"), isrP=sci(float(isr["padj"])))

# --- validation against the authors' counts ---
V = ROOT / "results/validation"
txt = (V / "validation_summary.txt").read_text()
def grab(pat): return re.search(pat, txt).groups()
common, pct = grab(r"in common \(version-stripped IDs\): (\d+) \(([\d.]+)% of ours")
rmean, = grab(r"Mean-count correlation.*Pearson r = ([\d.]+)")
s1, s2, smed, p1, p2 = grab(r"Spearman ([\d.]+)-([\d.]+) \(median ([\d.]+)\); Pearson on log2\(count\+1\) ([\d.]+)-([\d.]+)")
gtest, gsig = grab(r"on their counts: (\d+) genes tested after filtering; (\d+) with")
ncmp, = grab(r"statistic available in both\): (\d+)")
wr, wrho = grab(r"Wald statistic: Pearson r = ([\d.]+), Spearman rho = ([\d.]+)")
lrho, = grab(r"log2 fold change: Spearman rho = ([\d.]+)")
ourde, same, nom = grab(r"in the comparison: (\d+); same direction with their counts: (\d+)%; nominal p < 0.05 with their counts: (\d+)")
both, _, theirs = grab(r"DE in both pipelines \(padj < 0.05\): (\d+) \(ours (\d+), theirs (\d+)\)")
M.update(vCommon=th(int(common)), vCommonPct=pct, vR=rmean, vSpMin=s1, vSpMax=s2, vSpMed=smed, vPeMin=p1, vPeMax=p2,
         vGTested=th(int(gtest)), vGSig=gsig, vCompared=th(int(ncmp)), vWaldR=wr, vWaldRho=wrho, vLfcRho=lrho,
         vOurDE=ourde, vSame=same, vNominal=nom, vBoth=both, vTheirs=theirs)

# --- adapter content, read directly from the FastQC zips ---
def adapter_max(folder):
    mx = 0.0
    for z in (ROOT / "results" / folder).glob("*.zip"):
        Z = zipfile.ZipFile(z)
        t = Z.read(next(n for n in Z.namelist() if n.endswith("fastqc_data.txt"))).decode()
        blk = t.split(">>Adapter Content")[1].split(">>END_MODULE")[0].strip().split("\n")
        col = blk[1].split("\t").index("Nextera Transposase Sequence")
        mx = max([mx] + [float(l.split("\t")[col]) for l in blk[2:]])
    return mx
M.update(nexRaw=f"{adapter_max('fastqc_raw'):.1f}", nexTrim=f"{adapter_max('fastqc_trimmed'):.3f}")
(T / "de_numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))

for name in ["count_correlation", "wald_agreement"]:
    shutil.copy(V / "figures" / f"{name}.pdf", F / f"{name}.pdf")
for name in ["pca_panels", "sample_distance", "volcano", "ma_plot", "pvalue_histogram", "dispersion"]:
    shutil.copy(D / "figures" / f"{name}.pdf", F / f"{name}.pdf")
for name in ["fgsea_hallmark", "fgsea_go_bp", "fgsea_atf4"]:
    shutil.copy(E / "figures" / f"{name}.pdf", F / f"{name}.pdf")
print(M)
