#!/usr/bin/env python3
"""Tables, number macros and figure copies for the DESeq2 / fgsea results.
Reads results/DESeq2 and results/enrichment (produced by Notebooks/venetoclax_deseq2.Rmd);
writes into LaTeX/tables and LaTeX/figures. Usage: python3 LaTeX/scripts/make_de_tables.py"""
import csv, re, shutil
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

for name in ["pca_panels", "sample_distance", "volcano", "ma_plot", "pvalue_histogram", "dispersion"]:
    shutil.copy(D / "figures" / f"{name}.pdf", F / f"{name}.pdf")
for name in ["fgsea_hallmark", "fgsea_go_bp", "fgsea_atf4"]:
    shutil.copy(E / "figures" / f"{name}.pdf", F / f"{name}.pdf")
print(M)
