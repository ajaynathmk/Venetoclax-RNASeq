#!/usr/bin/env python3
"""Generate LaTeX tables and number macros from the repository outputs.
Reads only (config/, results/, resources/); writes into LaTeX/tables/.
Usage: python3 LaTeX/scripts/make_tables.py"""
import csv, json, statistics as st
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "LaTeX" / "tables"
OUT.mkdir(exist_ok=True)
def tab(spec, header, rows):
    return ("\\begin{tabular}{" + spec + "}\n\\toprule\n" + header + " \\\\\n\\midrule\n"
            + "\n".join(rows) + "\n\\bottomrule\n\\end{tabular}\n")

LINE = {"MHHCALL4": "MHH-CALL4", "MUTZ5": "MUTZ5", "TVA1": "TVA-1"}

sheet = list(csv.DictReader(open(ROOT / "config/samples.csv")))
by = {}
for r in sheet:
    by.setdefault(r["sample"], []).append(r)

samples, runs = [], []
for s, rs in by.items():
    raw = passed = 0
    ad = []
    for r in rs:
        j = json.load(open(ROOT / f"results/fastp/{r['run']}.fastp.json"))
        b, a = j["summary"]["before_filtering"], j["summary"]["after_filtering"]
        raw += b["total_reads"] // 2
        passed += a["total_reads"] // 2
        pa = 100 * j["adapter_cutting"].get("adapter_trimmed_reads", 0) / b["total_reads"]
        ad.append(pa)
        runs.append(dict(run=r["run"], pass_frac=a["total_reads"] / b["total_reads"],
                         q30=100 * a["q30_rate"], gc=100 * a["gc_content"],
                         meanlen=(a["read1_mean_length"] + a["read2_mean_length"]) / 2, adapter=pa))
    meta = json.load(open(ROOT / f"results/quant/{s}/aux_info/meta_info.json"))
    lib = json.load(open(ROOT / f"results/quant/{s}/lib_format_counts.json"))
    samples.append(dict(name=s, line=rs[0]["cell_line"], trt=rs[0]["treatment"], rep=rs[0]["replicate"],
                        raw=raw, passed=passed, mapped=meta["num_mapped"], rate=meta["percent_mapped"],
                        adapter=sum(ad) / len(ad), lib=lib["expected_format"], cfr=lib["compatible_fragment_ratio"]))

# --- per-sample QC table (rows only) ---
rows = []
for x in samples:
    rows.append(f"{LINE[x['line']]} & {x['trt']} & {x['rep']} & {x['raw']/1e6:.1f} & {x['passed']/1e6:.1f} & "
                f"{x['mapped']/1e6:.1f} & {x['rate']:.2f} & {x['adapter']:.1f} \\\\")
(OUT / "qc_table.tex").write_text(tab("@{}llcrrrrr@{}", "Cell line & Condition & Rep. & Raw pairs & Filtered pairs & Mapped & Rate (\\%) & Adapter (\\%)", rows))

# --- run-to-sample table ---
rows = [f"{LINE[v[0]['cell_line']]} & {v[0]['treatment']} & {v[0]['replicate']} & {v[0]['run']} & {v[1]['run']} \\\\"
        for v in by.values()]
(OUT / "runs_table.tex").write_text(tab("@{}llcll@{}", "Cell line & Condition & Rep. & Run (lane 1) & Run (lane 2)", rows))

# --- figure: assigned fragments per sample (full pgfplots axis) ---
names = ",".join(x["name"].replace("_", "-") for x in samples)
coords = " ".join(f"({x['name'].replace('_','-')},{x['mapped']/1e6:.1f})" for x in samples)
(OUT / "depth_plot.tex").write_text(
    "\\begin{tikzpicture}\n\\begin{axis}[width=0.95\\linewidth,height=6.2cm,ybar,bar width=7pt,\n"
    "  ylabel={Assigned fragments (millions)},\n  symbolic x coords={" + names + "},\n"
    "  xtick=data,x tick label style={rotate=45,anchor=east,font=\\scriptsize},\n"
    "  ymin=0,ymax=50,enlarge x limits=0.06,ymajorgrids,grid style={gray!25},\n"
    "  nodes near coords,every node near coord/.append style={font=\\tiny,rotate=90,anchor=west},\n"
    "  nodes near coords align={vertical},point meta=y]\n"
    "\\addplot[fill=blue!45,draw=blue!60!black] coordinates {" + coords + "};\n"
    "\\end{axis}\n\\end{tikzpicture}\n")

# --- biotype table from tx2gene ---
tx = ROOT / "resources/gencode_v46/tx2gene.tsv"
if tx.exists():
    n = 0; genes = set(); types = Counter()
    for i, l in enumerate(open(tx)):
        if i == 0: continue
        t, g, nm, ty = l.rstrip("\n").split("\t")
        n += 1; genes.add(g); types[ty] += 1
    rows = [f"{ty.replace('_', chr(92)+'_')} & {c:,} & {100*c/n:.1f} \\\\".replace(",", "{,}") for ty, c in types.most_common(8)]
    (OUT / "biotype_table.tex").write_text(tab("@{}lrr@{}", "Gene type & Transcripts & Share (\\%)", rows))
    ntx, ngene = n, len(genes)
else:
    ntx = ngene = None

# --- number macros ---
fl = []
try:
    fl = [float(l.split("\t")[8]) for l in open(ROOT / "results/multiqc/multiqc_report_data/multiqc_salmon.txt").read().splitlines()[1:]]
except Exception:
    pass
def f(x, d=1): return f"{x:.{d}f}"
M = {
 "nSamples": len(samples), "nRuns": len(runs),
 "pairsRaw": f(sum(x['raw'] for x in samples)/1e6), "pairsPass": f(sum(x['passed'] for x in samples)/1e6),
 "passPct": f(100*sum(x['passed'] for x in samples)/sum(x['raw'] for x in samples)),
 "mappedTotal": f(sum(x['mapped'] for x in samples)/1e6),
 "mapMin": f(min(x['rate'] for x in samples)), "mapMax": f(max(x['rate'] for x in samples)),
 "mapMean": f(st.mean(x['rate'] for x in samples)),
 "fragMin": f(min(x['mapped'] for x in samples)/1e6), "fragMax": f(max(x['mapped'] for x in samples)/1e6),
 "fragFold": f(max(x['mapped'] for x in samples)/min(x['mapped'] for x in samples)),
 "qThirtyMin": f(min(r['q30'] for r in runs)), "qThirtyMax": f(max(r['q30'] for r in runs)),
 "gcMin": f(min(r['gc'] for r in runs)), "gcMax": f(max(r['gc'] for r in runs)),
 "runPassMin": f(100*min(r['pass_frac'] for r in runs)), "runPassMax": f(100*max(r['pass_frac'] for r in runs)),
 "meanLenMin": f(min(r['meanlen'] for r in runs),0), "meanLenMax": f(max(r['meanlen'] for r in runs),0),
 "adapterMin": f(min(r['adapter'] for r in runs)), "adapterMax": f(max(r['adapter'] for r in runs)),
 "allLibs": "/".join(sorted({x['lib'] for x in samples})), "minCFR": f(100*min(x['cfr'] for x in samples),0),
}
if ntx: M.update(nTx=f"{ntx:,}".replace(",", "{,}"), nGenes=f"{ngene:,}".replace(",", "{,}"))
if fl: M.update(fldMin=f(min(fl),0), fldMax=f(max(fl),0))
(OUT / "numbers.tex").write_text("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
print({k: v for k, v in M.items()})
