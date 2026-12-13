#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11d: Figure 2 - analysis workflow schematic.
13 audited studies -> uniform re-quantification -> 5 parallel evidence tracks
-> consensus ranking -> ranked stilbene-regulatory candidates.
The LOSO AUC, network size and lead candidate are read from the result tables
(steps 07-08); the other counts are fixed study facts."""
import os
os.environ.setdefault("MPLBACKEND", "Agg")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

NAVY="#16324f"; BLUE="#2f6fb0"; MID="#6fa8d6"; LIGHT="#b9d6ee"; PALE="#e7f1f9"
ACCENT="#c8801e"; GREY="#7d8ea1"; BRICK="#b0413e"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
BASE="."
OUT=f"{BASE}/results/08_figures"

import pandas as pd, networkx as nx
_lo = pd.read_csv(f"{BASE}/results/06_ml/loso_auc.tsv", sep="\t")
LOSO = (_lo.auc * _lo.n_test).sum() / _lo.n_test.sum()
_g = nx.read_graphml(f"{BASE}/results/07_grn/stilbene_regulatory_network.graphml")
NET = f"{_g.number_of_nodes()} nodes, {_g.number_of_edges():,} edges"
_r = pd.read_csv(f"{BASE}/results/07_grn/final_candidate_ranking.tsv", sep="\t", index_col=0)
TOP_TF = _r[_r.is_TF.astype(bool)].iloc[0]

fig, ax = plt.subplots(figsize=(14.2, 8.2))
ax.set_xlim(0, 100); ax.set_ylim(4, 96); ax.axis("off")

def box(x, y, w, h, fc, ec=NAVY, lw=1.1, rad=0.025, zorder=2, alpha=1.0):
    p = FancyBboxPatch((x, y), w, h,
                       boxstyle=f"round,pad=0,rounding_size={rad*100}",
                       fc=fc, ec=ec, lw=lw, zorder=zorder, alpha=alpha,
                       mutation_aspect=1)
    ax.add_patch(p); return p

def text(x, y, s, size=9, color="#13293d", weight="normal", ha="left",
         va="center", zorder=4, style="normal"):
    return ax.text(x, y, s, fontsize=size, color=color, fontweight=weight,
                   ha=ha, va=va, zorder=zorder, style=style)

def arrow(x1, y1, x2, y2, color=BLUE, lw=1.8, style="-|>", ms=14, zorder=1,
          rad=0.0):
    a = FancyArrowPatch((x1, y1), (x2, y2),
                        connectionstyle=f"arc3,rad={rad}",
                        arrowstyle=style, mutation_scale=ms,
                        color=color, lw=lw, zorder=zorder)
    ax.add_patch(a); return a

# --------------------------------------------------- column 1: input
box(1.0, 44.5, 17, 17.5, PALE, ec=BLUE, lw=1.3)
text(9.5, 59.6, "Literature & database curation", size=9.0, color=NAVY,
     weight="bold", ha="center")
text(9.5, 56.2, "17 studies audited", size=9, ha="center")
text(9.5, 53.4, "13 included (Table 1)", size=9.2, color=NAVY, weight="bold",
     ha="center")
text(9.5, 50.6, "521 samples", size=9.2, color=NAVY, weight="bold", ha="center")
text(9.5, 47.6, "RNA-seq: 467    |    microarray: 54", size=7.4,
     color=GREY, ha="center")

# ------------------------------------------- column 2: uniform requant
box(20.2, 44.0, 16.6, 19.5, PALE, ec=BLUE, lw=1.3)
text(28.5, 60.9, "Uniform re-quantification", size=9.0, color=NAVY,
     weight="bold", ha="center")
text(28.5, 57.2, "RNA-seq: fastp → Salmon (k = 31)", size=8.3, ha="center")
text(28.5, 54.7, "VCost v4.60 + v4.3 supplement", size=8.3, ha="center")
text(28.5, 52.2, "tximport gene-level TPM", size=8.3, ha="center")
text(28.5, 49.1, "35,448 genes × 467 samples", size=8.6, color=NAVY,
     weight="bold", ha="center")
text(28.5, 46.3, "Microarrays: platform-specific\nbackground correction, limma", size=7.6,
     color=GREY, ha="center")

arrow(18.2, 54, 20.0, 54)

# ------------------------------------------------- five evidence tracks
TX, TW = 41.0, 29.5
bands = [(75.0, 88.5), (59.0, 72.5), (43.0, 56.5), (27.0, 40.5), (11.0, 24.5)]
titles = [
    "1  Random-effects meta-analysis",
    "2  WGCNA co-expression modules",
    "3  Machine-learning classifier",
    "4  Promoter cis-element scan",
    "5  Integrated TF\u2013STS network",
]
details = [
    ["REML models per gene (metafor)",
     "\u2265 3 studies, one effect / study",
     "BH FDR across 23,870 genes"],
    ["Signed hybrid network, within-study z",
     "module\u2013trait correlation",
     "tan module hubs (kME)"],
    ["RNA-seq only (10 studies); treated vs control",
     "importance: RF + LASSO + SVM-RFE + XGBoost (50 seeds)",
     "LOSO: RF(300) top-100 \u2192 L2 logistic (20 seeds)"],
    ["3,000 bp promoters of 35,368 v4.3 genes",
     "STS set: 47 STS-symbol loci",
     "Fisher tests, BH FDR"],
    ["co-expression |r| > 0.6 + curated edges",
     "MYB14/15, WRKY24 (= WRKY33) activation",
     "WRKY03 (= WRKY8), TCP14 repression; HY5 \u2192 MYB14/15"],
]
outputs = [
    "749 robust up-regulated genes",
    "69 stilbene-core hubs (r = 0.406)",
    f"weighted mean AUC = {LOSO:.3f}",
    "AC element OR 15.0; extended W-box OR 3.26",
    NET,
]
for i, (y0, y1) in enumerate(bands):
    box(TX, y0, TW, y1-y0, "white", ec=BLUE, lw=1.2)
    # header strip
    box(TX, y1-3.4, TW, 3.4, BLUE, ec=BLUE, lw=0, rad=0.025)
    text(TX+0.9, y1-1.7, titles[i], size=9.2, color="white", weight="bold")
    for j, d in enumerate(details[i]):
        text(TX+1.1, y1-5.2-2.0*j, "• " + d, size=7.7, color="#23394d")
    # output chip (stadium fully contained inside the track box)
    box(TX+1.4, y0+0.85, TW-2.8, 1.9, PALE, ec=MID, lw=0.9, rad=0.0095)
    text(TX+TW/2, y0+1.80, outputs[i], size=8.2, color=NAVY,
         weight="bold", ha="center")

# fan from requant to the five tracks
rq_x = 36.9
for i, (y0, y1) in enumerate(bands):
    arrow(rq_x, 54, TX-0.35, (y0+y1)/2,
          color=MID, lw=1.3, ms=11,
          rad={0: 0.10, 1: 0.04, 2: 0.0, 3: -0.04, 4: -0.10}[i])

# ------------------------- convergence (tracks 1-3) and final ranking
CX, CW = 75.0, 23.5
box(CX, 62.5, CW, 17.5, NAVY, ec=NAVY, lw=1.2)
text(CX+CW/2, 77.0, "Consensus ranking", size=10.2, color="white",
     weight="bold", ha="center")
text(CX+CW/2, 73.6, "mean of 3 scaled evidence streams", size=8.3,
     color=LIGHT, ha="center")
text(CX+CW/2, 70.6, "meta  +  WGCNA  +  ML", size=9.2, color="white",
     weight="bold", ha="center")
text(CX+CW/2, 67.4, "n_pools records supporting streams", size=8.0,
     color=LIGHT, ha="center")
text(CX+CW/2, 64.6, "\u2192 tiered candidate list", size=8.6, color="white",
     ha="center", style="italic")

box(CX, 20.5, CW, 31.5, "#fbf6ec", ec=ACCENT, lw=1.4)
text(CX+CW/2, 49.4, "Ranked stilbene regulators", size=10.2, color="#7a4a00",
     weight="bold", ha="center")
text(CX+1.4, 45.6,
     "Top-ranked TFs:", size=8.4, color=NAVY, weight="bold")
text(CX+1.4, 42.6,
     f"VvWRKY03 = VvWRKY8 (published; top TF, {TOP_TF.consensus:.2f})", size=8.3)
text(CX+1.4, 40.0,
     "novel: VvWRKY35, VvWRKY08, VvbZIP14,", size=8.3)
text(CX+1.4, 37.4,
     "VvNAC26, VvMYB167, VvHSFB3 \u2026", size=8.3)
text(CX+1.4, 33.6,
     "Known regulators recovered:", size=8.4, color=NAVY, weight="bold")
text(CX+1.4, 30.8,
     "VvMYB14/15, VvWRKY24 (= WRKY33), VviTCP14", size=8.3)
text(CX+1.4, 27.2,
     "Promoter and functional support:", size=8.4, color=NAVY, weight="bold")
text(CX+1.4, 24.4,
     "AC-element / extended W-box enrichment", size=8.1)
text(CX+1.4, 22.3,
     f"and the {_g.number_of_nodes()}-node regulatory network", size=8.1)

# tracks 1-3 -> consensus
for i in range(3):
    y0, y1 = bands[i]
    arrow(TX+TW+0.15, (y0+y1)/2, CX-0.25, 71.0, color=BLUE, lw=1.6, ms=13,
          rad={0: -0.12, 1: -0.03, 2: 0.06}[i])
# tracks 4-5 -> final list (mechanistic evidence)
for i in (3, 4):
    y0, y1 = bands[i]
    arrow(TX+TW+0.15, (y0+y1)/2, CX-0.25, 29.0, color=ACCENT, lw=1.6, ms=13,
          rad={3: 0.05, 4: -0.10}[i])
# consensus -> final list
arrow(CX+CW/2, 62.3, CX+CW/2, 52.15, color=NAVY, lw=2.2, ms=16)

# S06 side note (excluded, analysed separately)
box(1.5, 16, 35, 12, "#f4f7fa", ec=GREY, lw=1.0)
text(19, 25.6, "Sensitivity track (S06, analysed separately)", size=8.6,
     color=GREY, weight="bold", ha="center")
text(19, 22.4,
     "Time course in resistant V. piasezkii 'Baishui-40':",
     size=7.9, color="#445566", ha="center")
text(19, 19.6,
     "high baseline STS \u2192 decline post inoculation; included as sensitivity analysis only",
     size=7.9, color="#445566", ha="center")
arrow(28.5, 43.9, 28.5, 28.3, color=GREY, lw=1.1, ms=10, rad=0.0)

fig.tight_layout()
for ext in ("pdf", "png"):
    fig.savefig(f"{OUT}/fig2_workflow.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)
print("WORKFLOW FIGURE SAVED")
