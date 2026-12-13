#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""11b: Figures 3 (forest plots), 4 (LOSO AUC), 5 (regulatory network) and
8 (S06 STS trajectories), in the unified blue palette."""
import os
os.environ.setdefault("MPLBACKEND", "Agg")
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon
from matplotlib.lines import Line2D

NAVY="#16324f"; BLUE="#2f6fb0"; MID="#6fa8d6"; LIGHT="#b9d6ee"; PALE="#e7f1f9"
ACCENT="#c8801e"; GREY="#7d8ea1"; BRICK="#b0413e"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.9, "axes.edgecolor": "#33475b",
    "axes.labelcolor": "#1f3b57", "xtick.color": "#33475b", "ytick.color": "#33475b",
    "xtick.major.width": 0.8, "ytick.major.width": 0.8,
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
BASE="."
OUT=f"{BASE}/results/08_figures"

STUDY_LABEL = {
    "S01": "S01 array: CD/MeJA cells", "S02": "S02 PM leaf (snRNA proxy)",
    "S04": "S04 PM multi-genotype leaf", "S05": "S05 PM leaf",
    "S07": "S07 downy mildew leaf", "S08": "S08 array: downy mildew",
    "S09": "S09 DM, OEOV priming", "S10": "S10 downy mildew leaf",
    "S11": "S11 array: UV-C berry", "S12": "S12 cold dormant bud",
    "S13": "S13 cold shoot", "S16": "S16 PM V.quinquangularis",
    "S17": "S17 PM V.pseudoreticulata",
}
RNA_STUDIES = {"S02","S04","S05","S07","S09","S10","S12","S13","S16","S17"}

deg = pd.read_csv(f"{BASE}/results/04_meta/all_studies_deg.tsv", sep="\t")
for sid in ["S01", "S08", "S11"]:
    d = pd.read_csv(f"{BASE}/results/04_microarray/{sid}/{sid}_deg.tsv", sep="\t")
    deg = pd.concat([deg, d[["gene_id","log2fc","lfcse","study"]]], ignore_index=True)
mark = pd.read_csv(f"{BASE}/results/04_meta/marker_genes_check.tsv", sep="\t")

# ============================================================ Fig 1
PANELS = [("Vitvi16g01484","STS48"), ("Vitvi16g01464","STS21"),
          ("Vitvi16g00991","STS15"), ("Vitvi16g01470","STS29"),
          ("Vitvi05g01733","MYB15"), ("Vitvi08g00793","WRKY24")]
fig, axes = plt.subplots(2, 3, figsize=(12.8, 11.0))
for pi, (ax, (gid, sym)) in enumerate(zip(axes.flat, PANELS)):
    sub = deg[(deg.gene_id == gid) & deg.lfcse.notna()].copy()
    sub["mod"] = np.where(sub.study.isin(RNA_STUDIES), "RNA-seq", "Microarray")
    sub = sub.sort_values(["mod","study"], ascending=[False, True]).reset_index(drop=True)
    m = mark[mark.gene_id == gid].iloc[0]
    ys = np.arange(len(sub))[::-1] + 1
    for yb in ys[1::2]:
        ax.axhspan(yb-0.5, yb+0.5, color=PALE, zorder=0)
    for y, (_, r) in zip(ys, sub.iterrows()):
        lo, hi = r.log2fc - 1.96*r.lfcse, r.log2fc + 1.96*r.lfcse
        c = BLUE if r["mod"] == "RNA-seq" else ACCENT
        ax.plot([lo, hi], [y, y], color=c, lw=1.5, zorder=2)
    w = 1.0/sub.lfcse.values**2
    sizes = 38 + 100*(w/w.max())
    for i, ((_, r), y) in enumerate(zip(sub.iterrows(), ys)):
        if r["mod"] == "RNA-seq":
            ax.scatter(r.log2fc, y, s=sizes[i], color=BLUE,
                       edgecolors="white", linewidths=0.7, zorder=3)
        else:
            ax.scatter(r.log2fc, y, marker="s", s=sizes[i]*0.72,
                       color=ACCENT, edgecolors="white", linewidths=0.7, zorder=3)
    diamond = [(m.ci_lb, 0.0), (m.beta, 0.34), (m.ci_ub, 0.0), (m.beta, -0.34)]
    ax.add_patch(Polygon(diamond, closed=True, facecolor=NAVY,
                         edgecolor=NAVY, lw=0.8, zorder=4))
    ax.axvline(0, color=GREY, lw=0.9, ls=(0,(4,3)))
    sig = "  *" if m.fdr < 0.05 else ("  ~" if m.fdr < 0.10 else "")
    ax.set_title(f"{chr(65+pi)}   {sym}  (k = {int(m.n_studies)})\n"
                 f"pooled β = {m.beta:.2f}, FDR = {m.fdr:.3f}{sig}",
                 fontsize=9.0, pad=4, color=NAVY, loc="left", fontweight="bold")
    ax.set_yticks(list(ys) + [0])
    ax.set_yticklabels([STUDY_LABEL.get(s, s) for s in sub.study] + ["REML pooled"],
                       fontsize=7.7)
    ax.set_ylim(-0.95, len(sub)+0.7)
    ax.grid(axis="x", color="#d9e4ef", lw=0.6); ax.set_axisbelow(True)
    ax.tick_params(length=3)
for i, ax in enumerate(axes.flat):
    if i % 3 == 0: ax.set_ylabel("")
    if i >= 3: ax.set_xlabel("log2 fold change (stress vs control)")
handles = [
    Line2D([0],[0], color=BLUE, marker="o", ls="-", ms=6, lw=1.5, label="RNA-seq study (95% CI)"),
    Line2D([0],[0], color=ACCENT, marker="s", ls="-", ms=6, lw=1.5, label="Microarray study (95% CI)"),
    Line2D([0],[0], marker="d", color=NAVY, ls="None", ms=9, label="REML pooled estimate (95% CI)")]
fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
           bbox_to_anchor=(0.5, 0.995), fontsize=9.2)
fig.tight_layout(rect=(0, 0, 1, 0.965))
for ext in ("pdf","png"):
    fig.savefig(f"{OUT}/fig3_forest.{ext}", dpi=300)
plt.close(fig)

# ============================================================ Fig 2
loso = pd.read_csv(f"{BASE}/results/06_ml/loso_auc.tsv", sep="\t").sort_values("auc")
mean_auc = np.average(loso.auc, weights=loso.n_test)
def style(v):
    if v < 0.65: return (GREY, "xx")
    if v < 0.80: return (MID, "//")
    if v < 0.90: return (BLUE, "")
    return (NAVY, "")
fig, ax = plt.subplots(figsize=(8.8, 0.46*len(loso)+1.5))
labels = [f"{STUDY_LABEL.get(s,s)}  (n = {int(n)})" for s,n in
          zip(loso.held_out_study, loso.n_test)]
yy = np.arange(len(loso))
sd = loso["auc_sd"] if "auc_sd" in loso else pd.Series(0.0, index=loso.index)
for i, v, e in zip(yy, loso.auc, sd):
    c, h = style(v)
    ax.barh(i, v, color=c, edgecolor=NAVY if h else "none", lw=0.6,
            height=0.62, hatch=h, zorder=3)
    if e > 0:   # SD over the LOSO repeats
        ax.errorbar(v, i, xerr=e, fmt="none", ecolor="#333333", elinewidth=0.9, capsize=2.5, zorder=5)
for yb in yy[1::2]: ax.axhspan(yb-0.5, yb+0.5, color=PALE, zorder=0)
ax.set_yticks(yy); ax.set_yticklabels(labels, fontsize=8.6)
ax.axvline(0.5, color=GREY, lw=1.0, ls=":")
ax.axvline(mean_auc, color=NAVY, lw=1.5, ls=(0,(5,3)), zorder=4)
ax.text(mean_auc-0.012, len(loso)-0.55, f"weighted mean AUC = {mean_auc:.3f}",
        fontsize=9, va="center", ha="right", color=NAVY,
        bbox=dict(facecolor="white", edgecolor="none", alpha=0.9, pad=2))
for i, (v, e) in enumerate(zip(loso.auc, sd)):
    ax.text(v+e+0.015, i, f"{v:.2f}", fontsize=8.2, va="center", zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=0.6),
            color=NAVY, fontweight="bold" if v>=0.9 else "normal")
ax.set_xlim(0, 1.14); ax.set_xlabel("Leave-one-study-out ROC-AUC")
ax.set_ylim(-0.6, len(loso)-0.3)
ax.grid(axis="x", color="#d9e4ef", lw=0.6, zorder=0); ax.set_axisbelow(True)
from matplotlib.patches import Patch
leg = [Patch(facecolor=NAVY, edgecolor=NAVY, label="AUC \u2265 0.90"),
       Patch(facecolor=BLUE, edgecolor=NAVY, label="AUC 0.80\u20130.90"),
       Patch(facecolor=MID, edgecolor=NAVY, hatch="//", label="AUC 0.65\u20130.80"),
       Patch(facecolor=GREY, edgecolor=NAVY, hatch="xx", label="AUC < 0.65 (outside inducible domain)")]
ax.legend(handles=leg, loc="lower right", fontsize=7.6, frameon=False, ncol=1)
fig.tight_layout()
for ext in ("pdf","png"):
    fig.savefig(f"{OUT}/fig4_loso_auc.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)

# ============================================================ Fig 3
G = nx.read_graphml(f"{BASE}/results/07_grn/stilbene_regulatory_network.graphml")
sym = pd.read_csv(f"{BASE}/resources/catalogue/gene_symbol_unified.tsv", sep="\t").dropna()
g2s = sym.groupby("gene_id")["symbol"].apply(lambda x: "|".join(sorted(set(x)))).to_dict()
tf_ids = set(pd.read_csv(f"{BASE}/resources/ref/vv_tf_annotation.tsv", sep="\t").iloc[:,0].astype(str))
KNOWN_TF = {"MYB14","MYB15","WRKY24","HY5","TCP14"}
ALIAS = {"Vitvi01g01680": "WRKY03/8", "Vitvi08g00793": "WRKY24/33"}   # see 11a
def is_sts(n):
    s = str(g2s.get(n, ""))
    return any(x.startswith("STS") and any(c.isdigit() for c in x) for x in s.split("|"))
def is_tf(n):
    return n in tf_ids or str(g2s.get(n,"")) in KNOWN_TF
degree = dict(G.degree())
sts_nodes, tf_nodes, other_nodes = [], [], []
for n in G.nodes():
    (sts_nodes if is_sts(n) else tf_nodes if is_tf(n) else other_nodes).append(n)
def ring(nodes, r):
    p = {}; k = max(len(nodes), 1)
    for i, n in enumerate(nodes):
        a = np.deg2rad(90 - 360*i/k)
        p[n] = (r*np.cos(a), r*np.sin(a))
    return p
key_sts = {"STS21","STS48","STS18"}
sts_nodes = sorted(sts_nodes, key=lambda n: (str(g2s.get(n,"")).split("|")[0] not in key_sts,
                                             str(g2s.get(n,""))))
tf_nodes = sorted(tf_nodes, key=lambda n: str(g2s.get(n,"")))
other_nodes = sorted(other_nodes, key=lambda n: -degree[n])
pos = {}
pos.update(ring(sts_nodes, 1.0)); pos.update(ring(other_nodes, 0.60)); pos.update(ring(tf_nodes, 0.24))

fig, ax = plt.subplots(figsize=(11.6, 10.6))
coex = [(u,v) for u,v,d in G.edges(data=True) if d.get("source")=="coexpression"]
lit_pos = [(u,v) for u,v,d in G.edges(data=True)
           if d.get("source")=="literature" and str(d.get("sign",""))=="+"]
lit_neg = [(u,v) for u,v,d in G.edges(data=True)
           if d.get("source")=="literature" and str(d.get("sign",""))=="-"]
nx.draw_networkx_edges(G, pos, edgelist=coex, ax=ax,
                       edge_color=MID, width=0.9, alpha=0.28, arrows=False)
nx.draw_networkx_edges(G, pos, edgelist=lit_pos, ax=ax,
                       edge_color=NAVY, width=1.3, alpha=0.55, arrows=True,
                       arrowsize=5, node_size=0, min_source_margin=0, min_target_margin=10)
nx.draw_networkx_edges(G, pos, edgelist=lit_neg, ax=ax,
                       edge_color=BRICK, width=2.0, alpha=0.85, arrows=True,
                       arrowsize=7, node_size=0, min_source_margin=0, min_target_margin=11)
node_colors, node_edges, node_sizes = [], [], []
for n in G.nodes():
    if is_sts(n):
        node_colors.append(ACCENT); node_edges.append("#8a5410"); node_sizes.append(150)
    elif is_tf(n):
        node_colors.append(BLUE); node_edges.append(NAVY); node_sizes.append(320)
    else:
        node_colors.append(LIGHT); node_edges.append("#7d8ea1")
        node_sizes.append(48 + min(degree[n],30)*3.2)
nx.draw_networkx_nodes(G, pos, ax=ax, node_color=node_colors, node_size=node_sizes,
                       edgecolors=node_edges, linewidths=1.0, alpha=0.97)
for n in tf_nodes:
    x, y = pos[n]
    d = np.array([x, y]); d = d/(np.linalg.norm(d)+1e-9)
    name = ALIAS.get(n, str(g2s.get(n,"")).split("|")[0])
    ax.text(x + d[0]*0.078, y + d[1]*0.078, name, fontsize=8.8, fontweight="bold",
            color=NAVY, ha="center", va="center", zorder=6,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.8, pad=1.3))
for n in sts_nodes:
    name = str(g2s.get(n,"")).split("|")[0]
    if name in key_sts:
        x, y = pos[n]
        ha = "left" if x > 0.15 else ("right" if x < -0.15 else "center")
        ax.text(x*1.10, y*1.10, name, fontsize=8.6, fontweight="bold",
                color="#7a4a00", ha=ha, va="center", zorder=6)
legend = [
    Line2D([0],[0], marker="o", color="w", markerfacecolor=ACCENT,
           markeredgecolor="#8a5410", markersize=11, label="Stilbene synthase (STS)"),
    Line2D([0],[0], marker="o", color="w", markerfacecolor=BLUE,
           markeredgecolor=NAVY, markersize=11, label="Transcription factor"),
    Line2D([0],[0], marker="o", color="w", markerfacecolor=LIGHT,
           markeredgecolor=GREY, markersize=10, label="Other high-ranking candidate"),
    Line2D([0],[0], color=MID, lw=2.2, alpha=0.6, label="Co-expression (|r| > 0.6)"),
    Line2D([0],[0], color=NAVY, lw=2.2, label="Literature-supported activation"),
    Line2D([0],[0], color=BRICK, lw=2.2, label="Literature-supported repression")]
ax.legend(handles=legend, loc="lower left", fontsize=9, frameon=True, framealpha=0.92,
          edgecolor="#c9d6e3")
ax.set_xlim(-1.26, 1.26); ax.set_ylim(-1.26, 1.26); ax.set_aspect("equal"); ax.axis("off")
fig.tight_layout()
for ext in ("pdf","png"):
    fig.savefig(f"{OUT}/fig5_network.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)

# ============================================================ Fig 4
tpm = pd.read_csv(f"{OUT}/s06_gene_tpm.tsv", sep="\t", index_col=0)
tp = np.array([0,12,24,48,72])
def traj(gid):
    vals = []
    for t in tp:
        cols = [c for c in tpm.columns if c.startswith(f"S06BS{t:02d}")]
        vals.append(np.log10(tpm.loc[gid, cols].values + 1))
    vals = np.array(vals)
    return vals.mean(axis=1), vals.std(axis=1)
tracks = [("STS48","Vitvi16g01484"),("STS21","Vitvi16g01464"),("STS18","Vitvi16g04541"),
          ("STS15","Vitvi16g00991"),("STS29","Vitvi16g01470")]
regs = [("MYB15","Vitvi05g01733"),("WRKY24","Vitvi08g00793"),("TCP14","Vitvi17g00581")]
sts_colors = [NAVY, BLUE, "#4f8fc4", MID, LIGHT]
sts_markers = ["o","s","^","D","v"]
fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), sharey=True)
ax = axes[0]
dodge5 = [-2.2, -1.1, 0.0, 1.1, 2.2]
for di, ((name, gid), c, mk) in enumerate(zip(tracks, sts_colors, sts_markers)):
    if gid not in tpm.index: continue
    mu, sd = traj(gid)
    ax.errorbar(np.array(tp) + dodge5[di], mu, yerr=sd, marker=mk, ms=6, lw=2.0, capsize=3.5,
                capthick=1.2, color=c, markeredgecolor="white", markeredgewidth=0.6,
                label=name, zorder=3)
ax.set_title("A", fontsize=12, color=NAVY, fontweight="bold", loc="left")
ax = axes[1]
dodge3 = [-1.5, 0.0, 1.5]
for di, ((name, gid), c, mk) in enumerate(zip(regs, [BLUE, MID, ACCENT], ["o","s","^"])):
    if gid not in tpm.index: continue
    mu, sd = traj(gid)
    lw = 2.4 if name=="TCP14" else 2.0
    ls = "-"
    ax.errorbar(np.array(tp) + dodge3[di], mu, yerr=sd, marker=mk, ms=6.5, lw=lw, ls=ls, capsize=3.5,
                capthick=1.2, color=c, markeredgecolor="white", markeredgewidth=0.6,
                label=name, zorder=3)
ax.set_title("B", fontsize=12, color=NAVY, fontweight="bold", loc="left")
for ax in axes:
    ax.axhline(0, color=GREY, lw=0.8)
    ax.set_xlabel(r"Hours post $\it{E.\ necator}$ inoculation (hpi)")
    ax.set_xticks(tp)
    ax.grid(color="#d9e4ef", lw=0.6); ax.set_axisbelow(True)
    ax.tick_params(length=3)
    ax.legend(frameon=False, fontsize=9, loc="upper right", ncol=1)
axes[1].legend(frameon=False, fontsize=9, loc="lower right",
               title="Repressor highlighted in amber", title_fontsize=7.6)
axes[0].set_ylabel("log10(TPM + 1), mean \u00b1 SD (n = 3)")
fig.tight_layout()
for ext in ("pdf","png"):
    fig.savefig(f"{OUT}/fig8_s06_sts_trajectory.{ext}", dpi=300, bbox_inches="tight")
plt.close(fig)
print("FIG1-4 RESTYLED")
