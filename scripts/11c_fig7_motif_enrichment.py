#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 7: promoter-motif, GO and KEGG enrichment (from results/09_motif_enrichment/)."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D

BASE = "."
IN   = f"{BASE}/results/09_motif_enrichment"
OUT  = f"{BASE}/results/08_figures"

NAVY, BLUE, MID, LIGHT, PALE, ACCENT, GREY = (
    "#16324f", "#2f6fb0", "#6fa8d6", "#b9d6ee", "#e7f1f9", "#c8801e", "#7d8ea1")
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9.0,
    "axes.edgecolor": NAVY, "axes.labelcolor": NAVY,
    "xtick.color": "#33475b", "ytick.color": "#33475b",
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
BLUE_CMAP = LinearSegmentedColormap.from_list("blue_seq", [PALE, MID, BLUE, NAVY])

# ---------------- data ----------------
mot = pd.read_csv(f"{IN}/motif_enrichment.tsv", sep="\t")
mot["label"] = mot["motif"].str.replace(r" \(.*\)", "", regex=True)
go  = pd.read_csv(f"{IN}/go_enrichment.tsv", sep="\t")
keg = pd.read_csv(f"{IN}/kegg_enrichment.tsv", sep="\t")
_bp = go[go["aspect"] == "biological_process"].sort_values("FDR")
go_bp = _bp[_bp["FDR"] < 0.10]
if len(go_bp) < 6:
    go_bp = _bp[_bp["FDR"] < 0.25].head(10)
go_bp = go_bp.iloc[::-1]
kegg_top = keg.sort_values("FDR")
kegg_top = kegg_top[kegg_top["FDR"] < 0.06].head(12).iloc[::-1]

fig = plt.figure(figsize=(15.5, 7.6))
gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.25, 1.1], wspace=0.46,
                      left=0.055, right=0.985, top=0.93, bottom=0.10)

# ---------- Panel A ----------
axA = fig.add_subplot(gs[0, 0])
labels = mot[mot["set"] == "STS_family"]["label"].tolist()
y = np.arange(len(labels))
h = 0.38
for setname, off, color, lab in [
        ("STS_family", -h/2, ACCENT, "STS genes (n=47)"),
        ("Robust_up",  h/2, BLUE,  "Robust up (n=726)")]:
    sub = mot[mot["set"] == setname].set_index("label").reindex(labels)
    x = -np.log10(sub["FDR"].clip(lower=1e-30))
    axA.barh(y + off, x, height=h, color=color, alpha=0.92, label=lab, zorder=3)
axA.axvline(-np.log10(0.05), color=GREY, ls=":", lw=1.1, zorder=2)
axA.text(-np.log10(0.05) + 0.35, len(labels)-0.55, "FDR 0.05",
         color=GREY, fontsize=8.2, va="top")
axA.set_yticks(y)
axA.set_yticklabels(labels, fontsize=9)
axA.set_xlabel(r"$-\log_{10}$(FDR), Fisher exact test", fontsize=9.6)
axA.set_title("A", fontsize=12, loc="left",
              fontweight="bold", color=NAVY, pad=6)
axA.legend(fontsize=8.4, loc="upper right", frameon=False)
axA.grid(axis="x", color="#d9e4ef", lw=0.6); axA.set_axisbelow(True)
axA.spines[["top", "right"]].set_visible(False)
axA.tick_params(length=3)

def dot_panel(ax, d, title, name_cut):
    yy = np.arange(len(d))
    xv = -np.log10(d["FDR"].clip(lower=1e-30))
    ax.scatter(xv, yy, s=22 + d["n_target"]*3.4, c=xv, cmap=BLUE_CMAP,
               vmin=0, vmax=max(xv.max(), 1.0), edgecolor=NAVY,
               linewidths=0.5, zorder=3)
    ax.set_yticks(yy)
    ax.set_yticklabels([n[:name_cut] for n in d["name"]], fontsize=8.6)
    ax.axvline(-np.log10(0.05), color=GREY, ls=":", lw=1.1, zorder=2)
    ax.set_xlabel(r"$-\log_{10}$(FDR)", fontsize=9.6)
    ax.set_title(title, fontsize=11, loc="left", fontweight="bold",
                 color=NAVY, pad=6)
    ax.grid(axis="x", color="#e4edf6", lw=0.6); ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=3)
    ax.set_xlim(0, float(xv.max()) + 1.1)
    return xv

# ---------- Panel B ----------
axB = fig.add_subplot(gs[0, 1])
dot_panel(axB, go_bp, "B", 60)
handles = [Line2D([0], [0], marker="o", color="w", markerfacecolor=MID,
                  markeredgecolor=NAVY, markeredgewidth=0.5,
                  markersize=s, label=lbl)
           for s, lbl in [(7, "n=10"), (12, "n=40"), (17, "n=80")]]
axB.legend(handles=handles, fontsize=7.8, title="genes", title_fontsize=8.0,
           loc="lower right", frameon=False)

# ---------- Panel C ----------
axC = fig.add_subplot(gs[0, 2])
dot_panel(axC, kegg_top, "C", 58)

fig.savefig(f"{OUT}/fig7_motif_enrichment.pdf", bbox_inches="tight")
fig.savefig(f"{OUT}/fig7_motif_enrichment.png", dpi=300, bbox_inches="tight")
print("FIG6 MOTIF RESTYLED")
