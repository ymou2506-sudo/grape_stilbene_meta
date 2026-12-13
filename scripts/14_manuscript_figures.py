#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""14_manuscript_figures.py - main Figures 1-6 and Supplementary Figures S2 and S5 at print size
(178 mm wide, sans-serif, vector PDF + 600-dpi PNG). All values are read from results/.
Supplementary Figures S1, S3 and S4 are the workflow, network and funnel plots of steps 11a, 11b, 11d."""
import os, re
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = "results/14_manuscript_figures"; os.makedirs(OUT, exist_ok=True); R = "results"; RB = f"{R}/13_robustness"
INK, SUB, GRID, BAND = "#1d2b3a", "#5b6875", "#dde4ea", "#f3f6f9"
PM, DM, CO, EL = "#2370cd", "#d9661f", "#12876f", "#7a5aa8"
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "legend.fontsize": 7.5, "axes.linewidth": .7, "axes.edgecolor": SUB, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "xtick.major.width": .6, "ytick.major.width": .6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "mathtext.default": "regular", "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic"})
W = 7.0
def save(fig, n):
    fig.savefig(f"{OUT}/{n}.pdf"); fig.savefig(f"{OUT}/{n}.png", dpi=600); plt.close(fig); print("[OK]", n)
def tag(ax, s, x=0, t="", dy=1.02): ax.text(x, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left"); ax.set_title(t, loc="center", pad=5)
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)
CLASS = dict(S02="PM", S04="PM", S05="PM", S16="PM", S17="PM", S06="PM", S07="DM", S08="DM", S09="DM", S10="DM", S12="CO", S13="CO", S01="EL", S11="EL")
COL = dict(PM=PM, DM=DM, CO=CO, EL=EL); MK = dict(PM="o", DM="s", CO="^", EL="D"); CN = dict(PM="Powdery mildew", DM="Downy mildew", CO="Cold", EL="Elicitor / UV-C")
ORDER = ["S02", "S04", "S05", "S16", "S17", "S07", "S08", "S09", "S10", "S12", "S13", "S01", "S11"]; ARR = {"S01", "S08", "S11"}; T0 = {"S06", "S07", "S10", "S12"}
lab = lambda s: s + ("†" if s in T0 else "") + (" (array)" if s in ARR else "")
deg = rd(f"{R}/04_meta/all_studies_deg.tsv")[["gene_id", "log2fc", "lfcse", "study"]]
for s in sorted(ARR): deg = pd.concat([deg, rd(f"{R}/04_microarray/{s}/{s}_deg.tsv")[["gene_id", "log2fc", "lfcse", "study"]]])
deg = deg[deg.lfcse > 0]; eff = rd(f"{R}/04_meta/meta_effects.tsv", index_col=0)
fam = rd(f"{RB}/sts_family_per_study.tsv"); fm = rd(f"{RB}/sts_family_meta.tsv").set_index(["set", "test"]); sg = rd(f"{RB}/subgroup.tsv").set_index(["marker", "class"])

# ---------------------------------------------------------------- Figure 1
fig = plt.figure(figsize=(W, 3.75)); ax = fig.add_axes([.01, .01, .60, .93]); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(0, 100)
def box(x, y, w, h, t, fc="white", ec=SUB, bold="", fs=7.5, ha="center"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=1.5", fc=fc, ec=ec, lw=.8))
    xx = x + w / 2 if ha == "center" else x + 2
    if bold: ax.text(xx, y + h - 3, bold, ha=ha, va="top", fontsize=fs + .3, fontweight="bold"); ax.text(xx, y + h - 10.5, t, ha=ha, va="top", fontsize=fs, linespacing=1.4)
    else: ax.text(xx, y + h / 2, t, ha=ha, va="center", fontsize=fs, linespacing=1.4)
def arr(a, b): ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>", lw=.9, color=SUB, shrinkA=0, shrinkB=0))
box(22, 85, 56, 13, "", bold="Studies identified and audited (n = 17)"); ax.text(50, 89, "grapevine stress or elicitor transcriptomes", ha="center", va="center", fontsize=7.5)
box(0, 33, 46, 40, "10 RNA-seq studies (467 samples)\n3 microarray studies (54 samples)\n521 samples; 35,448 genes\n\nS02: single-nucleus library used as a\nbulk proxy (first 8 M reads per run)", fc="#eaf2fb", ec=PM, bold="Meta-analysis (n = 13)")
box(0, 6, 46, 16, "Classifier and WGCNA: RNA-seq only\n(array values cannot be merged with TPM)", fs=7)
box(53, 6, 47, 67, "S06: V. piasezkii, high baseline STS;\n  analysed separately (Figure 6)\n\nS14: 3′ tag sequencing;\n  less than 2% of reads mapped\n\nS03: single-cell study;\n  no downloadable reads\n\nS15: no public accession;\n  cited as literature only", fc=BAND, bold="Not in the meta-analysis (n = 4)", ha="left")
arr((38, 85), (23, 73.5)); arr((62, 85), (76, 73.5)); arr((23, 33), (23, 22.5)); ax.text(0, 100, "A", fontsize=10, fontweight="bold", va="center")
sp = rd("config/samplesheet.clean.tsv"); n = sp.groupby("study_id").size().to_dict(); n.update(S01=24, S08=24, S11=6)
bx = fig.add_axes([.765, .13, .215, .78]); cats = [("Powdery mildew", "PM", ["S02", "S04", "S05", "S16", "S17"]), ("Downy mildew", "DM", ["S07", "S08", "S09", "S10"]), ("Cold / dormancy", "CO", ["S12", "S13"]), ("CD / MeJA", "EL", ["S01"]), ("UV-C", "EL", ["S11"])]
for i, (nm, c, ss) in enumerate(cats):
    a, b = sum(n[s] for s in ss if s not in ARR), sum(n[s] for s in ss if s in ARR); y = 4 - i
    bx.barh(y, a, color=COL[c], height=.55); bx.barh(y, b, left=a, color="white", edgecolor=COL[c], hatch="////", height=.55, lw=.8)
    bx.text(a + b + 10, y, f"{a+b}  ({len(ss)} {'study' if len(ss)==1 else 'studies'})", va="center", fontsize=7.5)
bx.set_yticks(range(5)); bx.set_yticklabels([c[0] for c in cats][::-1]); bx.set_xlim(0, 560); bx.set_xlabel("Samples"); bx.tick_params(axis="y", length=0)
bx.legend(handles=[Rectangle((0, 0), 1, 1, fc=SUB), Rectangle((0, 0), 1, 1, fc="white", ec=SUB, hatch="////")], labels=["RNA-seq", "Microarray"], frameon=False, loc="lower right", bbox_to_anchor=(1.05, .02))
bx.text(-.55, 1.03, "B", transform=bx.transAxes, fontsize=10, fontweight="bold"); save(fig, "Figure_1")

# ---------------------------------------------------------------- forest helper
def forest(ax, d, pooled, order, labels=True, xl=None):
    """d: study, log2fc, lfcse; pooled: list of (label, beta, lo, hi, colour)"""
    d = d.set_index("study"); ny = len(order) + len(pooled)
    for i, s in enumerate(order):
        y = ny - 1 - i
        if i % 2 == 0: ax.axhspan(y - .5, y + .5, color=BAND, zorder=0, lw=0)
        if s not in d.index: ax.text(0, y, "n.d.", fontsize=6.5, color=SUB, ha="center", va="center"); continue
        b, se = d.log2fc[s], d.lfcse[s]; c = COL[CLASS[s]]; ax.plot([b - 1.96 * se, b + 1.96 * se], [y, y], color=c, lw=1.1, zorder=2, solid_capstyle="butt")
        ax.plot(b, y, MK[CLASS[s]], ms=4.6, color=c if s not in ARR else "white", mec=c, mew=1, zorder=3)
    for j, (l, b, lo, hi, c) in enumerate(pooled):
        y = len(pooled) - 1 - j; ax.add_patch(Polygon([(lo, y), (b, y + .32), (hi, y), (b, y - .32)], closed=True, fc=c, ec=c, lw=.5, zorder=3))
    ax.axhline(len(pooled) - .5, color=SUB, lw=.6); ax.axvline(0, color=SUB, lw=.8, ls=(0, (4, 3)), zorder=1); ax.set_ylim(-.6, ny - .4)
    ax.set_yticks(range(ny)); ax.set_yticklabels(([lab(s) for s in order] + [p[0] for p in pooled])[::-1] if labels else [])
    ax.tick_params(axis="y", length=0); ax.set_xlabel("log$_2$ fold change")
    if xl: ax.set_xlim(*xl)
def gene_panel(ax, gid, t, k, labels, xl):
    d = deg[deg.gene_id == gid]; e = eff.loc[gid]
    P = []
    if (k, "powdery_mildew") in sg.index:
        for c, l in (("powdery_mildew", "Powdery mildew"), ("downy_mildew", "Downy mildew")): r = sg.loc[(k, c)]; P.append((l, r.beta, r.ci_lb, r.ci_ub, COL["PM" if c[0] == "p" else "DM"]))
    P.append(("All studies", e.beta, e.ci_lb, e.ci_ub, INK)); forest(ax, d, P, ORDER, labels, xl)
    ax.set_title(f"{t}\n$\\beta$ = {e.beta:.2f}, FDR = {e.fdr:.3f}", fontsize=8, pad=4)
KEY = [Line2D([], [], color=COL[c], marker=MK[c], ms=4.6, lw=1.1, label=CN[c]) for c in ("PM", "DM", "CO", "EL")] + [Line2D([], [], color=SUB, marker="o", mfc="white", ms=4.6, lw=1.1, label="Open symbol: microarray"), Line2D([], [], color=INK, marker="d", ls="", ms=6, label="Pooled estimate")]

# ---------------------------------------------------------------- Figure 2
fig = plt.figure(figsize=(W, 7.3)); rna = [s for s in ORDER if s not in ARR]
ax = fig.add_axes([.145, .575, .35, .345]); P = []
for s, l, c in (("powdery_mildew", "Powdery mildew", PM), ("downy_mildew", "Downy mildew", DM), ("time_matched_controls", "Matched controls", SUB), ("all", "All studies", INK)):
    r = fm.loc[(s, "Hartung-Knapp")]; P.append((l, r.beta, r.ci_lb, r.ci_ub, c))
forest(ax, fam, P, rna, True, (-6, 7)); tag(ax, "A", -.38, "STS family total (47 loci)")
ax = fig.add_axes([.60, .575, .385, .345]); b = rd(f"{RB}/sts_baseline.tsv").pivot(index="study", columns="group", values="mean_log2"); x = fam.set_index("study"); q = rd(f"{RB}/baseline_regression.tsv").iloc[0]
v = rd(f"{RB}/baseline_validation.tsv").set_index("analysis").estimate; s6 = v[[i for i in v.index if i.startswith("S06 observed")][0]]
g = np.array([2.5, 12.3]); p1 = v[[i for i in v.index if i.startswith("S06 predicted")][0]]; ic = p1 - q.slope * b.control["S06"]; ax.plot(g, ic + q.slope * g, color=INK, lw=1.1, zorder=1)
OFF = dict(S02=(2, 7), S04=(-17, -8), S05=(-17, 4), S17=(-17, 3), S16=(5, 2), S13=(5, -6), S12=(5, 2), S09=(-21, -3), S07=(5, 2), S10=(-23, -3))
for s in rna:
    c = COL[CLASS[s]]; X, Y, E = b.control[s], x.log2fc[s], x.lfcse[s]; ax.errorbar(X, Y, 1.96 * E, fmt=MK[CLASS[s]], ms=5, color=c, lw=.9, mec="white", mew=.6, zorder=3); ax.annotate(lab(s), (X, Y), OFF[s], textcoords="offset points", fontsize=7)
ax.plot(b.control["S06"], s6, "*", ms=10, mfc="white", mec=PM, mew=1.1, zorder=4); ax.annotate("S06† (not used in fit)", (b.control["S06"], s6), (-7, -3), textcoords="offset points", fontsize=7, ha="right")
ax.axhline(0, color=SUB, lw=.8, ls=(0, (4, 3)), zorder=0); ax.set_xlim(2, 13); ax.set_xlabel("STS expression in controls, mean log$_2$(TPM + 1)"); ax.set_ylabel("log$_2$ fold change, STS family")
ax.text(.97, .97, f"slope = \u2212{abs(q.slope):.2f}, $p$ = {q.p:.4f}", transform=ax.transAxes, ha="right", va="top", fontsize=7.5); tag(ax, "B", -.17, "Effect against control level")
for i, (gid, t, k) in enumerate([("Vitvi16g01484", "STS48", "STS48"), ("Vitvi01g01680", "WRKY03/8", "WRKY03/8"), ("Vitvi08g00793", "WRKY24/33", "WRKY24/33"), ("Vitvi05g01733", "MYB15", "MYB15")]):
    ax = fig.add_axes([.145 + i * .2145, .105, .197, .36]); gene_panel(ax, gid, t, k, i == 0, (-6.5, 7.5) if i == 0 else (-4.5, 5.5)); ax.text(-.38 / .5633 if i == 0 else 0, 1.02, "CDEF"[i], transform=ax.transAxes, fontsize=10, fontweight="bold")
    if i: ax.texts[-1].set_position((-.03, 1.02))
fig.legend(handles=KEY, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(.5, .003), columnspacing=1.1, handletextpad=.4, fontsize=7); save(fig, "Figure_2")

# ---------------------------------------------------------------- Figure S2
fig = plt.figure(figsize=(W, 3.9))
for i, (gid, t, k) in enumerate([("Vitvi16g01464", "STS21", "STS21"), ("Vitvi16g00991", "STS15", ""), ("Vitvi16g01470", "STS29", ""), ("Vitvi07g00598", "MYB14", "MYB14")]):
    ax = fig.add_axes([.145 + i * .2145, .20, .197, .66]); d = deg[deg.gene_id == gid]; e = eff.loc[gid]
    forest(ax, d, [("All studies", e.beta, e.ci_lb, e.ci_ub, INK)], ORDER, i == 0, (-7, 8)); ax.set_title(f"{t}\n$\\beta$ = {e.beta:.2f}, FDR = {e.fdr:.3f}", fontsize=8, pad=4); ax.text(-.03 if i else -.6, 1.04, "ABCD"[i], transform=ax.transAxes, fontsize=10, fontweight="bold")
fig.legend(handles=KEY, loc="lower center", ncol=6, frameon=False, bbox_to_anchor=(.5, .003), columnspacing=1.1, handletextpad=.4, fontsize=7); save(fig, "Figure_S2")

# ---------------------------------------------------------------- Figure 3
l = rd(f"{R}/06_ml/loso_auc.tsv").set_index("held_out_study"); u = rd(f"{RB}/sts_score_auc.tsv").set_index("study"); o = l.sort_values("auc").index
DESC = dict(S02="powdery mildew, single-nucleus proxy", S04="powdery mildew, hybrid panel", S05="powdery mildew, Central Asian panel", S07="downy mildew", S09="downy mildew, leaf discs", S10="downy mildew", S12="cold, dormant buds", S13="cold, shoots", S16="powdery mildew, V. quinquangularis", S17="powdery mildew, V. pseudoreticulata")
fig = plt.figure(figsize=(W * .82, 3.2)); ax = fig.add_axes([.43, .20, .55, .77])
for i, s in enumerate(o):
    if i % 2 == 0: ax.axhspan(i - .5, i + .5, color=BAND, lw=0, zorder=0)
    ax.plot([l.auc[s], u.auc_sts_score[s]], [i, i], color=GRID, lw=2, zorder=1); ax.errorbar(l.auc[s], i, xerr=l.auc_sd[s], fmt="o", ms=5.5, color=PM, lw=1.1, capsize=2, zorder=3); ax.plot(u.auc_sts_score[s], i, "D", ms=4.8, mfc="white", mec=DM, mew=1.2, zorder=4 if abs(l.auc[s]-u.auc_sts_score[s])>.02 else 2)
m1, m2 = u.auc_classifier["weighted_mean"], u.auc_sts_score["weighted_mean"]; ax.axvline(.5, color=SUB, lw=.8, ls=(0, (4, 3))); ax.axvline(m1, color=PM, lw=.9, ls=":"); ax.axvline(m2, color=DM, lw=.9, ls=":")
ax.set_yticks(range(len(o))); ax.set_yticklabels([f"{lab(s)}  {DESC[s]} (n = {l.n_test[s]})" for s in o]); ax.tick_params(axis="y", length=0); ax.set_xlim(-.03, 1.06); ax.set_ylim(-.5, len(o) - .5); ax.set_xlabel("ROC-AUC in the held-out study")
fig.legend(handles=[Line2D([], [], marker="o", color=PM, ms=5.5, lw=1.1, label=f"100-gene classifier (weighted mean {m1:.2f})"), Line2D([], [], marker="D", mfc="white", mec=DM, ls="", ms=4.8, mew=1.2, label=f"Mean STS expression only (weighted mean {m2:.2f})")], loc="lower center", ncol=2, frameon=False, bbox_to_anchor=(.5, -.01)); save(fig, "Figure_3")

# ---------------------------------------------------------------- Figure 4
rk = rd(f"{R}/07_grn/final_candidate_ranking.tsv", index_col=0); tf = rk[rk.is_TF.astype(str) == "True"].sort_values("consensus", ascending=False); rank = tf.consensus.rank(ascending=False, method="min")
co = rd(f"{R}/07_grn/tf_sts_coexpression.tsv", index_col=0).median_r
t1 = list(tf[tf.n_pools == 2].index[:12]); t2 = list(tf[tf.n_pools == 1].index[:9]); t2 = [g for g in t2 if g != "Vitvi05g01733"][:8]; t3 = ["Vitvi05g01732", "Vitvi05g01733", "Vitvi07g00598", "Vitvi17g00581"]
NM = {"Vitvi01g01680": "WRKY03 = WRKY8", "Vitvi08g00793": "WRKY24 = WRKY33", "Vitvi07g01929": "NAC family", "Vitvi02g00704": "PLATZ family", "Vitvi19g00367": "Uncharacterised", "Vitvi07g01957": "Uncharacterised", "Vitvi02g00407": "Uncharacterised", "Vitvi17g00581": "TCP14"}
PUB = {"Vitvi05g01732": "B", "Vitvi01g01680": "R", "Vitvi08g00793": "A", "Vitvi05g01733": "A", "Vitvi07g00598": "A", "Vitvi17g00581": "R", "Vitvi14g01523": "C"}
AT = {"Vitvi01g01680": "AtWRKY75", "Vitvi08g00793": "AtWRKY33", "Vitvi12g00048": "AtWRKY71", "Vitvi04g00511": "AtWRKY40", "Vitvi05g00108": "AtbZIP53 (weak)", "Vitvi01g01038": "AtNAP", "Vitvi08g00107": "AtMYB105", "Vitvi08g01931": "AtHSFB3", "Vitvi11g00165": "AT5G56960", "Vitvi09g01122": "AtWRKY40", "Vitvi02g00704": "AT1G32700", "Vitvi14g01523": "AtWRKY75"}
bh = rd(f"{R}/09_motif_enrichment/grape_to_arabidopsis_besthit.tsv", index_col=0).arabidopsis_locus
SEQ = LinearSegmentedColormap.from_list("s", ["#eaf3fd", "#84b9f3", "#2370cd", "#0e3d7e"]); DIV = LinearSegmentedColormap.from_list("d", ["#b4530f", "#f2b48c", "#f1f1f1", "#84b9f3", "#1757ac"])
rows = [("Tier 1: two evidence streams", t1), ("Tier 2: ML importance only", t2), ("Published regulators outside Tier 1", t3)]
fig = plt.figure(figsize=(W, 6.2)); ax = fig.add_axes([.005, .085, .99, .90]); ax.axis("off"); N = sum(len(r[1]) for r in rows) + 3 * 1.05; ax.set_xlim(0, 100); ax.set_ylim(N + .1, -1.9)
CX = [(39, "Meta"), (46, "WGCNA"), (53, "ML"), (60, "Consensus"), (69, "Pooled\nlog$_2$FC"), (77, "r with\nSTS")]; y = 0
for X, t in CX: ax.text(X, -.35, t, ha="center", va="bottom", fontsize=7.5, linespacing=1.05)
for X, t in ((6, "Transcription factor"), (24, "VCost v4 gene"), (83, "Arabidopsis best hit")): ax.text(X, -.35, t, ha="left", va="bottom", fontsize=7.5)
ax.text(1, -.35, "Rank", ha="left", va="bottom", fontsize=7.5); ax.text(49.5, -1.45, "Evidence percentile (0–1)", ha="center", va="bottom", fontsize=7.5, color=SUB); ax.plot([36, 63], [-1.4, -1.4], color=SUB, lw=.6)
def cell(X, y, v, cm, vmin, vmax, f="{:.2f}", star=""):
    if pd.isna(v): ax.text(X, y + .5, "–", ha="center", va="center", fontsize=7.5, color=SUB); return
    z = (v - vmin) / (vmax - vmin); c = cm(np.clip(z, 0, 1)); L = .299 * c[0] + .587 * c[1] + .114 * c[2]; ax.add_patch(Rectangle((X - 3.35, y + .04), 6.7, .92, fc=c, lw=0)); ax.text(X, y + .5, f.format(v).replace("-", "−") + star, ha="center", va="center", fontsize=7.5, color="white" if L < .55 else INK)
for nm, gs in rows:
    ax.text(1, y + .62, nm, fontsize=8, fontweight="bold", va="center"); ax.plot([1, 99], [y + 1.02, y + 1.02], color=SUB, lw=.6); y += 1.05
    for g in gs:
        s = NM.get(g, rk.symbol.get(g)); r = rk.loc[g]; ax.text(3, y + .5, f"{int(rank[g])}" if g in rank.index else "–", ha="center", va="center", fontsize=7.5); ax.text(6, y + .5, s + (f" [{PUB[g]}]" if g in PUB else ""), va="center", fontsize=7.5, fontweight="bold" if g in PUB else "normal"); ax.text(24, y + .5, g, va="center", fontsize=7.5)
        for (X, _), c in zip(CX, ("meta", "wgcna", "ml", "consensus")): cell(X, y, r[c], SEQ, 0, 1)
        fd = eff.fdr.get(g, np.nan); cell(69, y, eff.beta.get(g, np.nan), DIV, -1.5, 1.5, star="*" if fd < .05 else ""); cell(77, y, co.get(g, np.nan), DIV, -.8, .8); ax.text(83, y + .5, AT.get(g, bh.get(g, "–") if isinstance(bh.get(g, "–"), str) else "–"), va="center", fontsize=7.5); y += 1
fig.text(.012, .05, "Meta, meta-analysis.   [A] published activator   [R] published repressor   [B] binds STS genes in vitro   [C] co-expression only   * FDR < 0.05   – not available", fontsize=6.9, color=INK); save(fig, "Figure_4")

# ---------------------------------------------------------------- Figure 5
fig = plt.figure(figsize=(W, 6.0)); mo = rd(f"{R}/09_motif_enrichment/motif_enrichment.tsv"); S = mo[mo.set == "STS_family"].set_index("motif"); U = mo[mo.set == "Robust_up"].set_index("motif"); o = ["MYB AC-element (ACCWACC)", "W-box extended (TTGACTT)", "W-box (TTGACY)", "MYB MBSI (CNGTTR)", "G-box (CACGTG)", "GCC-box ERF (AGCCGCC)", "TCP site-II (TGGGCY)", "TCP class-I (GGNCCC)"]
ax = fig.add_axes([.235, .665, .55, .285])
for i, k in enumerate(o):
    y = len(o) - 1 - i
    if i % 2 == 0: ax.axhspan(y - .5, y + .5, color=BAND, lw=0, zorder=0)
    v = [S.pct_bg[k], U.pct_set[k], S.pct_set[k]]; ax.plot([min(v), max(v)], [y, y], color="#c3ccd5", lw=1.6, zorder=1); ax.plot(v[0], y, "|", ms=9, mew=1.8, color=INK, zorder=2); ax.plot(v[1], y, "s", ms=4.6, color=PM, zorder=3); ax.plot(v[2], y, "o", ms=6, color=DM, zorder=4, mec="white", mew=.6)
    f = lambda q: f"FDR = {q:.3f}" if q >= .001 else "FDR = {}$\\times$10$^{{−{}}}$".format(*(lambda a: (a[0], int(a[1])))(f"{q:.1e}".split("e-")))
    ax.text(104, y, f(S.FDR[k]) if S.FDR[k] < .05 else "n.s.", va="center", fontsize=7.5)
ax.set_yticks(range(len(o))); ax.set_yticklabels(o[::-1]); ax.tick_params(axis="y", length=0); ax.set_xlim(-2, 102); ax.set_ylim(-.5, len(o) - .5); ax.set_xlabel("Promoters containing the element (%)"); ax.text(104, len(o) - .35, "STS enrichment", fontsize=7.5, va="bottom"); ax.text(-.425, 1.03, "A", transform=ax.transAxes, fontsize=10, fontweight="bold")
ax.legend(handles=[Line2D([], [], marker="o", color=DM, ls="", ms=6, label="STS (47)"), Line2D([], [], marker="s", color=PM, ls="", ms=4.6, label="Induced genes (726)"), Line2D([], [], marker="|", color=INK, ls="", ms=9, mew=1.8, label="Other promoters")], frameon=False, ncol=3, loc="lower left", bbox_to_anchor=(-.02, .98), columnspacing=1.2, handletextpad=.3)
go = rd(f"{R}/09_motif_enrichment/go_enrichment.tsv").sort_values("FDR"); ke = rd(f"{R}/09_motif_enrichment/kegg_enrichment.tsv").sort_values("FDR")
G = go[go.aspect.isin(["biological_process", "molecular_function"]) & (go.FDR < .05)]; print(G[["aspect", "name", "n_target", "FDR"]].to_string()); G = pd.concat([G[G.aspect == "biological_process"].head(6), G[G.aspect == "molecular_function"].head(6)]).sort_values("FDR").copy(); G["name"] = [f"{n} ({'BP' if a[0]=='b' else 'MF'})" for n, a in zip(G["name"], G.aspect)]
K = ke[ke.FDR < .05].head(12); print(len(ke[ke.FDR < .05]), "KEGG pathways FDR<.05")
G = G.set_axis([c if c != "name" else "nm" for c in G.columns], axis=1); K = K.set_axis([c if c != "name" else "nm" for c in K.columns], axis=1)
def dots2(ax, d, t, let, lx):
    d = d.iloc[::-1]; xv = -np.log10(d.FDR.values); ax.hlines(range(len(d)), 0, xv, color="#c3ccd5", lw=1); ax.scatter(xv, range(len(d)), s=10 + d.n_target.values * 2.2, color=PM, edgecolor="white", lw=.5, zorder=3); ax.set_yticks(range(len(d))); ax.set_yticklabels([x.replace("protein serine/threonine kinase activity", "Ser/Thr kinase activity").replace("phosphotransferase activity, alcohol group as acceptor", "phosphotransferase activity") for x in d.nm]); ax.set_xlim(0, xv.max() * 1.14); ax.set_ylim(-.7, len(d) - .3)
    ax.tick_params(axis="y", length=0); ax.set_xlabel("−log$_{10}$(FDR)"); ax.set_title(t, pad=4); ax.text(lx, 1.02, let, transform=ax.transAxes, fontsize=10, fontweight="bold")
ax = fig.add_axes([.30, .115, .19, .42]); dots2(ax, G, "GO terms", "B", -1.57); ax = fig.add_axes([.795, .115, .19, .42]); dots2(ax, K, "KEGG pathways", "C", -1.45)
fig.legend(handles=[Line2D([], [], marker="o", ls="", color=PM, mec="white", ms=np.sqrt(10 + k * 2.2), label=f"{k} genes") for k in (5, 20, 58)], loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(.5, .0)); save(fig, "Figure_5")

# ---------------------------------------------------------------- Figure 6
t6 = rd(f"{R}/08_figures/s06_gene_tpm.tsv", index_col=0); tp = [0, 12, 24, 48, 72]; fig, axs = plt.subplots(1, 2, figsize=(W, 2.9), sharey=True)
for ax, G6, let in ((axs[0], [("STS48", "Vitvi16g01484"), ("STS21", "Vitvi16g01464"), ("STS18", "Vitvi16g04541"), ("STS15", "Vitvi16g00991"), ("STS29", "Vitvi16g01470")], "A"), (axs[1], [("MYB15", "Vitvi05g01733"), ("WRKY24/33", "Vitvi08g00793"), ("TCP14 (repressor)", "Vitvi17g00581")], "B")):
    for i, (nm, g) in enumerate(G6):
        v = [np.log10(t6.loc[g, [c for c in t6.columns if c.startswith(f"S06BS{t:02d}")]].astype(float) + 1) for t in tp]; c = [PM, DM, CO, EL, SUB][i]
        ax.errorbar(np.array(tp) + (i - len(G6) / 2) * .8, [a.mean() for a in v], [a.std(ddof=1) for a in v], color=c, marker="os^Dv"[i], ms=4.5, lw=1.3, capsize=2, mec="white", mew=.5, label=nm)
    ax.set_xticks(tp); ax.set_xlabel("Hours after inoculation"); ax.grid(axis="y", color=GRID, lw=.5); ax.set_axisbelow(True); ax.legend(frameon=False, loc="upper right"); ax.text(-.12 if let == "A" else -.06, 1.04, let, transform=ax.transAxes, fontsize=10, fontweight="bold"); ax.set_ylim(0, 3.1)
axs[0].set_ylabel("log$_{10}$(TPM + 1), mean ± SD"); fig.subplots_adjust(left=.075, right=.985, bottom=.16, top=.90, wspace=.1); save(fig, "Figure_6")

# ---------------------------------------------------------------- Figure S5
fig = plt.figure(figsize=(W, 6.4)); r = rd(f"{RB}/refit_summary.tsv"); r = r[~r.refit.isin(["without_snRNA_proxy"])]; nmz = {"published": "All 13 studies (main analysis)", "hartung_knapp": "Hartung–Knapp test", "time_matched_controls": "Time-matched controls only", "rnaseq_only": "RNA-seq only"}
ax = fig.add_axes([.27, .47, .24, .48]); y = np.arange(len(r))[::-1]; ax.barh(y, r.robust_up, color="#b6d5f8", height=.7); ax.barh(y, r.shared_with_749, color=PM, height=.7)
for a, v, s in zip(y, r.robust_up, r.shared_with_749): ax.text(v + 30, a, f"{v:,}", va="center", fontsize=7)
ax.set_yticks(y); ax.set_yticklabels([nmz.get(k, k.replace("without_", "Without ")) for k in r.refit]); ax.tick_params(axis="y", length=0); ax.set_xlim(0, 2250); ax.set_xlabel("Induced genes (FDR < 0.05)"); ax.text(-1.1, 1.01, "A", transform=ax.transAxes, fontsize=10, fontweight="bold")
ax.legend(handles=[Rectangle((0, 0), 1, 1, fc=PM), Rectangle((0, 0), 1, 1, fc="#b6d5f8")], labels=["among the 749", "additional"], frameon=False, loc="lower right", bbox_to_anchor=(1.08, .0), fontsize=7)
c = rd(f"{RB}/motif_clustered.tsv"); ax = fig.add_axes([.64, .60, .345, .35]); cs = c[c.motif == "MYB AC-element"][["min_identity", "min_coverage", "n_clusters"]].values; X = np.arange(len(cs) + 1)
for m, co_, mk, k in (("MYB AC-element", PM, "o", o[0]), ("Extended W-box", DM, "s", o[1]), ("TCP class-I", CO, "^", o[7])):
    v = [S.pct_set[k]] + list(c[c.motif == m].pct_clusters); ax.plot(X, v, color=co_, marker=mk, ms=5, lw=1.2, label=m, mec="white", mew=.5); ax.axhline(S.pct_bg[k], color=co_, lw=.9, ls=(0, (4, 3)))
ax.set_xticks(X); ax.set_xticklabels(["47\ngenes"] + [f"{int(k[2])}\nclusters" for k in cs]); ax.set_ylim(30, 100); ax.set_ylabel("Promoters with element (%)"); ax.legend(frameon=False, ncol=3, loc="lower center", columnspacing=.8, handletextpad=.2, fontsize=6.6, bbox_to_anchor=(.46, .98)); ax.text(-.2, 1.03, "B", transform=ax.transAxes, fontsize=10, fontweight="bold")
w = rd(f"{RB}/baseline_within_study.tsv")
for i, s in enumerate(("S04", "S05")):
    ax = fig.add_axes([.075 + i * .245, .075, .19, .27]); d = w[w.study_id == s]; ax.plot(d.control, d.change, "o", ms=4.2, color=PM, mec="white", mew=.4); ax.axhline(0, color=SUB, lw=.8, ls=(0, (4, 3))); ax.set_xlim(0, 8); ax.set_ylim(-3, 8); ax.set_title(f"{s} ({len(d)} genotype × time cells)", fontsize=7.5); ax.set_xlabel("Control STS, log$_2$(TPM + 1)"); ax.text(.97, .96, f"r = {np.corrcoef(d.control, d.change)[0,1]:.2f}".replace("-", "−"), transform=ax.transAxes, ha="right", va="top", fontsize=7.5)
    if i == 0: ax.set_ylabel("log$_2$ change, STS family"); ax.text(-.3, 1.1, "C", transform=ax.transAxes, fontsize=10, fontweight="bold")
z = rd(f"{RB}/ranking_sensitivity.tsv", index_col=0); z = z.iloc[:7]; cols = ["published", "stronger_weight(k/3)", "missing_stream_as_zero", "without_meta", "all_genes_meta_z_x_ML", "no_multiplicity_weight(mean)"]; cl = ["Main", "k/3", "Zero", "No\nmeta", "Meta\n+ ML", "Mean"]
ax = fig.add_axes([.70, .075, .285, .27]); ax.axis("off"); ax.set_xlim(0, len(cols)); ax.set_ylim(len(z), -.05); ax.text(-1.25, -.75, "D", fontsize=10, fontweight="bold")
for j, k in enumerate(cl): ax.text(j + .5, -.12, k, ha="center", va="bottom", fontsize=6.3)
for i, (g, rr) in enumerate(z.iterrows()):
    ax.text(-.08, i + .5, rr.symbol.replace(" (Vitvi07g01929)", " family"), ha="right", va="center", fontsize=7)
    for j, k in enumerate(cols): v = rr[k]; cc = SEQ(1 - min(np.log10(v) / 2.3, 1)); ax.add_patch(Rectangle((j + .03, i + .04), .94, .92, fc=cc, lw=0)); ax.text(j + .5, i + .5, f"{int(v)}", ha="center", va="center", fontsize=7, color="white" if .299 * cc[0] + .587 * cc[1] + .114 * cc[2] < .55 else INK)
save(fig, "Figure_S5")
