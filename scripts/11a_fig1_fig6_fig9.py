#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Fig 5 (TF ranking), Fig 1 (PRISMA flow + cohort composition), Fig 8 (funnel/Egger).
Nature/Science-inspired, blue palette, hatched textures."""
import os, glob
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Wedge, Patch, Rectangle
import statsmodels.api as sm

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9,
    "axes.linewidth": 0.9, "axes.edgecolor": "#33475b",
    "axes.labelcolor": "#1f3b57", "xtick.color": "#33475b", "ytick.color": "#33475b",
    "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "ps.fonttype": 42,
})
NAVY="#16324f"; BLUE="#2f6fb0"; MID="#6fa8d6"; LIGHT="#b9d6ee"; PALE="#e7f1f9"
ACCENT="#c8801e"; GREY="#7d8ea1"

BASE="."
FIG=f"{BASE}/results/08_figures"
os.makedirs(FIG, exist_ok=True)

# ============================================================ Fig 6
rk=pd.read_csv(f"{BASE}/results/07_grn/final_candidate_ranking.tsv",sep="\t")
rk=rk.rename(columns={rk.columns[0]:"gene_id"})
allrk=rk.copy()
rk=rk[rk["is_TF"]==True].copy()
rk["symbol"]=rk["symbol"].fillna("").replace("",np.nan)
rk=rk.sort_values("consensus",ascending=False)
top=rk.head(12)
# published regulators, by VCost v4 id (grapevine WRKY names are not unique):
#   Vitvi01g01680 = VviWRKY03 (Vannozzi 2018) = VvWRKY8 (Jiang 2019, Mu 2023), STS repressor
#   Vitvi08g00793 = VviWRKY24 (Vannozzi 2018) = VvWRKY33 (Merz 2015; VqWRKY33, Liu 2023)
KNOWN_ACT={"Vitvi07g00598","Vitvi05g01733","Vitvi08g00793","Vitvi04g00464"}
KNOWN_REP={"Vitvi01g01680","Vitvi17g00581"}
ALIAS={"Vitvi01g01680":"WRKY03 = WRKY8","Vitvi08g00793":"WRKY24 = WRKY33"}
anchors=["Vitvi07g00598","Vitvi05g01733"]
extra=rk[rk["gene_id"].isin(anchors) & ~rk["gene_id"].isin(top["gene_id"])]
tcp=allrk[allrk["gene_id"]=="Vitvi17g00581"]  # VviTCP14: no TCP descriptor, hence not in the TF annotation
rk=(pd.concat([top,extra,tcp]).drop_duplicates("gene_id")
      .sort_values("consensus",ascending=False).iloc[::-1])
def kind(g):
    if g in KNOWN_REP: return "rep"
    if g in KNOWN_ACT: return "act"
    return "nov"
kk=[kind(g) for g in rk["gene_id"]]
rk["symbol"]=[ALIAS.get(g,s) for g,s in zip(rk["gene_id"],rk["symbol"])]
cmap={"nov":BLUE,"act":NAVY,"rep":"#0d2236"}
hmap={"nov":"//","act":"","rep":"xx"}
labels=[f"{s}  ({g})" if isinstance(s,str) and s else f"(unnamed)  ({g})"
        for s,g in zip(rk["symbol"],rk["gene_id"])]
fig,ax=plt.subplots(figsize=(8.0,0.40*len(rk)+1.7))
y=np.arange(len(rk))
bars=ax.barh(y,rk["consensus"],color=[cmap[k] for k in kk],
             edgecolor=NAVY,linewidth=0.7,height=0.66)
for b,k in zip(bars,kk):
    b.set_hatch(hmap[k]); b.set_edgecolor(NAVY)
for yi,v in zip(y,rk["consensus"]):
    ax.text(v+0.012,yi,f"{v:.2f}",va="center",fontsize=8,color=NAVY)
ax.set_yticks(y); ax.set_yticklabels(labels,fontsize=8.6)
ax.set_xlim(0,1.08); ax.set_ylim(-0.7,len(rk)-0.2)
ax.set_xlabel("Consensus score (mean of scaled meta-analysis, WGCNA and ML evidence)")
ax.grid(axis="x",color="#d6e2ee",lw=0.7,zorder=0); ax.set_axisbelow(True)
for ym in y[1::2]: ax.axhspan(ym-0.5,ym+0.5,color=PALE,zorder=0)
leg=[Patch(facecolor=BLUE,edgecolor=NAVY,hatch="//",label="Novel candidate (this study)"),
     Patch(facecolor=NAVY,edgecolor=NAVY,label="Published activator"),
     Patch(facecolor="#0d2236",edgecolor=NAVY,hatch="xx",label="Published repressor")]
ax.legend(handles=leg,fontsize=8,frameon=False,ncol=3,loc="upper center",
          bbox_to_anchor=(0.5,-0.13),columnspacing=1.4,handlelength=1.6)
fig.tight_layout()
fig.savefig(f"{FIG}/fig6_tf_ranking.pdf",bbox_inches="tight")
fig.savefig(f"{FIG}/fig6_tf_ranking.png",dpi=300,bbox_inches="tight")
plt.close(fig)

# ============================================================ Fig 1 (study flow)
fig=plt.figure(figsize=(14.0,7.2))
gs=fig.add_gridspec(1,2,width_ratios=[1.30,1.0],wspace=0.08)
ax=fig.add_subplot(gs[0,0]); ax.axis("off"); ax.set_xlim(0,12); ax.set_ylim(0,10)
def box(x,y,w,h,text,fc=PALE,ec=NAVY,lw=1.3,fs=8.4,bold=False,color=NAVY,ls=1.45):
    p=FancyBboxPatch((x,y),w,h,boxstyle="round,pad=0.02,rounding_size=0.10",
                     fc=fc,ec=ec,lw=lw,zorder=2)
    ax.add_patch(p)
    ax.text(x+w/2,y+h/2,text,ha="center",va="center",fontsize=fs,color=color,
            fontweight="bold" if bold else "normal",zorder=3,linespacing=ls)
def arrow(x1,y1,x2,y2):
    ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle="-|>",
                 mutation_scale=15,lw=1.4,color=BLUE,zorder=1))
def chip(x,y,label,hatch):
    """small texture marker so hatches never sit behind text"""
    ax.add_patch(Rectangle((x,y),0.28,0.28,facecolor="white",edgecolor=GREY,
                 lw=0.8,hatch=hatch,zorder=3))
    ax.text(x+0.42,y+0.14,label,ha="left",va="center",fontsize=7.3,
            color="#33424f",zorder=3,linespacing=1.35)

# top: audited records -> unified reprocessing
box(1.9,8.70,8.2,1.10,"Records identified and audited\nn = 17 grapevine stress / elicitor transcriptomic studies",bold=True,fs=8.5)
box(2.0,6.80,8.0,1.15,"Re-processed under a unified VCost v4 framework\nRNA-seq: Salmon + tximport   ·   microarrays: platform-specific limma",fs=7.9)

# left: included
box(0.2,3.55,5.4,2.45,
    "INCLUDED in primary analysis (n = 13)\n\n"
    "10 RNA-seq studies (467 samples)\n3 microarray studies (54 samples)\n"
    "521 samples · 35,448 genes",fc="#dcebf8",bold=True,fs=8.6)
# left: S02 caveat (clean white card; hatch shown as a chip only)
box(0.2,0.65,5.4,2.25,"",fc="white",ec=MID,lw=1.2)
ax.text(0.45,2.55,"S02 included with caveat",fontsize=8.4,fontweight="bold",color=NAVY,zorder=3)
chip(0.45,1.40,"10x snRNA-seq used as a truncated bulk proxy\n(first 8M R2 reads per run); LOSO AUC = 0.84","//")

# right: excluded container (no hatch behind any text)
ax.add_patch(FancyBboxPatch((6.0,0.65),5.8,5.35,boxstyle="round,pad=0.02,rounding_size=0.10",
             fc="white",ec=GREY,lw=1.3,zorder=2))
ax.add_patch(FancyBboxPatch((6.0,5.33),5.8,0.67,boxstyle="round,pad=0.02,rounding_size=0.10",
             fc="#e9eef3",ec=GREY,lw=1.2,zorder=2))
ax.text(8.9,5.665,"NOT included in primary analysis (n = 4)",ha="center",va="center",
        fontsize=8.7,fontweight="bold",color=NAVY,zorder=3)
rows=[("S06 · constitutive defence, resistant V. piasezkii\n(effect reversal) — analysed separately (Fig. 8)","...."),
      ("S14 · 3\u2032-DGE tag-seq — <2% quasi-mapping","...."),
      ("S03 · single-cell study — no public records yet","...."),
      ("S15 · no public accession; literature corroboration","....")]
ry=4.55
for label,h in rows:
    ax.add_patch(FancyBboxPatch((6.20,ry-0.40),5.40,0.80,boxstyle="round,pad=0.02,rounding_size=0.08",
                 fc="#f7f9fb",ec="#c3ced8",lw=0.9,zorder=2))
    ax.add_patch(Rectangle((6.40,ry-0.07),0.22,0.22,facecolor="white",edgecolor=GREY,
                 lw=0.7,hatch=h,zorder=3))
    ax.text(6.78,ry,label,ha="left",va="center",fontsize=7.0,color="#33424f",
            zorder=3,linespacing=1.4)
    ry-=0.95

arrow(6.0,8.70,6.0,7.95)
arrow(4.5,6.80,2.9,6.00)
arrow(8.0,6.80,8.9,6.00)
ax.set_title("A",fontsize=13,color=NAVY,fontweight="bold",loc="left",pad=6)

ax2=fig.add_subplot(gs[0,1]); ax2.axis("off")
ax2.set_xlim(0,10.6); ax2.set_ylim(0,10)
ax2.set_title("B",fontsize=13,color=NAVY,fontweight="bold",loc="left",pad=6)
# donut (equal-aspect inset axes keeps the ring a perfect circle)
frac=467/521*360
dax=ax2.inset_axes([1.62/10.6, 6.72/10.0, 2.76/10.6, 2.76/10.0])
dax.axis("off"); dax.set_xlim(-1.5,1.5); dax.set_ylim(-1.5,1.5); dax.set_aspect("equal")
dax.add_patch(Wedge((0,0),1.5,0,360,width=0.62,facecolor=LIGHT,edgecolor="white",lw=1.5))
dax.add_patch(Wedge((0,0),1.5,90,90-frac,width=0.62,facecolor=BLUE,edgecolor="white",lw=1.5))
dax.text(0,0.20,"467",ha="center",va="center",fontsize=15,fontweight="bold",color=NAVY)
dax.text(0,-0.55,"RNA-seq",ha="center",va="center",fontsize=8.8,color=NAVY)
# legend dots use point-sized markers so they stay round under any axes aspect
ax2.scatter([6.3],[8.65],s=120,facecolor=BLUE,edgecolor="none",zorder=4)
ax2.text(6.65,8.65,"RNA-seq  467 (89.6%)",va="center",fontsize=8.8)
ax2.scatter([6.3],[7.95],s=120,facecolor=LIGHT,edgecolor="white",linewidth=0.6,zorder=4)
ax2.text(6.65,7.95,"Microarray  54 (10.4%)",va="center",fontsize=8.8)
# stacked bar
cats=[("Powdery mildew",313,BLUE,""),("Downy mildew",106,MID,"//"),
      ("Cold / dormancy",72,LIGHT,".."),("Elicitor (CD/MeJA)",24,"#9db8d2","xx"),
      ("UV-C",6,GREY,"///")]
x0=0.6; y0=5.4; wfull=8.8; h=0.62; total=521; xc=x0
for name,n,c,ht in cats:
    w=wfull*n/total
    ax2.add_patch(Rectangle((xc,y0),w,h,facecolor=c,edgecolor="white",lw=1.0,hatch=ht))
    if w>0.85:
        ax2.text(xc+w/2,y0+h/2,str(n),ha="center",va="center",fontsize=8.8,
                 color="white" if c in (BLUE,MID,GREY) else NAVY,fontweight="bold")
    xc+=w
ax2.text(x0,y0+h+0.28,"Samples by stress / elicitor class",fontsize=9.2,color=NAVY,fontweight="bold")
yl=4.55
for name,n,c,ht in cats:
    ax2.add_patch(Rectangle((x0,yl-0.15),0.38,0.30,facecolor=c,edgecolor=NAVY,lw=0.5,hatch=ht))
    ax2.text(x0+0.58,yl,f"{name} (n = {n})",va="center",fontsize=8.7); yl-=0.50
ax2.text(x0,1.85,"Species coverage",fontsize=9.2,fontweight="bold",color=NAVY)
for i,(t,) in enumerate([("V. vinifera cultivars and hybrid panel (S04)",),
                         ("V. quinquangularis Shang-24 (n = 18)",),
                         ("V. pseudoreticulata Hunan-1 (n = 18)",),
                         ("V. amurensis x V. vinifera background (S12)",)]):
    ax2.text(x0,1.42-i*0.40,"\u2022  "+t,fontsize=7.8,color="#44566b")
fig.savefig(f"{FIG}/fig1_study_flow.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{FIG}/fig1_study_flow.pdf",bbox_inches="tight")
plt.close(fig)

# ============================================================ Fig 8 (funnel/Egger)
deg=pd.read_csv(f"{BASE}/results/04_meta/all_studies_deg.tsv",sep="\t").assign(platform="rnaseq")
for s in ["S01","S08","S11"]:
    f=glob.glob(f"{BASE}/results/04_microarray/{s}/{s}_deg.tsv")[0]
    d=pd.read_csv(f,sep="\t").assign(platform="array")
    deg=pd.concat([deg,d],ignore_index=True)
genes={"STS48":"Vitvi16g01484","STS21":"Vitvi16g01464",
       "MYB15":"Vitvi05g01733","WRKY24":"Vitvi08g00793"}
fig,axes=plt.subplots(2,2,figsize=(9.4,7.6))
XL=8.0
for i,(ax,(sym,gid)) in enumerate(zip(axes.flat,genes.items())):
    d=deg[deg["gene_id"]==gid].copy()
    ok=np.isfinite(d["log2fc"])&np.isfinite(d["lfcse"])&(d["lfcse"]>0)
    d=d[ok]; yi=d["log2fc"].values; sei=d["lfcse"].values; prec=1/sei
    m=sm.OLS(yi/sei, sm.add_constant(prec)).fit()
    b0,b1=m.params; p_int=m.pvalues[0]
    ymax=max(prec.max()*1.18,0.6)
    yy=np.linspace(0.15,ymax,300)
    ax.fill_betweenx(yy,-1.96/yy,1.96/yy,color=LIGHT,alpha=0.35,zorder=0,label="Pseudo 95% CI")
    ax.plot(1.96/yy,yy,color=MID,lw=1.0); ax.plot(-1.96/yy,yy,color=MID,lw=1.0)
    ax.axvline(0,color=GREY,lw=0.9,ls="--")
    ax.plot(b1+b0/yy, yy, color=ACCENT, lw=1.6, zorder=2, label="Egger regression")
    for plat,mk,cc in [("rnaseq","o",BLUE),("array","s",ACCENT)]:
        dd=d[d["platform"]==plat]
        lab=("RNA-seq (k = %d)" if plat=="rnaseq" else "Microarray (k = %d)") % len(dd)
        ax.scatter(dd["log2fc"],1/dd["lfcse"],s=52,marker=mk,color=cc,
                   edgecolor="white",lw=0.9,zorder=3,label=lab)
    ax.set_title(f"{chr(65+i)}   {sym}   k = {len(d)}; Egger intercept p = {p_int:.2f}",
                 fontsize=9.8,color=NAVY,loc="left",fontweight="bold")
    ax.set_xlim(-XL,XL); ax.set_ylim(0,ymax)
    ax.grid(color="#e2ebf4",lw=0.6); ax.set_axisbelow(True)
axes[1,0].set_xlabel("log2 fold change (stress vs control)")
axes[1,1].set_xlabel("log2 fold change (stress vs control)")
axes[0,0].set_ylabel("Precision (1 / SE)"); axes[1,0].set_ylabel("Precision (1 / SE)")
axes[0,0].legend(fontsize=7.0,frameon=False,loc="upper left")
fig.tight_layout()
fig.savefig(f"{FIG}/fig9_funnel_egger.png",dpi=300,bbox_inches="tight")
fig.savefig(f"{FIG}/fig9_funnel_egger.pdf",bbox_inches="tight")
plt.close(fig)
print("ALL EXTRA FIGURES SAVED")