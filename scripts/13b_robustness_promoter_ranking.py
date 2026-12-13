#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""13b_robustness_promoter_ranking.py
Robustness checks that do not involve the meta-analytic model.
 (a) promoter motifs: one representative per cluster of similar STS promoters, GC-matched random
     promoter sets, and comparison with other large tandem gene arrays
 (b) consensus ranking of transcription factors under alternative scoring rules
 (c) enrichment of published STS regulators among the TFs most co-expressed with STS
 (d) LOSO classifier vs a single-feature baseline (mean within-study z-score of the STS genes)
Outputs: results/13_robustness/{motif_clustered,motif_gc_matched,motif_tandem_arrays,
         ranking_sensitivity,regulator_recovery,sts_score_auc}.tsv
"""
import os, re, csv, subprocess, tempfile
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, hypergeom
from sklearn.metrics import roc_auc_score
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = "results/13_robustness"; os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(1)

# ------------------------------------------------------------ promoters
prom, cur = {}, None
for line in open("resources/catalogue/v4.3_on_40X_ref_promoters_standard.fasta"):
    if line[0] == ">": cur = line[1:].split("_promoter")[0]; prom[cur] = []
    else: prom[cur].append(line.strip().upper())
prom = {g: "".join(v) for g, v in prom.items()}
sym = pd.read_csv("resources/catalogue/gene_symbol_unified.tsv", sep="\t").dropna()
sts = sorted(set(sym.loc[sym.symbol.str.match(r"STS\d+"), "gene_id"]) & set(prom))
MOT = {"MYB AC-element": r"ACC[AT]ACC|GGT[AT]GGT", "Extended W-box": r"TTGACTT|AAGTCAA",
       "TCP class-I": r"GG[ACGT]CCC|GGG[ACGT]CC"}
genes = np.array(sorted(prom)); ix = {g: i for i, g in enumerate(genes)}
H = {m: np.array([bool(re.search(p, prom[g])) for g in genes]) for m, p in MOT.items()}
issts = np.isin(genes, sts)

# clusters: single linkage on blastn hits between STS promoters
with tempfile.TemporaryDirectory() as td:
    fa = f"{td}/s.fa"; open(fa, "w").write("".join(f">{g}\n{prom[g]}\n" for g in sts))
    subprocess.run(["makeblastdb", "-in", fa, "-dbtype", "nucl"], check=True, stdout=subprocess.DEVNULL)
    hits = subprocess.run(["blastn", "-task", "blastn", "-query", fa, "-db", fa, "-evalue", "1e-10", "-dust", "no", "-strand", "plus",
        "-outfmt", "6 qseqid sseqid pident length qstart qend"], check=True, capture_output=True, text=True).stdout
cov = {}
for l in hits.splitlines():
    q, s, pid, _, a, b = l.split("\t")
    if q != s: cov.setdefault((q, s, ), []).append((float(pid), int(a), int(b)))
def coverage(pair, idmin):
    v = np.zeros(3001, bool)
    for pid, a, b in cov.get(pair, []):
        if pid >= idmin: v[a:b+1] = True
    return v.sum() / len(prom[pair[0]])
rows = []
for idmin, cmin in ((90, .5), (80, .5), (80, .3), (80, .2)):
    par = {g: g for g in sts}
    def f(x):
        while par[x] != x: x = par[x]
        return x
    for i, a in enumerate(sts):
        for b in sts[i+1:]:
            if max(coverage((a, b), idmin), coverage((b, a), idmin)) >= cmin: par[f(a)] = f(b)
    cl = pd.Series({g: f(g) for g in sts}); n = cl.nunique()
    for m in MOT:
        h = pd.Series(H[m][[ix[g] for g in sts]], index=sts).astype(float)
        frac = h.groupby(cl).mean()                       # each cluster has weight 1
        reps = [rng.random(n) < frac.values for _ in range(2000)]   # random member per cluster
        bg = H[m][~issts]; ps = []; ors = []
        for k in np.unique([r.sum() for r in reps]): pass
        for r in reps:
            o, p = fisher_exact([[r.sum(), n - r.sum()], [bg.sum(), (~bg).sum()]], alternative="greater"); ps.append(p); ors.append(o)
        rows.append(dict(min_identity=idmin, min_coverage=cmin, n_clusters=n, largest_cluster=cl.value_counts().max(), motif=m,
                         pct_clusters=100 * frac.mean(), pct_background=100 * bg.mean(), OR_median=np.median(ors), p_median=np.median(ps), p_95=np.quantile(ps, .95)))
t = pd.DataFrame(rows); t.to_csv(f"{OUT}/motif_clustered.tsv", sep="\t", index=False); print(t.round(4).to_string())

# GC-matched random sets
gc = np.array([(prom[g].count("G") + prom[g].count("C")) / max(1, len(prom[g])) for g in genes])
bins = np.digitize(gc, np.quantile(gc, np.linspace(0, 1, 51)[1:-1])); pool = {b: np.where((bins == b) & ~issts)[0] for b in range(50)}
sb = bins[issts]; N = 20000
sets = np.stack([rng.choice(pool[b], N) for b in sb], 1)
rows = [dict(motif=m, sts_pct=100 * H[m][issts].mean(), gc_matched_mean_pct=100 * H[m][sets].mean(),
             gc_matched_max_pct=100 * H[m][sets].mean(1).max(), p_enriched=(1 + (H[m][sets].sum(1) >= H[m][issts].sum()).sum()) / (N + 1),
             p_depleted=(1 + (H[m][sets].sum(1) <= H[m][issts].sum()).sum()) / (N + 1)) for m in MOT]
t = pd.DataFrame(rows); t["sts_gc"] = gc[issts].mean(); t["all_gc"] = gc.mean(); t.to_csv(f"{OUT}/motif_gc_matched.tsv", sep="\t", index=False); print(t.round(5).to_string())

# tandem arrays: proteins with the same best Arabidopsis hit, consecutive members < 200 kb apart on one chromosome
bh = pd.read_csv("results/09_motif_enrichment/grape_to_arabidopsis_besthit.tsv", sep="\t"); print(bh.head(2).to_string())
pos = {}
for l in open("resources/catalogue/v4_3_just_ref.gff3"):
    c = l.split("\t")
    if len(c) > 8 and c[2] == "gene":
        m = re.search(r"ID=([^;\s]+)", c[8]); pos[m[1].split("_")[0] if m else ""] = (c[0], int(c[3]))
gcol = bh.columns[0]; acol = [c for c in bh.columns if "locus" in c.lower() or "at" in c.lower()[:2]]
acol = acol[0] if acol else bh.columns[1]
bh = bh[bh[gcol].isin(pos) & bh[gcol].isin(prom)].copy(); bh["chr"] = [pos[g][0] for g in bh[gcol]]; bh["p"] = [pos[g][1] for g in bh[gcol]]
arr = []
for (a, c), d in bh.groupby([acol, "chr"]):
    d = d.sort_values("p"); grp = (d.p.diff() > 200000).cumsum()
    for _, e in d.groupby(grp):
        if len(e) >= 10: arr.append(dict(arabidopsis_hit=a, chr=c, n=len(e), n_sts=e[gcol].isin(sts).sum(), start=e.p.min(), end=e.p.max(), **{m: 100 * H[m][[ix[g] for g in e[gcol]]].mean() for m in MOT}))
t = pd.DataFrame(arr).sort_values("MYB AC-element", ascending=False); t.to_csv(f"{OUT}/motif_tandem_arrays.tsv", sep="\t", index=False)
print(len(t), "arrays"); print(t.head(12).round(1).to_string()); print(t[list(MOT)].describe().round(1).to_string())

# ------------------------------------------------------------ ranking sensitivity
rk = pd.read_csv("results/07_grn/final_candidate_ranking.tsv", sep="\t", index_col=0)
eff = pd.read_csv("results/04_meta/meta_effects.tsv", sep="\t", index_col=0)
P = rk[["meta", "wgcna", "ml"]]; tf = rk.is_TF.astype(str).eq("True")
allmeta = eff.zval.rank(pct=True).reindex(rk.index)                      # every tested gene, ranked by z
S = {"published": rk.consensus, "no_multiplicity_weight(mean)": P.mean(axis=1), "stronger_weight(k/3)": P.mean(axis=1) * P.notna().sum(axis=1) / 3,
     "missing_stream_as_zero": P.fillna(0).mean(axis=1), "without_ML": P[["meta", "wgcna"]].mean(axis=1) * (.5 + .25 * P[["meta", "wgcna"]].notna().sum(axis=1)),
     "without_meta": P[["wgcna", "ml"]].mean(axis=1) * (.5 + .25 * P[["wgcna", "ml"]].notna().sum(axis=1)),
     "all_genes_meta_z_x_ML": (allmeta.fillna(0) + P.ml.fillna(0)) / 2}
R = pd.DataFrame({k: v[tf].rank(ascending=False, method="min") for k, v in S.items()})
name = {"Vitvi01g01680": "WRKY03/8", "Vitvi08g00793": "WRKY24/33", "Vitvi07g01929": "NAC (Vitvi07g01929)", "Vitvi12g00048": "WRKY35", "Vitvi04g00511": "WRKY08",
        "Vitvi05g00108": "bZIP14", "Vitvi01g01038": "NAC26", "Vitvi08g00107": "MYB167", "Vitvi08g01931": "HSFB3", "Vitvi11g00165": "bHLH045", "Vitvi09g01122": "WRKY28",
        "Vitvi02g00704": "PLATZ", "Vitvi05g01733": "MYB15", "Vitvi07g00598": "MYB14"}
T = R.loc[list(name)].copy(); T.insert(0, "symbol", [name[g] for g in T.index]); T.loc["n_TF_ranked"] = ["(n)"] + list(R.notna().sum())
T.to_csv(f"{OUT}/ranking_sensitivity.tsv", sep="\t"); print(T.to_string())

# ------------------------------------------------------------ published regulators
co = pd.read_csv("results/07_grn/tf_sts_coexpression.tsv", sep="\t", index_col=0); r = co.median_r
KN = {"Vitvi07g00598": "MYB14", "Vitvi05g01733": "MYB15", "Vitvi05g01732": "MYB13", "Vitvi01g01680": "WRKY03/8", "Vitvi08g00793": "WRKY24/33", "Vitvi14g01523": "WRKY43",
      "Vitvi17g00556": "WRKY53", "Vitvi04g00464": "HY5", "Vitvi11g01287": "GT3", "Vitvi17g00581": "TCP14"}
k = pd.DataFrame({"regulator": KN}); k["median_r"] = r.reindex(k.index); k["rank"] = r.rank(ascending=False).reindex(k.index); k["n"] = len(r)
k["consensus_rank"] = rk.consensus[tf].rank(ascending=False).reindex(k.index); k["meta_beta"] = eff.beta.reindex(k.index); k["meta_fdr"] = eff.fdr.reindex(k.index)
o = k.dropna(subset=["median_r"]); u = mannwhitneyu(r[o.index], r[~r.index.isin(o.index)], alternative="greater")
auc = u.statistic / (len(o) * (len(r) - len(o))); top = int((o["rank"] <= 20).sum())
k["all_known_AUC"] = auc; k["wilcoxon_p"] = u.pvalue; k["n_top20"] = top; k["hypergeom_p_top20"] = hypergeom.sf(top - 1, len(r), len(o), 20)
k.to_csv(f"{OUT}/regulator_recovery.tsv", sep="\t", index_label="gene_id"); print(k.round(5).to_string())

# ------------------------------------------------------------ STS score as classifier
tpm = pd.read_csv("results/03_matrix/gene_tpm.tsv", sep="\t", index_col=0); sp = pd.read_csv("config/samplesheet.clean.tsv", sep="\t").set_index("run")
L = np.log2(tpm + 1); a = []; lo = pd.read_csv("results/06_ml/loso_auc.tsv", sep="\t").set_index("held_out_study")
for s, d in sp.groupby("study_id"):
    x = L.loc[[g for g in sts if g in L.index], d.index]; z = x.sub(x.mean(1), axis=0).div(x.std(1) + 1e-6, axis=0).mean()
    a.append(dict(study=s, n=len(d), auc_sts_score=roc_auc_score(d.group.eq("treatment"), z), auc_classifier=lo.auc.get(s)))
a = pd.DataFrame(a); a.loc[len(a)] = ["weighted_mean", a.n.sum(), np.average(a.auc_sts_score, weights=a.n), np.average(a.auc_classifier, weights=a.n)]
a.to_csv(f"{OUT}/sts_score_auc.tsv", sep="\t", index=False); print(a.round(3).to_string())
