#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
08_grn_prediction.py
--------------------
Consensus ranking of the three evidence streams and the candidate-STS network.
  stream A: meta-analysis, robustly up-regulated genes  (results/04_meta/meta_robust_up.tsv, beta)
  stream B: WGCNA STS-module membership                 (results/05_wgcna/sts_module_hub_genes.tsv, |kME|)
  stream C: ML feature ranking                          (results/06_ml/ml_feature_ranking.tsv)
Each stream is converted to a percentile rank (0-1); consensus = mean of the
available ranks x (0.5 + 0.25 k), where k is the number of streams supporting the gene.

Network edges: (1) co-expression between the top-80 candidates and all STS genes,
|r| > 0.6 on within-study z-scores; (2) curated literature edges
(resources/ref/known_regulation_edges.tsv; regulators given as VCost v4 ids because
published grapevine WRKY names are not unique, see the file). Nodes exist only through edges.
Outputs: results/07_grn/final_candidate_ranking.tsv,
         results/07_grn/stilbene_regulatory_network.graphml (for Cytoscape),
         results/07_grn/tf_sts_coexpression.tsv (TF-STS correlation summary)
"""
import argparse, os
import numpy as np
import pandas as pd
import networkx as nx
import yaml

# always run from the repository root
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

def load_candidates(cfg):
    pools = {}
    pA = f"{cfg['paths']['meta_dir']}/meta_robust_up.tsv"
    if os.path.exists(pA):
        pools["meta"] = pd.read_csv(pA, sep="\t").set_index("gene_id")["beta"]
    pB = f"{cfg['paths']['wgcna_dir']}/sts_module_hub_genes.tsv"
    if os.path.exists(pB):
        d = pd.read_csv(pB, sep="\t")
        pools["wgcna"] = d.set_index("gene_id")["kME_target"]
    pC = f"{cfg['paths']['ml_dir']}/ml_feature_ranking.tsv"
    if os.path.exists(pC):
        pools["ml"] = pd.read_csv(pC, sep="\t", index_col=0)["ml_score"]
    return pools

def rank_consensus(pools):
    """Percentile rank per stream; consensus = mean rank x multiplicity weight
    (0.75 for one stream, 1.0 for two, 1.25 for three)."""
    rank_tbl = pd.DataFrame(index=pd.Index(set().union(*[s.index for s in pools.values()])))
    for name, s in pools.items():
        r = s.rank(pct=True)
        rank_tbl[name] = r.reindex(rank_tbl.index)
    pool_cols = [k for k in ["meta", "wgcna", "ml"] if k in rank_tbl]
    rank_tbl["n_pools"] = rank_tbl[pool_cols].notna().sum(axis=1)
    rank_tbl["consensus"] = (rank_tbl[pool_cols].mean(axis=1, skipna=True)
                             * (0.5 + 0.25 * rank_tbl["n_pools"]))
    # ties broken by gene id so that the order (and the top-N network candidates) is deterministic
    rank_tbl = rank_tbl.sort_index().sort_values("consensus", ascending=False, kind="mergesort")
    return rank_tbl

def annotate_tf(rank_tbl, tf_file):
    """Flag transcription factors (descriptor-based annotation, scripts/setup/build_tf_annotation.py)."""
    if os.path.exists(tf_file):
        tf = pd.read_csv(tf_file, sep="\t")
        tf_genes = set(tf.iloc[:, 0].astype(str))
        rank_tbl["is_TF"] = rank_tbl.index.astype(str).isin(tf_genes)
    else:
        rank_tbl["is_TF"] = np.nan
        print("[WARN] TF annotation not found; is_TF left empty")
    return rank_tbl

def build_network(rank_tbl, tpm_file, samp_file, sym_file, known_edges, out_dir):
    """Candidate -> STS network: within-study z-score co-expression edges plus
    curated literature edges (symbols resolved to VCost v4 gene ids)."""
    G = nx.DiGraph()
    sym = pd.read_csv(sym_file, sep="\t").dropna()
    s2g = dict(zip(sym["symbol"], sym["gene_id"]))
    sts_ids = sorted(set(sym.loc[sym["symbol"].str.match(r"STS\d+"), "gene_id"]))

    tpm = pd.read_csv(tpm_file, sep="\t", index_col=0)
    logx = np.log2(tpm + 1)
    samp = pd.read_csv(samp_file, sep="\t").set_index("run")
    samp = samp.loc[[r for r in samp.index if r in logx.columns]]
    z = logx[samp.index].copy()
    for st, grp in samp.groupby("study_id"):
        if len(grp) < 3:
            continue
        cols = grp.index
        z[cols] = (logx[cols].sub(logx[cols].mean(axis=1), axis=0)
                   .div(logx[cols].std(axis=1).fillna(0) + 1e-6, axis=0))
    z = z.fillna(0.0)

    def resolve(symname):
        if symname.startswith("Vitvi"):          # explicit VCost v4 gene id
            return symname
        return s2g.get(symname) or s2g.get(symname[2:] if symname[:2] in ("Vv", "Vq") else symname)

    top = [g for g in rank_tbl.head(80).index if g in z.index]
    for cand in top:
        xc = z.loc[cand].values
        for sg in sts_ids:
            if sg not in z.index or sg == cand:
                continue
            r = np.corrcoef(xc, z.loc[sg].values)[0, 1]
            if np.isfinite(r) and abs(r) > 0.6:
                G.add_edge(cand, sg, weight=round(float(r), 3), source="coexpression")
    if os.path.exists(known_edges):
        edges = pd.read_csv(known_edges, sep="\t")
        for _, e in edges.iterrows():
            tf = resolve(str(e["tf"]))
            tg = str(e["target"])
            targets = sts_ids if tg == "STS" else [resolve(tg)]
            if tf is None or None in targets:
                raise SystemExit(f"[ERROR] literature edge {e['tf']} -> {tg}: identifier not resolved")
            for tt in targets:
                if tt:
                    G.add_edge(tf, tt, sign=str(e.get("sign", "")),
                               evidence=str(e.get("evidence", "literature")),
                               source="literature")
    # median / max correlation of every TF (and literature regulator) with the STS genes,
    # on the same within-study z-scores (reported in Results 3.5)
    reg = list(rank_tbl.index[rank_tbl["is_TF"].fillna(False).astype(bool)])
    if os.path.exists(known_edges):
        reg += [resolve(str(t)) for t in pd.read_csv(known_edges, sep="\t")["tf"]]
    reg = [g for g in dict.fromkeys(reg) if g in z.index]
    S = z.loc[[s for s in sts_ids if s in z.index]]
    S = S[S.std(axis=1) > 0]
    Sv = (S.values - S.values.mean(1, keepdims=True)) / S.values.std(1, keepdims=True)
    X = z.loc[reg]
    X = X[X.std(axis=1) > 0]
    Xv = (X.values - X.values.mean(1, keepdims=True)) / X.values.std(1, keepdims=True)
    R = Xv @ Sv.T / Xv.shape[1]
    (pd.DataFrame({"median_r": np.median(R, axis=1), "max_r": R.max(axis=1),
                   "n_sts": Sv.shape[0]}, index=pd.Index(X.index, name="gene_id"))
       .round(4).sort_values("median_r", ascending=False)
       .to_csv(os.path.join(out_dir, "tf_sts_coexpression.tsv"), sep="\t"))
    nx.write_graphml(G, os.path.join(out_dir, "stilbene_regulatory_network.graphml"))
    return G

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", default="config/config.yaml")
    args = ap.parse_args()
    cfg = yaml.safe_load(open(args.config))
    os.makedirs(cfg["paths"]["grn_dir"], exist_ok=True)

    pools = load_candidates(cfg)
    print("[INFO] evidence streams:", {k: len(v) for k, v in pools.items()})
    rank_tbl = rank_consensus(pools)
    rank_tbl = annotate_tf(rank_tbl, cfg["reference"]["tf_annotation"])
    # attach gene symbols
    symf = "resources/catalogue/gene_symbol_unified.tsv"
    if os.path.exists(symf):
        sym = pd.read_csv(symf, sep="\t").dropna()
        g2s = sym.groupby("gene_id")["symbol"].apply(lambda x: "|".join(sorted(set(x))))
        rank_tbl["symbol"] = g2s.reindex(rank_tbl.index).values
    rank_tbl.to_csv(f"{cfg['paths']['grn_dir']}/final_candidate_ranking.tsv", sep="\t")

    G = build_network(rank_tbl,
                      f"{cfg['paths']['matrix_dir']}/gene_tpm.tsv",
                      "config/samplesheet.clean.tsv",
                      symf,
                      cfg["grn"]["tf_target_db"],
                      cfg["paths"]["grn_dir"])
    print(f"[DONE] ranking and network written ({G.number_of_nodes()} nodes, {G.number_of_edges()} edges)")
    print("\n=== top 20 candidates ===")
    print(rank_tbl.head(20).to_string())

if __name__ == "__main__":
    main()
