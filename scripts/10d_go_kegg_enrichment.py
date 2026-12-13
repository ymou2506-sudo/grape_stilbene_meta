#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
GO + KEGG over-representation of meta-robust up-regulated grape genes,
via best blastp hit to Arabidopsis TAIR10/RefSeq proteins.
Fisher exact (greater), Benjamini-Hochberg FDR within GO aspect / KEGG.
"""
import os, re, sys, gzip, csv
from collections import defaultdict
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE = "."
ENR  = f"{BASE}/resources/enrichment"
ROB  = f"{BASE}/results/04_meta/meta_robust_up.tsv"
TPM  = f"{BASE}/results/03_matrix/gene_tpm.tsv"
OUTD = f"{BASE}/results/09_motif_enrichment"
os.makedirs(OUTD, exist_ok=True)

LOCUS = re.compile(r"AT[1-5MC]G\d{5}", re.I)

# ---------- 1. RefSeq accession -> Arabidopsis locus ----------
acc2loc = {}
with open(f"{ENR}/np_to_locus.tsv") as f:
    for line in f:
        a, b = line.rstrip("\n").split("\t")
        acc2loc[a] = b
n0 = len(acc2loc)
with gzip.open(f"{ENR}/ath_pep.faa.gz", "rt") as f:
    for line in f:
        if line.startswith(">"):
            acc = line[1:].split()[0].split(".")[0]
            if acc not in acc2loc:
                m = LOCUS.search(line.upper())
                if m:
                    acc2loc[acc] = m.group().upper()
print("arabidopsis accessions with locus:", len(acc2loc), "(gff:", n0, ")")

# ---------- 2. best blast hit per grape gene ----------
best = {}
with open(f"{ENR}/blastp_vvi_ath.tsv") as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        q, sacc = c[0], c[1].split(".")[0]
        ident, alen, ev = float(c[2]), int(c[3]), float(c[10])
        bs, qlen, slen = float(c[11]), int(c[12]), int(c[13])
        loc = acc2loc.get(sacc)
        if not loc:
            continue
        cov = alen / max(qlen, 1)
        if q not in best or bs > best[q][0]:
            best[q] = (bs, loc, ident, ev, cov)
vvi2ath = {g: v[1] for g, v in best.items() if v[4] >= 0.4 and v[2] >= 30}
print("grape genes with confident AT best-hit:", len(vvi2ath))
with open(f"{OUTD}/grape_to_arabidopsis_besthit.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["gene_id","arabidopsis_locus","pident","evalue","qcov"])
    for g, (bs, loc, ident, ev, cov) in sorted(best.items()):
        w.writerow([g, loc, f"{ident:.1f}", f"{ev:.2e}", f"{cov:.2f}"])

# ---------- 3. sets ----------
universe = set()
with open(TPM) as f:
    r = csv.reader(f, delimiter="\t"); next(r)
    for row in r:
        universe.add(row[0])
robust = set()
with open(ROB) as f:
    r = csv.DictReader(f, delimiter="\t")
    for row in r:
        try:
            if float(row["beta"]) > 0 and float(row["fdr"]) < 0.05:
                robust.add(row["gene_id"])
        except Exception:
            pass

bg_genes  = universe & set(vvi2ath)
tgt_genes = robust & set(vvi2ath)
bg_loci  = {vvi2ath[g] for g in bg_genes}
tgt_loci = {vvi2ath[g] for g in tgt_genes}
print(f"background mapped genes: {len(bg_genes)} ({len(bg_loci)} loci); "
      f"target mapped: {len(tgt_genes)} ({len(tgt_loci)} loci)")

# ---------- 4. parse GAF ----------
gene2go = defaultdict(set)
with gzip.open(f"{ENR}/tair.gaf.gz", "rt") as f:
    for line in f:
        if line.startswith("!"):
            continue
        c = line.rstrip("\n").split("\t")
        if len(c) < 13 or "NOT" in c[3]:
            continue
        gene2go[c[2].upper()].add((c[4], c[8]))

# ---------- 5. GO names + is_a parents from obo ----------
goname, gons, parents = {}, {}, defaultdict(set)
cur = None
with open(f"{ENR}/go-basic.obo") as f:
    for line in f:
        line = line.strip()
        if line == "[Term]":
            cur = {}
        elif cur is not None and line.startswith("id: GO:"):
            cur["id"] = line[4:]
        elif cur is not None and line.startswith("name:"):
            cur["name"] = line[6:]
        elif cur is not None and line.startswith("namespace:"):
            cur["ns"] = line[11:]
        elif cur is not None and line.startswith("is_a:"):
            cur.setdefault("parents", []).append(line.split()[1])
        elif line == "" and cur is not None and "id" in cur:
            goname[cur["id"]] = cur.get("name", "?")
            gons[cur["id"]] = cur.get("ns", "?")
            for pa in cur.get("parents", []):
                parents[cur["id"]].add(pa)
            cur = None

def ancestors(go, memo={}):
    if go in memo:
        return memo[go]
    out, stack = set(), list(parents.get(go, ()))
    seen = set(stack)
    while stack:
        x = stack.pop()
        out.add(x)
        for y in parents.get(x, ()):
            if y not in seen:
                seen.add(y); stack.append(y)
    memo[go] = out
    return out

# ---------- 6. GO Fisher ----------
def term_table(gene_annot, min_bg=10):
    """gene_annot: locus -> iterable terms"""
    bg2 = defaultdict(set); tg2 = defaultdict(set)
    for loc in bg_loci:
        for t in gene_annot.get(loc, ()):
            bg2[t].add(loc)
    for loc in tgt_loci:
        for t in gene_annot.get(loc, ()):
            tg2[t].add(loc)
    rows, ps = [], []
    Nb, Nt = len(bg_loci), len(tgt_loci)
    for t, bgset in bg2.items():
        if len(bgset) < min_bg:
            continue
        a = len(tg2.get(t, set()))
        if a == 0:
            continue
        OR, p = fisher_exact([[a, Nt-a],[len(bgset)-a, Nb-len(bgset)-(Nt-a)]],
                             alternative="greater")
        rows.append(dict(term=t, n_target=a, n_bg=len(bgset),
                         pct_target=100*a/Nt, OR=OR, p=p))
        ps.append(p)
    q = multipletests(ps, method="fdr_bh")[1]
    for row, fdr in zip(rows, q):
        row["FDR"] = fdr
    # ties are ordered by term id so the output order does not depend on set iteration
    return sorted(rows, key=lambda x: (x["FDR"], x["p"], x["term"]))

locus2go = {loc: {g for g, asp in anns} for loc, anns in gene2go.items()}
aspect_name = {"P": "biological_process", "F": "molecular_function", "C": "cellular_component"}
allrows = []
for asp in ("P", "F", "C"):
    def asp_terms(anns):
        s = {g for g, a in anns if a == asp}
        up = set()
        for g in s:
            up |= {x for x in ancestors(g) if gons.get(x, ns_asp[asp]) == ns_asp[asp]}
        return s | up
    ns_asp = {"P": "biological_process", "F": "molecular_function",
              "C": "cellular_component"}
    d = {loc: asp_terms(anns) for loc, anns in gene2go.items()}
    for row in term_table(d):
        row["aspect"] = aspect_name[asp]
        row["name"] = goname.get(row["term"], "?")
        allrows.append(row)
with open(f"{OUTD}/go_enrichment.tsv", "w", newline="") as o:
    cols = ["aspect","term","name","n_target","pct_target","n_bg","OR","p","FDR"]
    w = csv.DictWriter(o, fieldnames=cols, delimiter="\t"); w.writeheader()
    for row in sorted(allrows, key=lambda x: (x["aspect"], x["FDR"], x["p"], x["term"])):
        w.writerow(row)

sig = [r for r in allrows if r["FDR"] < 0.05]
print(f"\nGO terms FDR<0.05: {len(sig)}")
for r in sorted(sig, key=lambda x: x["FDR"])[:20]:
    print(f"  [{r['aspect'][0]}] {r['term']} {r['name'][:55]:55s} "
          f"{r['n_target']:>3} ({r['pct_target']:4.1f}%) OR={r['OR']:5.2f} FDR={r['FDR']:.1e}")

# ---------- 7. KEGG ----------
# The KEGG tables are not redistributed (see 10a_enrichment_references.sh).
KEGG_IN  = [f"{ENR}/kegg_link_pathway_ath.txt", f"{ENR}/kegg_pathway_names.txt"]
KEGG_OUT = f"{OUTD}/kegg_enrichment.tsv"
if not all(os.path.exists(p) for p in KEGG_IN):
    get = "bash scripts/10a_enrichment_references.sh kegg"
    if not os.path.exists(KEGG_OUT):
        sys.exit(f"KEGG tables and {KEGG_OUT} are both missing; run: {get}")
    print(f"\n[keep] {KEGG_OUT}: archived KEGG result NOT recomputed (to recompute, first run: {get})")
    sys.exit(0)
loc2pw = defaultdict(set)
with open(KEGG_IN[0]) as f:
    for line in f:
        c = line.split()
        if len(c) == 2:
            loc2pw[c[0].replace("ath:","").upper()].add(c[1].replace("path:",""))
pwname = {}
with open(KEGG_IN[1]) as f:
    for line in f:
        c = line.rstrip("\n").split("\t")
        if len(c) == 2:
            pwname[c[0]] = re.sub(r" - Arabidopsis.*$", "", c[1])

pwrows = term_table(loc2pw, min_bg=5)
for row in pwrows:
    row["pathway"] = row.pop("term")
    row["name"] = pwname.get(row["pathway"], "?")
with open(KEGG_OUT, "w", newline="") as o:
    cols = ["pathway","name","n_target","pct_target","n_bg","OR","p","FDR"]
    w = csv.DictWriter(o, fieldnames=cols, delimiter="\t"); w.writeheader()
    for row in pwrows:
        w.writerow(row)
print(f"\nKEGG pathways FDR<0.05: {sum(r['FDR']<0.05 for r in pwrows)}")
for r in pwrows[:15]:
    if r["FDR"] < 0.1:
        print(f"  {r['pathway']} {r['name'][:52]:52s} {r['n_target']:>3} "
              f"({r['pct_target']:4.1f}%) OR={r['OR']:5.2f} FDR={r['FDR']:.1e}")
print("done ->", OUTD)
