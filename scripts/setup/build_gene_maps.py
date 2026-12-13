#!/usr/bin/env python3
"""build_gene_maps.py
Build identifier maps from the Grapedia equivalence table
all_on_T2T_ref_equivalences_filtered_no_copies_symbols.csv (resources/catalogue/equiv_nocopies.csv):
  map_gsvivg010_to_v4.tsv  (CRIBI V1 genes GSVIVG010.. -> v3/v4.3 Vitvi -> v4.60 gene)
  map_gsvivg000_to_v4.tsv  (8x/Genoscope GSVIVG000.. -> v4.60)
  map_vit_v1_to_v4.tsv     (VIT_00s/Vv 12X V1 -> v4.60)
  gene_symbols_v4.tsv      (STS and other symbols -> v4.60)
v3 and v4.3 share the Vitvi nomenclature; results are checked against the v4.60 gene set.
"""
import csv
import collections
import re

ROOT = "."
EQ = f"{ROOT}/resources/catalogue/equiv_nocopies.csv"
OUTDIR = f"{ROOT}/resources/catalogue"
GTF = f"{ROOT}/resources/ref/Vitvi_PN40024.v4.60.gtf"

# 1. v4.60 gene set (with gene_name symbols)
v460_genes = set()
v460_name2id = {}
with open(GTF) as fh:
    for line in fh:
        if line.startswith("#") or "\tgene\t" not in line:
            continue
        attrs = line.rstrip("\n").split("\t")[8]
        gid = re.search(r'gene_id "([^"]+)"', attrs)
        gname = re.search(r'gene_name "([^"]+)"', attrs)
        if gid:
            v460_genes.add(gid.group(1))
            if gname:
                v460_name2id.setdefault(gname.group(1), gid.group(1))
print("v4.60 genes:", len(v460_genes))

# 2. read equivalence pairs
edges = collections.defaultdict(list)   # (origin,id) -> [(origin2,id2, score, strand, syn_q, syn_t, sym)]
with open(EQ, newline="") as fh:
    r = csv.DictReader(fh, delimiter="\t")
    for row in r:
        q, t = row["query_id"], row["target_id"]
        qo, to = row["query_origin"], row["target_origin"]
        try:
            score = float(row["overlap_score"])
        except ValueError:
            score = -1.0
        strand = row["same_strand"] == "True"
        syn = row["target_synteny_conserved"] == "True"
        sym = row["T2T.v5.1_gene_symbol"].strip()
        if t:
            edges[(qo, q)].append((to, t, score, strand, syn, sym))
        if q:
            edges[(to, t)].append((qo, q, score, strand, syn, sym))

def best(origin, gid):
    """Best (target_origin, target_id, info): same strand and collinear first, then overlap_score."""
    cands = edges.get((origin, gid), [])
    if not cands:
        return None
    cands = sorted(cands, key=lambda x: (x[3], x[4], x[2]), reverse=True)
    return cands[0]

def _pick(lst):
    return sorted(lst, key=lambda x: (x[3], x[4], x[2]), reverse=True)[0]

def to_v43(origin, gid):
    """Any older id -> v4.3 Vitvi (possibly via v3 in two hops); else v3; else the best single hop."""
    lst = edges.get((origin, gid), [])
    direct = [e for e in lst if e[0] == "v4.3"]
    if direct:
        e = _pick(direct)
        return e[1], "v4.3", e
    via3 = [e for e in lst if e[0] == "v3"]
    if via3:
        e = _pick(via3)
        hop = [h for h in edges.get(("v3", e[1]), []) if h[0] == "v4.3"]
        if hop:
            h = _pick(hop)
            return h[1], "v3>v4.3", h
        return e[1], "v3", e
    if lst:
        c = _pick(lst)
        return c[1], c[0], c
    return None, None, None

def build(origin, prefix, outfile):
    n_tot = n_in460 = 0
    rows = []
    for (o, gid), _ in edges.items():
        if o != origin or not gid.startswith(prefix):
            continue
        n_tot += 1
        vt, via, e = to_v43(o, gid)
        if not vt:
            continue
        in460 = vt in v460_genes
        if in460:
            n_in460 += 1
        rows.append([gid, vt, via, "yes" if in460 else "no",
                     f"{e[2]:.1f}", "yes" if e[3] else "no",
                     "yes" if e[4] else "no"])
    rows.sort()
    with open(outfile, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["old_gene", "v4_gene", "via", "in_v4.60", "overlap", "same_strand", "syntenic"])
        w.writerows(rows)
    print(f"{origin:>6} {prefix}*: {n_tot} ids -> {len(rows)} mapped, {n_in460} in the v4.60 gene set ({n_in460/max(n_tot,1):.1%}); written {outfile}")

build("v0", "GSVIVG010", f"{OUTDIR}/map_gsvivg010_to_v4.tsv")
build("8x", "GSVIVG000", f"{OUTDIR}/map_gsvivg000_to_v4.tsv")
build("v1", "VIT_",     f"{OUTDIR}/map_vit_v1_to_v4.tsv")

# 3. symbol table: symbols attached to any id version are resolved to the v4.3/v3 end point
sym2v4 = collections.defaultdict(lambda: collections.Counter())
for (qo, qid), lst in edges.items():
    syms = {e[5] for e in lst if e[5]}
    if not syms:
        continue
    for sym in syms:
        for cand_origin, cand_id in ((qo, qid),):
            if not cand_id:
                continue
            vt, via, e = to_v43(cand_origin, cand_id)
            if vt and re.match(r"Vitvi\d", vt):
                sym2v4[sym][vt] += max(sym2v4[sym][vt], e[2])
with open(f"{OUTDIR}/gene_symbols_v4.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["symbol", "v4_gene", "in_v4.60", "support"])
    for sym in sorted(sym2v4):
        for gid, sc in sym2v4[sym].most_common(3):
            w.writerow([sym, gid, "yes" if gid in v460_genes else "no", f"{sc:.0f}"])
print("genes with symbols:", len(sym2v4))
sts = {s: c for s, c in sym2v4.items() if s.upper().startswith("STS")}
print("STS* symbols:", len(sts))
for s in sorted(sts)[:8]:
    top = sts[s].most_common(1)[0]
    print(" ", s, "->", top[0], "in460" if top[0] in v460_genes else "NOT-in460")

# 4. key positive controls
for known, exp in [("MYB14", "Vitvi07g00598"), ("MYB15", None), ("HY5", "Vitvi04g00464")]:
    hit = sym2v4.get(known)
    print(known, "->", hit.most_common(2) if hit else None)
