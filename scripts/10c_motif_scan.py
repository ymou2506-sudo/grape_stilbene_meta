#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Cis-regulatory motif scanning & enrichment in grape promoters.
- promoters: v4.3_on_40X_ref_promoters_standard.fasta (3 kb upstream, strand-oriented)
- sets: (1) STS family genes; (2) meta-analysis robust up-regulated genes
- background: all available promoters (STS test) / measured-gene universe (robust test)
IUPAC regex, both strands, binary presence per promoter; Fisher exact + BH FDR.
"""
import os
import re
import csv
from collections import defaultdict
import numpy as np
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

BASE = "."
PROM = f"{BASE}/resources/catalogue/v4.3_on_40X_ref_promoters_standard.fasta"
SYM  = f"{BASE}/resources/catalogue/gene_symbol_unified.tsv"
TPM  = f"{BASE}/results/03_matrix/gene_tpm.tsv"
ROB  = f"{BASE}/results/04_meta/meta_robust_up.tsv"
OUTD = f"{BASE}/results/09_motif_enrichment"
os.makedirs(OUTD, exist_ok=True)

IUPAC = {'A':'A','C':'C','G':'G','T':'T','R':'[AG]','Y':'[CT]','S':'[GC]',
         'W':'[AT]','K':'[GT]','M':'[AC]','B':'[CGT]','D':'[AGT]',
         'H':'[ACT]','V':'[ACG]','N':'[ACGT]'}
COMP = str.maketrans('ACGTRYSWKMBDHVN','TGCAYRSWMKVHDBN')

MOTIFS = [
    ("W-box (TTGACY)",            "TTGACY"),
    ("W-box extended (TTGACTT)",  "TTGACTT"),
    ("MYB MBSI (CNGTTR)",         "CNGTTR"),
    ("MYB AC-element (ACCWACC)",  "ACCWACC"),
    ("G-box (CACGTG)",            "CACGTG"),
    ("TCP class-I (GGNCCC)",      "GGNCCC"),
    ("TCP site-II (TGGGCY)",      "TGGGCY"),
    ("GCC-box ERF (AGCCGCC)",     "AGCCGCC"),
]

def iupac_re(seq):
    return re.compile("".join(IUPAC[b] for b in seq.upper()))

def revcomp(s):
    return s.translate(COMP)[::-1]

# ---------- load promoters ----------
prom = {}
cur = None
with open(PROM) as f:
    for line in f:
        if line.startswith(">"):
            cur = line[1:].split("_promoter")[0]
            prom[cur] = []
        else:
            prom[cur].append(line.strip().upper())
prom = {g: "".join(v) for g, v in prom.items()}
print("promoters:", len(prom))

# ---------- gene sets ----------
sts_genes, sym_of = set(), defaultdict(set)
with open(SYM) as f:
    r = csv.reader(f, delimiter="\t")
    next(r)
    for row in r:
        if len(row) < 2: continue
        g, s = row[0], row[1]
        sym_of[g].add(s)
        if s.upper().startswith("STS"):
            sts_genes.add(g)

universe = set()
with open(TPM) as f:
    r = csv.reader(f, delimiter="\t")
    next(r)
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

sts_set = sts_genes & set(prom)
rob_set = robust & set(prom)
print(f"STS genes with promoter: {len(sts_set)} (of {len(sts_genes)})")
print(f"robust-up with promoter: {len(rob_set)} (of {len(robust)}); universe {len(universe)}")

# ---------- scan ----------
regexes = [(name, iupac_re(m), iupac_re(revcomp(m))) for name, m in MOTIFS]
names = [n for n, _, _ in regexes]

def hit_matrix(genes):
    genes = sorted(genes)
    M = np.zeros((len(genes), len(regexes)), dtype=int)
    for i, g in enumerate(genes):
        s = prom[g]
        for j, (_, f1, f2) in enumerate(regexes):
            M[i, j] = 1 if (f1.search(s) or f2.search(s)) else 0
    return genes, M

def fisher_table(target, bg_universe):
    bg = bg_universe - target
    tg, Mt = hit_matrix(target)
    bg_list = sorted(bg)
    # background hit proportions (scan in chunks)
    bg_hits = np.zeros(len(regexes), dtype=int)
    for k in range(0, len(bg_list), 4000):
        _, Mb = hit_matrix(bg_list[k:k+4000])
        bg_hits += Mb.sum(axis=0)
    rows, pvals = [], []
    nt, nb = len(tg), len(bg_list)
    for j, name in enumerate(names):
        a = int(Mt[:, j].sum())                 # target & hit
        b = nt - a                              # target & no hit
        c = int(bg_hits[j])                     # bg & hit
        d = nb - c
        OR, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        _, p2 = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        rows.append(dict(motif=name, n_set=nt, hit_set=a, pct_set=100*a/nt,
                         n_bg=nb, hit_bg=c, pct_bg=100*c/nb, OR=OR, p=p, p_twoSided=p2))
        pvals.append(p)
    fdr = multipletests(pvals, method="fdr_bh")[1]
    for row, q in zip(rows, fdr):
        row["FDR"] = q
    return rows, tg, Mt

res_rows = []
for setname, target, bguniv in [
        ("STS_family", sts_set, set(prom)),
        ("Robust_up", rob_set, universe & set(prom))]:
    rows, tg, Mt = fisher_table(target, bguniv)
    for row in rows:
        row["set"] = setname
        res_rows.append(row)
    if setname == "STS_family":
        with open(f"{OUTD}/sts_promoter_motif_matrix.tsv", "w", newline="") as o:
            w = csv.writer(o, delimiter="\t")
            w.writerow(["gene_id", "symbol", "chr16"] + names)
            for i, g in enumerate(tg):
                sym = sorted(sym_of.get(g, {"?"}))[0]
                w.writerow([g, sym, int(g.startswith("Vitvi16"))] + Mt[i].tolist())

with open(f"{OUTD}/motif_enrichment.tsv", "w", newline="") as o:
    cols = ["set","motif","n_set","hit_set","pct_set","n_bg","hit_bg","pct_bg","OR","p","p_twoSided","FDR"]
    w = csv.DictWriter(o, fieldnames=cols, delimiter="\t")
    w.writeheader()
    for r_ in sorted(res_rows, key=lambda x: (x["set"], x["FDR"])):
        w.writerow(r_)

# also: count-based motif density per STS promoter (supplementary detail)
with open(f"{OUTD}/sts_promoter_motif_counts.tsv", "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["gene_id","symbol"] + names)
    for g in sorted(sts_set):
        s = prom[g]
        counts = []
        for j, (_, f1, f2) in enumerate(regexes):
            n = len(f1.findall(s))
            if MOTIFS[j][1] != revcomp(MOTIFS[j][1]):   # add reverse-strand sites unless palindromic
                n += len(f2.findall(s))
            counts.append(n)
        w.writerow([g, sorted(sym_of.get(g, {"?"}))[0]] + counts)

print("\n=== motif enrichment ===")
for r_ in sorted(res_rows, key=lambda x: (x["set"], x["FDR"])):
    print(f"{r_['set']:10s} {r_['motif']:28s} {r_['hit_set']:>3}/{r_['n_set']:<3} "
          f"{r_['pct_set']:5.1f}%  bg {r_['pct_bg']:5.1f}%  OR={r_['OR']:5.2f} FDR={r_['FDR']:.2e}")
print("done ->", OUTD)
