#!/usr/bin/env python3
"""Merge v43_supplement_symbols.tsv and gene_symbols_v4.tsv -> gene_symbol_unified.tsv
Output: gene_id, symbol (the symbol without the Vv prefix plus the original symbol, de-duplicated)."""
import csv
ROOT = "."
pairs = {}   # gene -> set(symbol)
def add(gene, sym):
    gene, sym = gene.strip(), sym.strip()
    if not gene or not sym or gene == "gene" or sym in ("", "NA"): return
    pairs.setdefault(gene, set()).add(sym)
    base = sym[2:] if sym.startswith(("Vv", "Vq")) else sym
    pairs.setdefault(gene, set()).add(base)

f1 = f"{ROOT}/resources/catalogue/v43_supplement_symbols.tsv"
# columns: gene, symbol (with or without a header line)
with open(f1) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 2 and p[0].startswith("Vitvi"):
            add(p[0], p[1])

f2 = f"{ROOT}/resources/catalogue/gene_symbols_v4.tsv"
with open(f2) as fh:
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3 and p[2] == "yes":
            add(p[1], p[0])

out = f"{ROOT}/resources/catalogue/gene_symbol_unified.tsv"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["gene_id", "symbol"])
    for g in sorted(pairs):
        for s in sorted(pairs[g]):
            w.writerow([g, s])
n_g = len(pairs); n_s = sum(len(v) for v in pairs.values())
print(f"gene_symbol_unified: {n_g} genes, {n_s} symbol rows -> {out}")
