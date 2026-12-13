#!/usr/bin/env python3
"""coord_map_v43_v460.py - map VCost v4.3 (GFF3) genes to Ensembl v4.60 (GTF) genes by
coordinate overlap on the same 40X assembly."""
import re
import csv
import collections
import bisect
ROOT = "."
GFF43 = f"{ROOT}/resources/catalogue/v4_3_just_ref.gff3"
GTF60 = f"{ROOT}/resources/ref/Vitvi_PN40024.v4.60.gtf"
OUT = f"{ROOT}/resources/catalogue/map_v43_to_v460_coords.tsv"

def norm_chr(c):
    c = c.replace("chr", "")
    return c.zfill(2) if c.isdigit() else c

def load_gtf(path):
    d = collections.defaultdict(list)
    for line in open(path):
        if line.startswith("#") or "\tgene\t" not in line: continue
        p = line.rstrip("\n").split("\t")
        m = re.search(r'gene_id "([^"]+)"', p[8])
        if m:
            d[(norm_chr(p[0]), p[6])].append((int(p[3]), int(p[4]), m.group(1)))
    return d

def load_gff(path):
    d = collections.defaultdict(list)
    for line in open(path):
        if line.startswith("#") or "\tgene\t" not in line: continue
        p = line.rstrip("\n").split("\t")
        m = re.search(r"ID=([^;]+)", p[8])
        if m:
            d[(norm_chr(p[0]), p[6])].append((int(p[3]), int(p[4]), m.group(1)))
    return d

g43 = load_gff(GFF43)
g60 = load_gtf(GTF60)
print("v4.3 genes", sum(len(v) for v in g43.values()), " v4.60 genes", sum(len(v) for v in g60.values()))
print("example chromosome keys", list(g60)[:3])

# sort v4.60 intervals per (chr, strand) and scan the v4.3 genes
best43 = {}
for key, genes43 in g43.items():
    ref = sorted(g60.get(key, []))
    starts = [x[0] for x in ref]
    for (s, e, gid) in genes43:
        # candidates start within [s - 200 kb, e] (grapevine genes are < 200 kb)
        i = bisect.bisect_left(starts, s - 300000)
        best = None
        for (rs, re_, rid) in ref[i:]:
            if rs > e + 300000: break
            ov = max(0, min(e, re_) - max(s, rs) + 1)
            if ov == 0: continue
            jac = ov / (max(e, re_) - min(s, rs) + 1)
            cov43 = ov / (e - s + 1)
            cov60 = ov / (re_ - rs + 1)
            score = min(cov43, cov60)
            if best is None or score > best[0]:
                best = (score, jac, cov43, cov60, rid)
        if best and best[0] >= 0.5:
            best43[gid] = best

with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["v43_gene", "v460_gene", "min_cov", "jaccard"])
    for gid, b in sorted(best43.items()):
        w.writerow([gid, b[4], f"{b[0]:.3f}", f"{b[1]:.3f}"])
print("coordinate map v4.3 -> v4.60:", len(best43))
# check the STS loci missing from v4.60
for t in ["Vitvi16g01457", "Vitvi16g04537", "Vitvi10g04742", "Vitvi16g01458"]:
    print(t, "->", best43.get(t, ("none",)))
