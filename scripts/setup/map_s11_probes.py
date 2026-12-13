#!/usr/bin/env python3
"""Extract the experimental 60-mer probes of each SEQ_ID from the NimbleGen NDF ->
BLAST against the augmented transcriptome -> gene vote"""
import gzip
ROOT = "."
NDF = f"{ROOT}/results/03_microarray/s11/GPL17894_090918_Vitus_exp.ndf.gz"
OUTDIR = f"{ROOT}/resources/old_ids"
PROBEFA = f"{OUTDIR}/s11_nimble_probes.fa"

# 1. NDF -> probe FASTA (experimental probes only)
n = 0
with gzip.open(NDF, "rt") as fh, open(PROBEFA, "w") as out:
    header = fh.readline().rstrip("\n").split("\t")
    iid, iseq, icls = header.index("SEQ_ID"), header.index("PROBE_SEQUENCE"), header.index("PROBE_CLASS")
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) <= max(iid, iseq, icls): continue
        if p[icls] != "experimental": continue
        seq = p[iseq].upper()
        if len(seq) < 50 or "N" in seq: continue
        out.write(f">{p[iid]}|{n}\n{seq}\n")
        n += 1
print("probes:", n)
