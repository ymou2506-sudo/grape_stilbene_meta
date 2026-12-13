#!/usr/bin/env python3
"""GPL11004 (GrapeGen) VVTU SIF sequences -> FASTA -> BLAST against the augmented transcriptome -> probeset-to-gene map"""
ROOT = "."
SOFT = f"{ROOT}/results/00_metadata/s01/GPL11004_full.soft"
OUTD = f"{ROOT}/resources/old_ids"
FA = f"{OUTD}/s01_vvtu_sif.fa"
txt = open(SOFT, encoding="utf-8", errors="replace").read()
i = txt.find("!platform_table_begin"); j = txt.find("!platform_table_end")
rows = txt[i:j].splitlines()[2:]
n = 0
with open(FA, "w") as out:
    for ln in rows:
        c = ln.split("\t")
        if len(c) < 6 or not c[0].startswith("VVTU"): continue
        seq = c[1].replace("N", "").upper()
        if len(seq) < 60: continue
        out.write(f">{c[0]}\n{seq}\n"); n += 1
print("VVTU SIF:", n)
