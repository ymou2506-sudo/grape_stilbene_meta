#!/usr/bin/env bash
set -e
cd .
PY=python
$PY scripts/setup/map_s01_sif.py
blastn -query resources/old_ids/s01_vvtu_sif.fa -db resources/old_ids/augtx_db/augtx \
 -out resources/old_ids/s01_sif_hits.tsv -outfmt "6 qseqid sseqid pident length qlen evalue bitscore" \
 -max_target_seqs 5 -evalue 1e-20 -num_threads 16
wc -l resources/old_ids/s01_sif_hits.tsv
$PY - <<'PY'
import csv, collections
ROOT = "."
best = {}   # probeset -> (bitscore, gene, pident, cov)
ambiguous = set()
for line in open(f"{ROOT}/resources/old_ids/s01_sif_hits.tsv"):
    q, s, pident, length, qlen, ev, bits = line.rstrip("\n").split("\t")
    bits, pident, length, qlen = float(bits), float(pident), int(length), int(qlen)
    s0 = s[7:] if s.startswith("V43SUP_") else s
    gene = s0.split("_t")[0]
    cov = length / qlen
    if cov < 0.6 or pident < 88: continue
    cur = best.get(q)
    if cur is None or bits > cur[0]:
        best[q] = (bits, gene, pident, cov)
rows = []
for q, (bits, gene, pi, cov) in best.items():
    rows.append((q, gene, round(bits, 1), round(pi, 1), round(cov, 2)))
with open(f"{ROOT}/resources/catalogue/map_vvtu_to_v4.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["probeset", "v4_gene", "bitscore", "pident", "qcov"])
    w.writerows(sorted(rows))
print("VVTU probesets mapped:", len(rows))
PY
echo DONE
