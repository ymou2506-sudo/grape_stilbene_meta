#!/usr/bin/env bash
# map_oldids_to_v4.sh - BLAST map of IGGP 12X transcripts (GSVIVT ids) to PN40024.v4 transcripts/genes
set -euo pipefail
ROOT="."
cd "$ROOT"
OLD="resources/old_ids/Vitis_vinifera.IGGP_12x.13.cdna.all.fa.gz"
V4TX="resources/ref/Vitvi_PN40024_transcripts.fa"
DB="resources/old_ids/v4tx_blastdb/v4tx"
OUTDIR="resources/old_ids"
mkdir -p "$(dirname "$DB")"

# 1. BLAST database of v4 transcripts
if [ ! -f "$DB.nhr" ]; then
  makeblastdb -in "$V4TX" -dbtype nucl -out "$DB" >/dev/null
fi

# 2. blastn (dc-megablast across annotation versions)
if [ ! -s "$OUTDIR/old13_to_v4.blast6.tsv" ]; then
  zcat "$OLD" > "$OUTDIR/old13_cdna.fa"
  blastn -task dc-megablast -query "$OUTDIR/old13_cdna.fa" -db "$DB" \
    -out "$OUTDIR/old13_to_v4.blast6.tsv" -outfmt "6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs" \
    -max_target_seqs 5 -evalue 1e-10 -num_threads 8 -dust no
fi

# 3. best hit per transcript
python - <<'PY'
import csv, collections
BLAST = "resources/old_ids/old13_to_v4.blast6.tsv"
# qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs
best = {}
for line in open(BLAST):
    p = line.rstrip("\n").split("\t")
    q, s = p[0], p[1]
    pident, length = float(p[2]), int(p[3])
    qlen, slen = int(p[4]), int(p[5])
    qcovs = float(p[12]); bits = float(p[11])
    # thresholds: coverage >= 70 %, identity >= 85 % (allows structural changes between versions)
    if qcovs < 70 or pident < 85:
        continue
    cur = best.get(q)
    if cur is None or bits > cur[2]:
        best[q] = (s, pident, bits, qcovs, length)

def old_gene(tx):
    # GSVIVT01025673001 -> GSVIVG01025673001
    return tx.replace("GSVIVT", "GSVIVG", 1)

rows = []
for q, (s, pident, bits, cov, aln) in best.items():
    v4_gene = s.split("_")[0]  # Vitvi18g04695_t001 -> Vitvi18g04695
    rows.append([q, old_gene(q), s, v4_gene, f"{pident:.1f}", f"{cov:.0f}", f"{bits:.0f}"])

# gene level: transcripts of the same old gene vote; the highest bit score wins
votes = collections.defaultdict(dict)
for _, og, _, vg, _, _, b in rows:
    votes[og][vg] = max(votes[og].get(vg, 0), float(b))
gene_map = {og: max(d, key=d.get) for og, d in votes.items()}

with open("resources/old_ids/map_12xV1_tx_to_v4.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["old_tx", "old_gene", "v4_tx", "v4_gene", "pident", "qcov", "bitscore"])
    w.writerows(sorted(rows))
with open("resources/old_ids/map_12xV1_gene_to_v4.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["old_gene", "v4_gene"])
    for og in sorted(gene_map):
        w.writerow([og, gene_map[og]])
print(f"transcripts mapped: {len(rows)}  genes mapped: {len(gene_map)}")
# check two GPL30912 examples
for probe_tx in ["GSVIVT01025673001", "GSVIVT01021948001"]:
    print(probe_tx, "->", best.get(probe_tx, ("unmapped",))[0])
PY
echo "[DONE] maps written to resources/old_ids/"
