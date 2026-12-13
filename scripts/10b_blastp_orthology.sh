#!/usr/bin/env bash
# ============================================================
# 10b_blastp_orthology.sh - grape -> Arabidopsis BLASTp for GO/KEGG transfer
# 1. one protein per VCost v4.3 gene: the longest isoform in
#    resources/catalogue/v4.3_on_40X_ref_all_proteins.fasta (35,256 genes)
# 2. BLASTp against athdb (scripts/10a_enrichment_references.sh):
#    E < 1e-5, max 3 target sequences, SEG filtering; queries are processed in
#    4 chunks so an interrupted run resumes. Chunking does not change the hits.
# Output: resources/enrichment/blastp_vvi_ath.tsv (outfmt 6 + qlen slen).
# Identity >= 30 % / query coverage >= 40 % / best hit are applied in 10d.
# Usage: bash scripts/10b_blastp_orthology.sh [threads per chunk, default 8]
# ============================================================
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
T="${1:-8}"
D=resources/enrichment
SRC=resources/catalogue/v4.3_on_40X_ref_all_proteins.fasta
Q=$D/vitis_longest_pep.fa
if [ -s "$D/blastp_vvi_ath.tsv" ]; then
    echo "[keep] $D/blastp_vvi_ath.tsv exists (delete it to re-run BLASTp)"; exit 0
fi
mkdir -p "$D/chunks"

python - "$SRC" "$Q" <<'PY'
import sys
src, dst = sys.argv[1], sys.argv[2]
best = {}                      # gene -> longest isoform sequence
def flush(gene, seq):
    if gene is not None and len(seq) > len(best.get(gene, "")):
        best[gene] = seq
gene, buf = None, []
for line in open(src):
    if line.startswith(">"):
        flush(gene, "".join(buf))
        gene = line[1:].split("_t")[0].split("|")[0]   # Vitvi01g04000_t001.cds1.prot|... -> Vitvi01g04000
        buf = []
    else:
        buf.append(line.strip())
flush(gene, "".join(buf))
with open(dst, "w") as o:
    for g, s in best.items():
        o.write(f">{g}\n{s}\n")
print("genes:", len(best))
PY

python - "$Q" "$D/chunks" <<'PY'
import sys, math
q, outdir = sys.argv[1], sys.argv[2]
recs = open(q).read().split(">")[1:]
n = 4; size = math.ceil(len(recs) / n)
for i in range(n):
    with open(f"{outdir}/q{i}.fa", "w") as o:
        o.write("".join(">" + r for r in recs[i*size:(i+1)*size]))
PY

for i in 0 1 2 3; do
    out=$D/chunks/blast_$i.tsv
    [ -e "$out.done" ] && { echo "[keep] chunk $i"; continue; }
    echo "[blastp] chunk $i $(date +%T)"
    blastp -query "$D/chunks/q$i.fa" -db "$D/athdb" -out "$out" \
        -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen" \
        -evalue 1e-5 -max_target_seqs 3 -num_threads "$T" -seg yes
    touch "$out.done"
done
cat "$D"/chunks/blast_{0,1,2,3}.tsv > "$D/blastp_vvi_ath.tsv"
echo "[DONE] $(wc -l < "$D/blastp_vvi_ath.tsv") hits -> $D/blastp_vvi_ath.tsv"
