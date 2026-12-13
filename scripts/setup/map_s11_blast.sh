#!/usr/bin/env bash
set -e
cd .
PY=python
$PY scripts/setup/map_s11_probes.py
DB=resources/old_ids/augtx_db/augtx
mkdir -p resources/old_ids/augtx_db
[ -f "$DB.nhr" ] || makeblastdb -in resources/ref/Vitvi_PN40024_transcripts_aug.fa -dbtype nucl -out "$DB" >/dev/null
blastn -task blastn-short -query resources/old_ids/s11_nimble_probes.fa -db "$DB" \
 -out resources/old_ids/s11_probe_hits.tsv -outfmt "6 qseqid sseqid pident length evalue bitscore" \
 -max_target_seqs 3 -evalue 1e-4 -num_threads 16
wc -l resources/old_ids/s11_probe_hits.tsv
$PY - <<'PY'
import csv, collections
ROOT="."
# SEQ_ID -> gene vote: only full-length (>= 50 bp) best hits with identity >= 95 % count
votes = collections.defaultdict(collections.Counter)
for line in open(f"{ROOT}/resources/old_ids/s11_probe_hits.tsv"):
    q, s, pident, length, ev, bits = line.rstrip("\n").split("\t")
    if int(length) < 50 or float(pident) < 95: continue
    seqid = q.rsplit("|", 1)[0]
    # augmented transcript names: V43SUP_Vitvi.._t001 or Vitvi.._t001
    s = s[7:] if s.startswith("V43SUP_") else s
    gene = s.split("_t")[0]
    votes[seqid][gene] += 1
rows = []
for seqid, c in votes.items():
    g, np = c.most_common(1)[0]
    tot = sum(c.values())
    if np >= 2 and np / tot >= 0.6:
        rows.append((seqid, g, np, tot))
with open(f"{ROOT}/resources/catalogue/map_nimble_seqid_to_v4.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["seq_id", "v4_gene", "support_probes", "mapped_probes"])
    w.writerows(sorted(rows))
print("SEQ_IDs mapped:", len(rows))
# spot check: JGVV STS region
import re
nsts = sum(1 for _,g,_,_ in rows if g in {l.split()[0] for l in open("/dev/null")})
PY
echo DONE
