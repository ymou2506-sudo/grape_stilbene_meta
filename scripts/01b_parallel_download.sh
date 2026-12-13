#!/usr/bin/env bash
# 01b_parallel_download.sh - download all outstanding runs, 3 in parallel, in up to
# 20 rounds (large files resume across rounds). Each run is handled by 01c_download_worker.sh.
# Usage: mkdir -p logs; bash scripts/01b_parallel_download.sh > logs/01b_download.log 2>&1
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
WORKER="$ROOT/scripts/01c_download_worker.sh"

gen_todo() {
python - <<'PY'
import csv, glob
done = {f.split("/")[-1].split("_")[0]
        for f in glob.glob("results/01_fastq/*.clean.fq.gz")}
rows = []
with open("config/samplesheet.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["run"] not in done and r["run"] not in {x[0] for x in rows}:
            rows.append((r["run"], r["study_id"]))
# ordinary studies first; S02 (prefix extraction from very large files) last
rows.sort(key=lambda x: (x[1] == "S02", x[0]))
for run, _ in rows:
    print(run)
PY
}

for ROUND in $(seq 1 20); do
    TODO=$(gen_todo)
    N=$(echo -n "$TODO" | grep -c . || true)
    if [ "$N" = "0" ]; then echo "[ALL DONE] all runs downloaded $(date)"; break; fi
    echo "######## ROUND $ROUND  $N runs outstanding  $(date) ########"
    echo "$TODO" | xargs -P3 -I{} bash "$WORKER" {}
    sleep 5
done
echo "[CHAIN END] $(date)"
