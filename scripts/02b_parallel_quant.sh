#!/usr/bin/env bash
# 02b_parallel_quant.sh <WORKER_N> <THREADS>
# Parallel Salmon quantification of all clean FASTQ files not yet quantified
# (default 2 workers x 4 threads). Same index and options as 02_quantify_salmon.sh.
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
P="${1:-2}"; T="${2:-4}"
REF="$ROOT/resources/ref/salmon_index_aug"
TODO="$(mktemp)"
trap 'rm -f "$TODO"' EXIT
QD="results/02_quant"
FD="results/01_fastq"
mkdir -p "$QD"

python - > "$TODO" <<'PY'
import csv, glob, os
done = {p.split("/")[-2] for p in glob.glob("results/02_quant/*/quant.sf")}
clean = {f.split("/")[-1].split("_")[0] for f in glob.glob("results/01_fastq/*.clean.fq.gz")}
for r in sorted(clean - done):
    print(r)
PY
N=$(wc -l < "$TODO")
echo "[QUANT] $N runs to quantify, $P workers x ${T} threads  $(date)"
xargs < "$TODO" -P"$P" -I{} bash -c '
  RUN="{}"
  OUT="'"$QD"'/$RUN"
  F1="'"$FD"'/${RUN}_1.clean.fq.gz"
  F2="'"$FD"'/${RUN}_2.clean.fq.gz"
  if [ -f "$F2" ]; then
    salmon quant -i "'"$REF"'" -l A -p '"$T"' -1 "$F1" -2 "$F2" \
      --validateMappings --gcBias -o "$OUT" >/dev/null 2>>'"$QD"'/salmon_errors.log \
      || { echo "[FAIL] $RUN"; rm -rf "$OUT"; }
  else
    salmon quant -i "'"$REF"'" -l A -p '"$T"' -r "$F1" \
      --validateMappings --gcBias -o "$OUT" >/dev/null 2>>'"$QD"'/salmon_errors.log \
      || { echo "[FAIL] $RUN"; rm -rf "$OUT"; }
  fi
  [ -f "$OUT/quant.sf" ] && echo "[OK] $RUN $(date +%H:%M:%S)"
'
echo "[QUANT DONE] $(date)  quant.sf files: $(find "$QD" -name quant.sf | wc -l)"
