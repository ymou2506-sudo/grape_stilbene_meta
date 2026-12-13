#!/usr/bin/env bash
# 01c_download_worker.sh <RUN>
# Download one run: ENA (40-min timeout, resumable) -> NCBI prefetch (30-min timeout) -> fastp
set -uo pipefail
RUN="$1"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
FASTQ_DIR="results/01_fastq"
QC_DIR="results/01b_qc"
THREADS=4

read -r SID LAYOUT FTP < <(python - "$RUN" <<'PY'
import csv, sys
run = sys.argv[1]
with open("config/samplesheet.tsv") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r["run"] == run:
            print(r["study_id"], r["layout"], (r.get("fastq_ftp") or "").strip() or " ")
            break
PY
)
[ -z "${LAYOUT:-}" ] && { echo "[$RUN][FAIL] run not in samplesheet"; exit 1; }
[ -f "$FASTQ_DIR/${RUN}_1.clean.fq.gz" ] && { echo "[SKIP] $RUN"; exit 0; }
echo "==== START $RUN ($SID/$LAYOUT) $(date +%H:%M:%S) ===="

# ---- S02: 10x snRNA-seq; single runs are 48-75 GB, so full download is impractical ----
# Stream only the first 8 M reads of R2 (cDNA read) as single-end input for a
# pseudo-bulk Salmon quantification (see Supplementary Methods).
if [ "$SID" = "S02" ]; then
    CAP_LINES=32000000       # 8 M reads
    PREFIX_BYTES=600000000   # first 0.6 GB of compressed R2 (~15 M reads; ample for 8 M)
    PART="$FASTQ_DIR/${RUN}.r2prefix.part"
    RAW="$FASTQ_DIR/${RUN}_1.raw.fastq.gz"
    U2=$(echo "$FTP" | tr ';' '\n' | sed -n '2p')
    [ -z "$U2" ] && { echo "[$RUN][FAIL] S02: no R2 link"; exit 1; }
    ok=0
    for try in 1 2 3; do
        echo "  [$RUN] S02: fetching first 0.6 GB of R2 (try $try) $(date +%H:%M:%S)"
        if timeout 7200 python \
                "$ROOT/scripts/fetch_prefix.py" "https://$U2" "$PART" "$PREFIX_BYTES" 48; then
            set +o pipefail
            gzip -dc "$PART" 2>/dev/null | head -n "$CAP_LINES" | gzip -1 > "$RAW"
            set -o pipefail
            nreads=$(gzip -dc "$RAW" 2>/dev/null | wc -l)
            if [ "$nreads" -ge 12000000 ] && [ $((nreads % 4)) -eq 0 ]; then ok=1; break; fi
            echo "  [$RUN][WARN] too few reads extracted (lines=$nreads), retrying"
        fi
        sleep 10
    done
    rm -f "$PART"
    [ "$ok" = "0" ] && { echo "  [$RUN][PEND] R2 extraction incomplete, retry next round"; exit 2; }
    echo "  [$RUN] extracted $((nreads/4)) reads, running fastp"
    fastp -i "$RAW" -o "$FASTQ_DIR/${RUN}_1.clean.fq.gz" \
          -w "$THREADS" -h "$QC_DIR/${RUN}.html" -j "$QC_DIR/${RUN}.json" \
          && rm -f "$RAW" \
          || { echo "  [$RUN][FAIL] fastp"; exit 1; }
    echo "==== DONE $RUN (S02 capped SE, $((nreads/4)) reads) ===="
    exit 0
fi

M1_OK=0
if [ -n "$FTP" ] && [ "$FTP" != " " ]; then
    i=1
    while IFS= read -r U; do
        [ -z "$U" ] && continue
        OUT="$FASTQ_DIR/${RUN}_${i}.raw.fastq.gz"
        echo "  [$RUN] ENA mate$i (resumes a partial download if present)"
        # --continue keeps the .aria2 control file, so a timed-out download resumes next round
        if timeout 2400 aria2c -x16 -s16 -k1M --file-allocation=none \
            --continue=true --max-tries=3 --retry-wait=15 --auto-file-renaming=false \
            --console-log-level=warn \
            -d "$FASTQ_DIR" -o "${RUN}_${i}.raw.fastq.gz" "https://$U"; then
            [ "$i" = "1" ] && M1_OK=1
        else
            echo "  [$RUN][WARN] mate$i incomplete (partial file kept for resuming)"
        fi
        i=$((i+1))
    done < <(echo "$FTP" | tr ';' '\n')
fi

# use prefetch only if ENA produced no mate1 at all (a partial file is resumed instead)
if [ "$M1_OK" = "0" ] && [ ! -f "$FASTQ_DIR/${RUN}_1.raw.fastq.gz.aria2" ] && [ ! -s "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" ]; then
    echo "  [$RUN] falling back to NCBI prefetch"
    if timeout 1800 prefetch --max-size 50g -O "$FASTQ_DIR" "$RUN"; then
        timeout 1800 fasterq-dump --split-3 --threads 4 --outdir "$FASTQ_DIR" \
            --temp "${TMPDIR:-/tmp}" "$FASTQ_DIR/$RUN/$RUN.sra" || echo "  [$RUN][WARN] fasterq-dump failed"
        [ -f "$FASTQ_DIR/${RUN}_1.fastq" ] && gzip -f "$FASTQ_DIR/${RUN}_1.fastq" && mv "$FASTQ_DIR/${RUN}_1.fastq.gz" "$FASTQ_DIR/${RUN}_1.raw.fastq.gz"
        [ -f "$FASTQ_DIR/${RUN}_2.fastq" ] && gzip -f "$FASTQ_DIR/${RUN}_2.fastq" && mv "$FASTQ_DIR/${RUN}_2.fastq.gz" "$FASTQ_DIR/${RUN}_2.raw.fastq.gz"
    else
        echo "  [$RUN][WARN] prefetch timed out or failed"
    fi
    rm -rf "$FASTQ_DIR/$RUN"
fi

if [ ! -s "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" ]; then
    echo "  [$RUN][PEND] mate1 still missing (pending resume)"
    exit 2
fi
# an .aria2 control file means the download is incomplete: skip fastp for now
if [ -f "$FASTQ_DIR/${RUN}_1.raw.fastq.gz.aria2" ]; then
    echo "  [$RUN][PEND] mate1 incomplete, will resume next round"
    exit 2
fi
if [ "$LAYOUT" = "PAIRED" ] && { [ -f "$FASTQ_DIR/${RUN}_2.raw.fastq.gz.aria2" ] || [ ! -s "$FASTQ_DIR/${RUN}_2.raw.fastq.gz" ]; }; then
    echo "  [$RUN][PEND] mate2 incomplete, will resume next round"
    exit 2
fi
if [ -f "$FASTQ_DIR/${RUN}_2.raw.fastq.gz" ]; then
    fastp -i "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" -I "$FASTQ_DIR/${RUN}_2.raw.fastq.gz" \
          -o "$FASTQ_DIR/${RUN}_1.clean.fq.gz" -O "$FASTQ_DIR/${RUN}_2.clean.fq.gz" \
          -w "$THREADS" -h "$QC_DIR/${RUN}.html" -j "$QC_DIR/${RUN}.json" \
          && rm -f "$FASTQ_DIR/${RUN}_"*.raw.fastq.gz \
          || { echo "  [$RUN][FAIL] fastp"; exit 1; }
else
    fastp -i "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" \
          -o "$FASTQ_DIR/${RUN}_1.clean.fq.gz" \
          -w "$THREADS" -h "$QC_DIR/${RUN}.html" -j "$QC_DIR/${RUN}.json" \
          && rm -f "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" \
          || { echo "  [$RUN][FAIL] fastp"; exit 1; }
fi
echo "==== DONE $RUN ===="
