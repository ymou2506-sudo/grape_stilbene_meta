#!/usr/bin/env bash
# ============================================================
# 01_download_sra.sh - download raw reads and run fastp quality control
# Primary route : ENA FASTQ over HTTPS (aria2c, 16 connections)
# Fallback route: NCBI prefetch + fasterq-dump (sra-tools 3.x)
# QC            : fastp (default settings)
# Input         : config/samplesheet.tsv (columns run, layout, fastq_ftp)
# Usage         : bash scripts/01_download_sra.sh
# ============================================================
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
# fastp / sra-tools / aria2c are expected on PATH (see envs/environment.yml)

FASTQ_DIR="results/01_fastq"
QC_DIR="results/01b_qc"
mkdir -p "$FASTQ_DIR" "$QC_DIR"
THREADS=8

# one line per run: run / layout / fastq_ftp
tail -n +2 config/samplesheet.tsv | cut -f3,8,9 | sort -u | while IFS=$'\t' read -r RUN LAYOUT FTP; do
    [ -z "$RUN" ] && continue
    echo "================ $RUN (${LAYOUT:-?}) ================"
    if [ -f "$FASTQ_DIR/${RUN}_1.clean.fq.gz" ]; then
        echo "[SKIP] $RUN already processed"
        continue
    fi

    # ---- route A: ENA direct links (HTTPS, multi-connection aria2c) ----
    if [ -n "${FTP:-}" ] && [ "$FTP" != " " ]; then
        i=1
        echo "$FTP" | tr ';' '\n' | while read -r U; do
            [ -z "$U" ] && continue
            U="https://$U"
            echo "  ENA download mate$i: $U"
            aria2c -x16 -s16 -k1M --file-allocation=none \
                --continue=true --max-tries=5 --retry-wait=10 --auto-file-renaming=false \
                -d "$FASTQ_DIR" -o "${RUN}_${i}.raw.fastq.gz" "$U" \
                || echo "  [WARN] ENA mate$i download failed: $RUN"
            i=$((i+1))
        done
    fi

    # ---- route B: NCBI prefetch fallback ----
    if [ ! -s "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" ]; then
        echo "  falling back to NCBI prefetch..."
        if prefetch --max-size 50g -O "$FASTQ_DIR" "$RUN"; then
            fasterq-dump --split-3 --threads "$THREADS" --outdir "$FASTQ_DIR" \
                --temp "${TMPDIR:-/tmp}" "$FASTQ_DIR/$RUN/$RUN.sra"
            # compress and rename to match route A
            gzip -f "$FASTQ_DIR/${RUN}_1.fastq" && mv "$FASTQ_DIR/${RUN}_1.fastq.gz" "$FASTQ_DIR/${RUN}_1.raw.fastq.gz"
            if [ -f "$FASTQ_DIR/${RUN}_2.fastq" ]; then
                gzip -f "$FASTQ_DIR/${RUN}_2.fastq" && mv "$FASTQ_DIR/${RUN}_2.fastq.gz" "$FASTQ_DIR/${RUN}_2.raw.fastq.gz"
            fi
        fi
        rm -rf "$FASTQ_DIR/$RUN"
    fi

    # ---- fastp QC (a failure does not stop the batch) ----
    if [ ! -s "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" ]; then
        echo "  [FAIL] $RUN no FASTQ available, skipped"
        continue
    fi
    if [ -f "$FASTQ_DIR/${RUN}_2.raw.fastq.gz" ]; then
        fastp -i "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" -I "$FASTQ_DIR/${RUN}_2.raw.fastq.gz" \
              -o "$FASTQ_DIR/${RUN}_1.clean.fq.gz" -O "$FASTQ_DIR/${RUN}_2.clean.fq.gz" \
              -w "$THREADS" -h "$QC_DIR/${RUN}.html" -j "$QC_DIR/${RUN}.json" \
              && rm -f "$FASTQ_DIR/${RUN}_"*.raw.fastq.gz \
              || echo "  [FAIL] $RUN fastp failed"
    else
        fastp -i "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" \
              -o "$FASTQ_DIR/${RUN}_1.clean.fq.gz" \
              -w "$THREADS" -h "$QC_DIR/${RUN}.html" -j "$QC_DIR/${RUN}.json" \
              && rm -f "$FASTQ_DIR/${RUN}_1.raw.fastq.gz" \
              || echo "  [FAIL] $RUN fastp failed"
    fi
done

echo "[DONE] download + QC finished; reports in $QC_DIR/*.html"
