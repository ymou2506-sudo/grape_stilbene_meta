#!/usr/bin/env bash
# ============================================================
# 02_quantify_salmon.sh - per-sample Salmon quantification (serial version)
# Index: PN40024.v4 (Ensembl Plants release 60) transcripts augmented with the
#        VCost v4.3 genes absent from release 60 (e.g. the STS cluster); built by
#        scripts/setup/build_aug_transcriptome.py + scripts/setup/build_aug_index.sh.
# Options used for every published sample: -l A, selective alignment, --gcBias.
# 02b_parallel_quant.sh runs the identical command several samples at a time.
# ============================================================
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"

REF_DIR="resources/ref"
INDEX="$REF_DIR/salmon_index_aug"
FASTQ_DIR="results/01_fastq"
QUANT_DIR="results/02_quant"
THREADS=8
mkdir -p "$QUANT_DIR"

# ---- 0. augmented transcript index (built once) ----
if [ ! -d "$INDEX" ]; then
    echo "[ERROR] $INDEX not found. Build it first:"
    echo "        bash scripts/setup/download_reference.sh"
    echo "        python scripts/setup/build_aug_transcriptome.py"
    echo "        bash scripts/setup/build_aug_index.sh"
    exit 1
fi

# ---- 1. quantify each run ----
tail -n +2 config/samplesheet.tsv | cut -f3 | sort -u | while read -r RUN; do
    [ -z "$RUN" ] && continue
    OUT="$QUANT_DIR/$RUN"
    [ -f "$OUT/quant.sf" ] && { echo "[SKIP] $RUN"; continue; }

    F1="$FASTQ_DIR/${RUN}_1.clean.fq.gz"
    F2="$FASTQ_DIR/${RUN}_2.clean.fq.gz"
    if [ -f "$F2" ]; then
        salmon quant -i "$INDEX" -l A -p "$THREADS" \
            -1 "$F1" -2 "$F2" --validateMappings --gcBias -o "$OUT" \
            || { echo "[WARN] $RUN: salmon failed"; rm -rf "$OUT"; }
    elif [ -f "$F1" ]; then
        salmon quant -i "$INDEX" -l A -p "$THREADS" \
            -r "$F1" --validateMappings --gcBias -o "$OUT" \
            || { echo "[WARN] $RUN: salmon failed"; rm -rf "$OUT"; }
    else
        echo "[WARN] $RUN: no FASTQ found, skipped (run 01_download_sra.sh first)"
    fi
done

echo "[DONE] Salmon quantification finished: $QUANT_DIR/*/quant.sf"
echo "[NEXT] Rscript scripts/03_build_expression_matrix.R"
