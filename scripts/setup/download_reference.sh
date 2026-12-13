#!/usr/bin/env bash
# ============================================================
# download_reference.sh - PN40024.v4 transcripts (cDNA) and GTF, Ensembl Plants release 60.
# Salmon needs only the transcript FASTA and the GTF (transcript -> gene map).
# ============================================================
set -e
REF_DIR="resources/ref"
mkdir -p "$REF_DIR"
cd "$REF_DIR"

BASE="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-60"
CDNA="Vitis_vinifera.PN40024.v4.cdna.all.fa.gz"
GTF="Vitis_vinifera.PN40024.v4.60.gtf.gz"

echo "== transcript FASTA (cDNA) =="
curl -L --retry 3 -C - -o cdna.fa.gz "$BASE/fasta/vitis_vinifera/cdna/$CDNA"

echo "== GTF annotation =="
curl -L --retry 3 -C - -o gtf.gtf.gz   "$BASE/gtf/vitis_vinifera/$GTF"

echo "== decompress =="
gunzip -f cdna.fa.gz
gunzip -f gtf.gtf.gz

echo "== rename to the file names used in config/config.yaml =="
mv -f cdna.fa   Vitvi_PN40024_transcripts.fa
mv -f gtf.gtf     Vitvi_PN40024.v4.60.gtf

echo "== check =="
ls -lh Vitvi_PN40024_transcripts.fa Vitvi_PN40024.v4.60.gtf
echo "transcripts:"
grep -c ">" Vitvi_PN40024_transcripts.fa | head -2
grep -c "transcript_id" Vitvi_PN40024.v4.60.gtf | head -1 || true
echo "REF_DONE"

