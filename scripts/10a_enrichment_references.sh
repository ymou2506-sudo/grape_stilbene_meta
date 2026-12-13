#!/usr/bin/env bash
# ============================================================
# 10a_enrichment_references.sh - Arabidopsis references for GO/KEGG enrichment
#   - TAIR10.1 RefSeq proteome (NCBI GCF_000001735.4; 48,265 proteins)  -> ath_pep.faa.gz
#   - TAIR10.1 RefSeq genomic GFF (RefSeq protein accession -> AGI locus) -> TAIR10_genomic.gff.gz
#   - GO Consortium TAIR gene-association file (GAF 2.2)                 -> tair.gaf.gz
#   - GO ontology (go-basic.obo)                                         -> go-basic.obo
# and builds np_to_locus.tsv plus the BLAST database athdb.
#
# With the argument "kegg" it instead downloads the KEGG REST tables
# (ath gene -> pathway links, pathway names). KEGG data have their own terms of
# use (https://www.kegg.jp/kegg/legal.html) and are not redistributed here. Without
# them, step 10d keeps the archived results/09_motif_enrichment/kegg_enrichment.tsv.
#
# GAF, OBO and KEGG are living resources. The GAF (generated 2026-05-21) and OBO
# (retrieved 2026-09-13) used for the article are included in the Zenodo data record.
# KEGG was retrieved on 2026-09-13; a later download can give different values
# (docs/REPRODUCIBILITY.md).
# Existing files are never overwritten.
# Usage: bash scripts/10a_enrichment_references.sh [kegg]
# ============================================================
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
D=resources/enrichment
mkdir -p "$D"
NCBI=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/735/GCF_000001735.4_TAIR10.1
get() { [ -s "$D/$1" ] && echo "[keep] $D/$1" || { echo "[get ] $D/$1"; curl -fsSL --retry 3 -o "$D/$1" "$2"; }; }

if [ "${1:-}" = kegg ]; then
    get kegg_link_pathway_ath.txt "https://rest.kegg.jp/link/pathway/ath"
    get kegg_pathway_names.txt    "https://rest.kegg.jp/list/pathway/ath"
    if ! md5sum --status -c - <<EOF
6518f6853f13ecaeb1e6adb5f9de4093  $D/kegg_link_pathway_ath.txt
cef733f8a62ba6e0d2193ead72d2e338  $D/kegg_pathway_names.txt
EOF
    then echo "[note] KEGG has changed since the article's copy (2026-09-13); KEGG enrichment values can differ (docs/REPRODUCIBILITY.md)"; fi
    exit 0
fi

get ath_pep.faa.gz         "$NCBI/GCF_000001735.4_TAIR10.1_protein.faa.gz"
get TAIR10_genomic.gff.gz  "$NCBI/GCF_000001735.4_TAIR10.1_genomic.gff.gz"
get tair.gaf.gz            "https://current.geneontology.org/annotations/tair.gaf.gz"
get go-basic.obo           "https://purl.obolibrary.org/obo/go/go-basic.obo"

# RefSeq protein accession -> AGI locus
[ -s "$D/np_to_locus.tsv" ] || python scripts/setup/build_np_map.py

# BLAST protein database
if [ ! -s "$D/athdb.pin" ]; then
    gzip -dc "$D/ath_pep.faa.gz" > "$D/ath_pep.faa"
    makeblastdb -in "$D/ath_pep.faa" -dbtype prot -out "$D/athdb" -logfile "$D/makeblastdb.log"
fi
echo "[DONE] proteins in athdb: $(gzip -dc "$D/ath_pep.faa.gz" | grep -c '>')"
