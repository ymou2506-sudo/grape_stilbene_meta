#!/usr/bin/env bash
# ============================================================
# run_pipeline.sh - re-run the analysis from the Salmon quantifications
#                   (or from the expression matrices) to the figures and tables.
#
#   bash run_pipeline.sh            # steps 03-15 (needs results/02_quant + the reference GTF)
#   bash run_pipeline.sh --from 04  # start from the released expression matrices
#
# Steps 00-02 (metadata, ~490 GB of reads, Salmon) are run separately, see README.
# Every step writes its console output to logs/<step>.log and stops the run on error.
# ============================================================
set -euo pipefail
cd "$(dirname "$0")"
FROM="03"
case "${1:-}" in
    "")     ;;
    --from) FROM="${2:-}"
            [[ "$FROM" =~ ^(0[3-9]|1[0-5])[a-d]?$ ]] || { echo "usage: bash run_pipeline.sh [--from STEP]   (STEP 03-15, e.g. 04 or 10c)"; exit 2; } ;;
    *)      echo "usage: bash run_pipeline.sh [--from STEP]"; exit 2 ;;
esac
mkdir -p logs

# the large inputs are in the Zenodo archive, not in the git repository
missing=0
need() { [ -s "$1" ] || { echo "[MISSING] $1"; missing=1; }; }
if [[ "$FROM" < "04" ]]; then
    [ -d results/02_quant ] || { echo "[MISSING] results/02_quant/"; missing=1; }
    need resources/ref/Vitvi_PN40024.v4.60.gtf
else
    need results/03_matrix/gene_tpm.tsv
    need results/03_matrix/gene_counts.tsv
fi
need resources/catalogue/v4.3_on_40X_ref_promoters_standard.fasta
need resources/catalogue/v4.3_on_40X_ref_all_proteins.fasta
if [ "$missing" = 1 ]; then
    echo "These files are distributed with the Zenodo data archive (see README.md); unpack it over this directory."
    exit 1
fi

run() {           # run <step-id> <command...>
    local id="$1"; shift
    [[ "$id" < "$FROM" ]] && { echo "[skip] $id"; return; }
    echo "[$(date +%T)] $id: $*"
    if ! "$@" > "logs/$id.log" 2>&1; then
        echo "[FAIL] $id - see logs/$id.log"; tail -20 "logs/$id.log"; exit 1
    fi
}

run 03   Rscript scripts/03_build_expression_matrix.R
run 04   Rscript scripts/04_deg_per_study.R
run 04a  Rscript scripts/04a_microarray_S01.R
run 04b  Rscript scripts/04b_microarray_S08.R
run 04c  Rscript scripts/04c_microarray_S11.R
run 05   Rscript scripts/05_meta_analysis.R
run 06   Rscript scripts/06_wgcna.R
run 07   python  scripts/07_ml_screening.py
run 08   python  scripts/08_grn_prediction.py
if [ -d results/02_quant ]; then run 09 Rscript scripts/09_s06_tpm.R
else echo "[keep] 09: results/02_quant not present - using the archived S06 tables"; fi
run 10a  bash    scripts/10a_enrichment_references.sh
run 10b  bash    scripts/10b_blastp_orthology.sh
run 10c  python  scripts/10c_motif_scan.py
run 10d  python  scripts/10d_go_kegg_enrichment.py
run 11a  python  scripts/11a_fig1_fig6_fig9.py
run 11b  python  scripts/11b_fig3_fig4_fig5_fig8.py
run 11c  python  scripts/11c_fig7_motif_enrichment.py
run 11d  python  scripts/11d_fig2_workflow.py
run 13a  Rscript scripts/13a_robustness_meta.R
run 13b  python  scripts/13b_robustness_promoter_ranking.py
run 13c  Rscript scripts/13c_baseline_heterogeneity.R
run 13d  Rscript scripts/13d_baseline_validation.R
run 14   python  scripts/14_manuscript_figures.py
run 15   python  scripts/12_supplementary_tables.py      # last: Table S6 needs steps 13a-13d
echo "[$(date +%T)] all steps finished"
