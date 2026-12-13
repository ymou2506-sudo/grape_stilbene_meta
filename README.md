# grape_stilbene_meta

Analysis code for

> Yang X., Yang M. **Stilbene synthase induction is a reproducible response to powdery mildew but not a general stress response in grapevine: a meta-analysis of 13 transcriptome studies.**

A purely computational study: 17 public grapevine stress/elicitor transcriptome studies
were audited, 13 studies (521 samples: 467 RNA-seq, 54 microarray) were re-processed
against one reference, analysed per study, combined by random-effects meta-analysis and
integrated with co-expression (WGCNA), machine learning and promoter-motif evidence to
rank candidate regulators of stilbene synthase (STS) genes.

* **Code** (this repository): MIT licence.
* **Data archive** (Zenodo, [doi:10.5281/zenodo.25119067](https://doi.org/10.5281/zenodo.25119067), latest version): this
  repository plus the files too large for git - the 521-sample gene-level TPM and count
  matrices, the reference and annotation files used, the BLAST search output and the
  dated copies of the GO annotation used. With it, the results can be regenerated
  without downloading raw reads (KEGG: see the next point).
* **KEGG**: the KEGG pathway tables are not redistributed, because KEGG has its own
  [terms of use](https://www.kegg.jp/kegg/legal.html). By default step 10d keeps the archived
  enrichment result (`results/09_motif_enrichment/kegg_enrichment.tsv`). To recompute it, run
  `bash scripts/10a_enrichment_references.sh kegg` first; KEGG is updated continuously, so
  the values can differ from the article (KEGG retrieved 2026-09-13; see
  `docs/REPRODUCIBILITY.md`).
* **Raw data**: NCBI SRA/GEO and figshare; accessions in `datasets/studies.tsv`.

## Repository layout

```
config/       config.yaml (paths, thresholds), samplesheet.tsv (all runs),
              samplesheet.clean.tsv (samples analysed), exclude_studies.tsv
datasets/     studies.tsv (study registry), dataset_list.md (inventory)
envs/         environment.yml, requirements*.txt, install_r_packages.R, R_sessionInfo.txt
scripts/      numbered pipeline steps (below); scripts/setup/ builds reference/ID tables
resources/    curated small tables: ID maps (catalogue/, old_ids/), TF annotation and
              literature edges (ref/), Arabidopsis protein-to-locus table (enrichment/)
results/      outputs of every step (large matrices in the Zenodo archive)
workflow/     Snakefile (steps 03-15)
run_pipeline.sh   one-command re-run of steps 03-15
```

## Software

R 4.5.2 (Bioconductor 3.22: DESeq2 1.50.2, limma 3.66.0, tximport 1.38.2, affy 1.88.0,
makecdfenv 1.86.0; CRAN: metafor 5.0-1, WGCNA 1.74, data.table 1.18.6.1);
Python 3.10.13 (scikit-learn 1.7.2, XGBoost 3.2.0, pandas 2.3.3, NumPy 2.2.6, SciPy 1.15.3,
statsmodels 0.15.0, NetworkX 3.4.2, matplotlib 3.10.9); Salmon 2.7.0, fastp 1.3.6,
NCBI BLAST+ 2.9.0, aria2 1.35.0, sra-tools 3.x.

```bash
conda env create -f envs/environment.yml && conda activate grape-meta
Rscript envs/install_r_packages.R
```

All scripts are run from the repository root. All random seeds are fixed (ML importances:
seeds 0-49; LOSO: seeds 0-19), so reruns give identical tables.

## Reproducing the results

**A. From the expression matrices (about 1.5 h on 8-16 cores; the 50-seed ML step dominates).** The git
repository alone is not enough: unpack the Zenodo archive (it contains this code plus
`results/03_matrix/gene_tpm.tsv` and `gene_counts.tsv`, the microarray files and the
promoter and protein FASTA files) and run from its top directory

```bash
bash run_pipeline.sh --from 04   # or, from the snakemake env (envs/environment.yml):
                                 #   snakemake -s workflow/Snakefile --cores 8
```

Step 10b (BLASTp, ~30 min) is skipped automatically if its output is present.

**B. From the Salmon quantifications.** The Zenodo archive also contains
`results/02_quant/` (the `quant.sf` file and Salmon metadata of every run) and the
reference GTF. Run `bash run_pipeline.sh`.
Step 09 (S06) needs these files; path A keeps the archived S06 tables instead.

**C. From raw reads (~490 GB, days of download).**

```bash
python scripts/00_fetch_sra_metadata.py          # run tables -> config/samplesheet.tsv
python scripts/setup/annotate_samplesheet.py     # control/treatment, time, genotype
bash   scripts/01b_parallel_download.sh          # ENA/SRA download + fastp (S02: first 8 M R2 reads)
python scripts/01d_download_s06_figshare.py      # S06 figshare archives
bash   scripts/setup/download_reference.sh       # Ensembl Plants release 60 transcripts + GTF
python scripts/setup/build_aug_transcriptome.py  # + VCost v4.3 genes missing from release 60
bash   scripts/setup/build_aug_index.sh          # Salmon index (k = 31, --keepDuplicates)
bash   scripts/02b_parallel_quant.sh             # Salmon quantification (--gcBias)
bash   run_pipeline.sh
```

The microarray studies use GEO files placed in `results/03_microarray/` (S01 CEL files and
the GPL11004 CDF, S08 Agilent `gProcessedSignal` files, S11 NimbleGen `calls` files; list
in `datasets/studies.tsv`).

## Pipeline steps and where they appear in the article

| Step | Script | What it does | Article |
|---|---|---|---|
| 00-01 | `00_fetch_sra_metadata.py`, `01*_download*` | run metadata, download, fastp QC; S02 pseudo-bulk proxy; S06 figshare | Methods 2.1-2.3 |
| 02 | `02_quantify_salmon.sh`, `02b_parallel_quant.sh` | Salmon against the augmented PN40024.v4 transcriptome | 2.3 |
| 03 | `03_build_expression_matrix.R` | tximport gene matrices; drops zero-count (S14) and excluded (S06) samples | 2.3 |
| 04 | `04_deg_per_study.R`; `04a-c_microarray_*.R` | DESeq2 per study (`~ genotype + group` when needed); limma for S01/S08/S11 | 2.3-2.4 |
| 05 | `05_meta_analysis.R` | REML random-effects meta-analysis per gene (>= 3 studies) | 2.5, Table S1 |
| 06 | `06_wgcna.R` | signed WGCNA on within-study z-scores; STS module | 2.7, Table S2 |
| 07 | `07_ml_screening.py` | RF + LASSO + SVM-RFE + XGBoost importance (rank-averaged over 50 seeds); leave-one-study-out AUC (20 seeds) | 2.8 |
| 08 | `08_grn_prediction.py` | consensus ranking of the three evidence streams; network | 2.9, Table S3 |
| 09 | `09_s06_tpm.R` | S06 gene-level TPM and differential table | 2.2 |
| 10a-b | `10a_enrichment_references.sh`, `10b_blastp_orthology.sh` | Arabidopsis references; longest-isoform BLASTp | 2.11 |
| 10c | `10c_motif_scan.py` | promoter motif scan (3 kb), Fisher tests | 2.10, Table S4 |
| 10d | `10d_go_kegg_enrichment.py` | GO/KEGG over-representation | 2.11, Table S5 |
| 11a-d | `11*_fig*.py` | figures of release v1.0.0 (`results/08_figures/`); three are still used: workflow (`fig2_workflow`), network (`fig5_network`), funnel plots and Egger tests (`fig9_funnel_egger`) | 2.12, Figs S1, S3, S4 |
| 13a | `13a_robustness_meta.R` | STS family total per study and pooled; stress-class subgroups; leave-one-out and other refits | 2.4-2.6, Figs 2, S5A, Table S6 |
| 13b | `13b_robustness_promoter_ranking.py` | promoter tests corrected for tandem duplication and GC; ranking rules; recovery of published regulators; STS-only classifier baseline | 2.8-2.10, Figs 3, S5B, S5D, Table S6 |
| 13c-d | `13c_baseline_heterogeneity.R`, `13d_baseline_validation.R` | STS level in controls as a source of heterogeneity, and its checks; genome-wide Hartung-Knapp tests | 2.5-2.6, Figs 2B, S5C, Table S6 |
| 14 | `14_manuscript_figures.py` | Figures 1-6, S2 and S5 at print size | Figs 1-6, S2, S5 |
| 15 | `12_supplementary_tables.py` | Supplementary Tables S1-S6 workbook (runs last) | Tables S1-S6 |

Parameters are in `config/config.yaml` (steps 03-08) or at the top of each script.

## Reference and identifier resources

Gene identifiers follow VCost v4 (e.g. `Vitvi18g04695`). Ensembl Plants release 60 lacks
about 270 VCost v4.3 genes, including much of the chr16 STS cluster, so their transcripts
are appended to the Salmon reference (`scripts/setup/build_aug_transcriptome.py`). The
VCost v4.3 annotation, feature FASTA files and the PN40024 T2T equivalence table were
obtained from the Grapedia portal; because those downloads are not versioned, the files
used are included in the Zenodo archive. `scripts/setup/` documents how the identifier maps
in `resources/catalogue/` and `resources/old_ids/` (microarray probes and legacy 12X ids
to VCost v4) and the transcription-factor annotation (`resources/ref/vv_tf_annotation.tsv`,
descriptor-based, PlantTFDB family names) were built.

## Key outputs

* `results/04_meta/meta_robust_up.tsv` - induced genes (FDR < 0.05, pooled log2FC > 0)
* `results/06_ml/loso_auc.tsv` - leave-one-study-out AUC per held-out study
* `results/07_grn/final_candidate_ranking.tsv` - consensus regulator ranking
* `results/07_grn/stilbene_regulatory_network.graphml` - network (Cytoscape)
* `results/07_grn/tf_sts_coexpression.tsv` - correlation of each transcription factor with the STS genes
* `results/09_motif_enrichment/` - promoter-motif, GO and KEGG enrichment
* `results/13_robustness/` - robustness analyses
* `results/14_manuscript_figures/` - Figures 1-6, S2 and S5; `results/12_supplementary_tables/` - Tables S1-S6

`docs/REPRODUCIBILITY.md` reports an independent clean re-run of the whole pipeline and how
its outputs compare with the article.

## Citation and contact

See `CITATION.cff`. For questions about the code, please open an issue in this repository.
Correspondence about the article: Mingqiang Yang (address in the article).
