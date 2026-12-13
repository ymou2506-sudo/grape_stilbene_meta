# Reproducibility report

Before the code was released, the complete pipeline (steps 03-12) was re-run from the
Salmon quantifications in a new, empty directory with the code and environment in this
repository (R 4.5.2 / Bioconductor 3.22, Python 3.10.13; `envs/`). The outputs were
compared with those used for the original submission.

## Reproduced exactly

| Output | Comparison |
|---|---|
| `results/03_matrix/gene_counts.tsv`, `gene_tpm.tsv` (35,448 genes x 467 RNA-seq samples) | identical |
| `config/samplesheet.clean.tsv` | identical |
| `results/04_meta/all_studies_deg.tsv` (206,876 gene-study effects) | identical |
| `results/04_microarray/S01, S08, S11` | identical |
| `results/04_meta/meta_effects.tsv` (23,870 genes), `meta_robust_up.tsv` (749 genes), `marker_genes_check.tsv` | identical |
| `results/05_wgcna/` (STS module, module-trait correlations) | identical |
| `results/06_ml/loso_auc.tsv` with the original single-seed procedure (weighted mean 0.855) | identical (the released code repeats LOSO over 20 seeds, see below) |
| `results/09_motif_enrichment/motif_enrichment.tsv`, STS promoter motif tables | identical |
| S06 gene-level TPM (Figure 8) and S06 differential table (`results/04_meta/excluded_studies/S06_deg.tsv`) | identical (the S06 table is now produced by `scripts/09_s06_tpm.R`) |

## Changed during the code review

1. **Machine-learning importance ranking (step 07).**
   The importance ranking used for the original submission came from one fit per model;
   LASSO and XGBoost were unseeded, so it could not be regenerated exactly. It also included an XGBoost model that the code ran
   whenever the package was installed, although the Methods described three models.
   Re-running with different seeds showed that a single fit over 21,730 features ranks
   individual genes unstably. With 500 trees, a random forest gives non-zero importance
   to only about 10,000 genes, so a gene's percentile can jump between about 0.27 and
   0.99 depending on the seed. LASSO and XGBoost are sparse, with the same effect.
   Changes made:
   * XGBoost is now an explicit, documented fourth model.
   * RF, LASSO and XGBoost are refitted with 50 seeds (0-49). The four-model mean
     percentile rank is computed for each seed and then averaged. Averaging per-seed
     ranks converges; averaging raw sparse importances first did not (two 25-seed
     sets: Spearman 0.78).
   * Leave-one-study-out validation is repeated with 20 seeds. The AUC is reported as
     mean +/- SD (`loso_auc.tsv`, `loso_auc_by_seed.tsv`).
   Stability: two independent sets of 25 seeds give consensus rankings with Spearman
   0.977 and the same leading transcription factors (VvWRKY03, Vitvi07g01929,
   VvWRKY35, VvWRKY24, VvWRKY08).
   Effect on the article:
   * VvWRKY03 remains the top-ranked TF (consensus 0.874, previously 0.864).
   * Table 2 changes: VvWRKY35, VvbZIP14 and VvNAC26 rise; VvMYB167 and VvHSFB3 drop
     but stay in Tier 1; VvWRKY11 leaves Tier 1; a PLATZ-family TF (Vitvi02g00704)
     enters.
   * VviTCP14's consensus score falls from 0.584 to 0.289.
   * The network has 85 nodes and 1,106 edges (previously 1,145).
   * LOSO weighted mean AUC is 0.840 (range over seeds 0.819-0.867; previously 0.855
     from a single seed).
   The per-seed importances are saved (`results/06_ml/ml_importance_by_seed.tsv.gz`).

2. **BLASTp queries for GO/KEGG transfer (step 10b).** The Methods describe one
   longest-isoform protein per gene. In the original query file, the isoforms of 3,709
   multi-isoform genes (10.5 %) had been concatenated into a single sequence. The
   isoforms are now separated and the longest kept (`scripts/10b_blastp_orthology.sh`).
   Effect: robust genes with a confident Arabidopsis hit rose from 614 to 657, and
   significant terms (FDR < 0.05) from 26 to 28 GO terms and 14 to 15 KEGG pathways.
   25 of the 26 original GO terms and all 14 KEGG pathways remain significant. The one
   exception, signal transduction, now has FDR 0.056. The manuscript reports the
   updated values.

3. **Deterministic output order.** GO/KEGG tables are now sorted by FDR, p-value and
   term identifier. The ML and consensus rankings break exact ties by gene identifier.
   Previously, tied entries came out in an arbitrary order.

4. **S14.** The four S14 3'-tag-seq runs are left out either because Salmon assigns them
   zero reads (step 03 then drops them and records this in `excluded_zero_samples.tsv`)
   or because they were not quantified. Either way the matrix holds the same 467 samples.

5. **Literature edges of the network (step 08).** The curated regulators in
   `resources/ref/known_regulation_edges.tsv` were given as gene symbols. Two published
   WRKY names do not match the VCost symbols of the same genes, and the code dropped
   unresolved symbols without warning:
   * VvWRKY8 (Jiang et al. 2019; protein XP_002275576.1) is identical in sequence to the
     protein of Vitvi01g01680, the gene that VCost and Vannozzi et al. (2018) call WRKY03.
     The "WRKY8 represses STS" edge had therefore been silently dropped.
   * VvWRKY33 (Merz et al. 2015; orthologue of VqWRKY33, Liu et al. 2023; group I, chr 8,
     best Arabidopsis hit AtWRKY33) is Vitvi08g00793, which VCost and Vannozzi et al. (2018)
     call WRKY24. The "WRKY33 activates STS" edge had been attached to Vitvi11g00694, the
     gene that carries the VCost symbol WRKY33 but is a different, WRKY32-like gene.
   The edges file now names each regulator by its VCost v4 identifier and records the
   published names. Step 08 stops with an error if an identifier cannot be resolved.
   Two unused MYB14/15 -> ROMT rows, which had never been resolved, were removed.
   The network still has 85 nodes and 1,106 edges: Vitvi11g00694 left and Vitvi01g01680
   entered. The consensus ranking is unchanged. Step 08 also writes
   `tf_sts_coexpression.tsv`, the median and maximum correlation of every TF with the STS
   genes, which is reported in the article. Figures 2, 5 and 6 label the two genes with
   both names.

6. **Documentation corrections** (code unchanged). The transcription-factor
   annotation is descriptor-based (`scripts/setup/build_tf_annotation.py`). Each LOSO
   fold selects the top 100 genes, as set in `config.yaml`. 21,730 genes enter the
   classifiers and 21,788 genes are in the consensus ranking.

## Acceptance test of the released archive

On 12 December 2026 the released archive was copied to an empty directory, with no file
taken from anywhere else. The matrices, result tables, BLAST output, figures and
supplementary tables were set aside, and the whole pipeline was run from the Salmon
quantifications with `bash run_pipeline.sh` (README path B, steps 03-12).

* All steps finished. Of the 44 regenerated files compared (expression matrices, per-study
  and microarray differential tables, meta-analysis, WGCNA, ML importances and LOSO AUCs,
  consensus ranking, network, motif and GO/KEGG enrichment), 43 were byte-identical to the
  archived ones. The S06 TPM table and the BLASTp hits were also the same.
* The exception was `results/06_ml/ml_feature_ranking.tsv`. Its scores differed by at most
  1.1e-16 (floating-point rounding: the archived copy had been re-sorted and saved outside
  the pipeline), which swapped three pairs of tied genes. The consensus ranking and the
  network computed from it were byte-identical. The archive now holds the pipeline's output.
* Figures 1-9 and Tables S1-S5 were regenerated.

After this test the two KEGG pathway tables (retrieved 2026-09-13) were removed from the
archive, because KEGG has its own terms of use. The KEGG enrichment above was recomputed
from them; in the released version step 10d keeps that archived result unless the tables
are downloaded with `bash scripts/10a_enrichment_references.sh kegg`.

Steps 10a-12 of the released version were then re-run: the motif, GO and KEGG tables and the
contents of Tables S1-S5 were identical, and with the original KEGG tables put back step
10d gave the same KEGG result. With KEGG as of 13 December 2026, all 15 pathways reported
in the article remain significant (FDR < 0.05) and five more pass the threshold: four that
were just above it (FDR 0.0504-0.0506, including plant-pathogen interaction) and
ath00999, whose gene set KEGG has changed.

## Additions in version 1.1.0

Version 1.1.0 adds the robustness analyses (steps 13a-13d), the figures of the revised
article (step 14) and Table S6 (step 15). Steps 03-12 and their result tables are unchanged.
Two drawing errors were corrected: `fig3_forest` marked every RNA-seq study as a microarray
study, and the wording of `fig2_workflow` now follows the article.

On 13 December 2026 steps 13a-15 were run in a separate copy of the repository with the
archived matrices (`bash run_pipeline.sh --from 13`, about 5 min). All 17 tables in
`results/13_robustness/` were byte-identical to the archived ones, the eight figures were
identical at 150 dpi, and the contents of Tables S1-S6 were identical. The Snakemake rules
for these steps run the same commands but have not been executed separately.

`results/13_robustness/hartung_knapp.tsv` (8 MB) is in the Zenodo archive only.

## Rerunning

```bash
bash run_pipeline.sh --from 04   # from the archived expression matrices
```

All random seeds are fixed, so a rerun on the same software versions gives identical
tables.
