#!/usr/bin/env Rscript
# ============================================================
# 04_deg_per_study.R
# Per-study differential expression, treatment vs control (DESeq2).
# Design ~ group, or ~ genotype + group when a study contains several genotypes.
# Output: results/04_meta/<study>_deg.tsv and all_studies_deg.tsv
#         (log2FC, lfcSE, p, BH-adjusted p) for the meta-analysis.
# ============================================================
# run from the repository root regardless of the calling directory
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))

suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(yaml)
})
cfg <- yaml::read_yaml("config/config.yaml")
samp <- fread("config/samplesheet.clean.tsv")
counts <- fread(file.path(cfg$paths$matrix_dir, "gene_counts.tsv"))
mat <- as.matrix(counts[, -"gene_id"]); rownames(mat) <- counts$gene_id

dir.create(cfg$paths$meta_dir, recursive = TRUE, showWarnings = FALSE)
res_list <- list()

for (sid in unique(samp$study_id)) {
  s <- samp[study_id == sid]
  if (nrow(s[group == "treatment"]) < cfg$deg$min_reps ||
      nrow(s[group == "control"])   < cfg$deg$min_reps) {
    message("[SKIP] ", sid, ": too few replicates"); next
  }
  tryCatch({
  # multi-genotype studies: genotype enters the design so that germplasm differences
  # do not confound the treatment effect
  cld <- data.frame(group = factor(s$group, levels = c("control", "treatment")))
  fml <- ~ group
  if ("genotype" %in% names(s) && uniqueN(s$genotype) > 1) {
    cld$genotype <- factor(s$genotype)
    fml <- ~ genotype + group
  }
  dds <- DESeqDataSetFromMatrix(
    countData = round(mat[, s$run]),
    colData   = cld,
    design    = fml)
  dds <- dds[rowSums(counts(dds) >= 10) >= cfg$deg$min_reps, ]
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = c("group", "treatment", "control"))
  dt <- data.table(gene_id = rownames(r),
                   log2fc  = r$log2FoldChange,
                   lfcse   = r$lfcSE,
                   pvalue  = r$pvalue,
                   padj    = r$padj,
                   study   = sid)
  res_list[[sid]] <- dt
  fwrite(dt, file.path(cfg$paths$meta_dir, paste0(sid, "_deg.tsv")), sep = "\t")
  n_up   <- sum(dt$padj < cfg$deg$padj_cutoff & dt$log2fc >  cfg$deg$log2fc_cutoff, na.rm = TRUE)
  n_down <- sum(dt$padj < cfg$deg$padj_cutoff & dt$log2fc < -cfg$deg$log2fc_cutoff, na.rm = TRUE)
  cat(sprintf("[%s] DEG: up=%d down=%d\n", sid, n_up, n_down))
  TRUE
  }, error = function(e) stop("[ERROR] ", sid, ": ", conditionMessage(e), call. = FALSE))
}
deg <- rbindlist(res_list)
fwrite(deg, file.path(cfg$paths$meta_dir, "all_studies_deg.tsv"), sep = "\t")
cat("[DONE] per-study DEG tables combined\n")
