#!/usr/bin/env Rscript
# ============================================================
# 05_meta_analysis.R
# Gene-wise random-effects meta-analysis across studies (metafor::rma, REML).
# Inputs : results/04_meta/all_studies_deg.tsv (RNA-seq) and
#          results/04_microarray/S*/S*_deg.tsv (microarray studies)
# Outputs: results/04_meta/meta_effects.tsv     all genes tested in >= 3 studies
#          results/04_meta/meta_robust_up.tsv   FDR < 0.05 and pooled log2FC > 0
#          results/04_meta/marker_genes_check.tsv  positive-control STS/TF genes
# ============================================================
# run from the repository root regardless of the calling directory
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))

suppressPackageStartupMessages({
  library(metafor); library(data.table); library(yaml)
})
cfg <- yaml::read_yaml("config/config.yaml")
deg <- fread(file.path(cfg$paths$meta_dir, "all_studies_deg.tsv"))
deg[, modality := "rnaseq"]
# add the microarray studies (S01/S08/S11): results/04_microarray/Sxx/Sxx_deg.tsv
arr_files <- list.files(file.path(getwd(), "results/04_microarray"),
                        pattern = "^S[0-9]+_deg\\.tsv$",
                        full.names = TRUE, recursive = TRUE)
for (f in arr_files) {
  a <- fread(f)
  a[, modality := "microarray"]
  deg <- rbindlist(list(deg, a[, .(gene_id, log2fc, lfcse, pvalue, padj, study, modality)]),
                   fill = TRUE)
  cat("[INFO] added microarray study:", unique(a$study), "(", nrow(a), "genes )\n")
}
deg <- deg[is.finite(log2fc) & is.finite(lfcse) & lfcse > 0]

run_meta <- function(d) {
  if (uniqueN(d$study) < cfg$meta_analysis$min_studies) return(NULL)
  m <- tryCatch(
    rma(yi = log2fc, vi = lfcse^2, data = d,
        method = cfg$meta_analysis$method, slab = study),
    error = function(e) NULL)
  if (is.null(m)) return(NULL)
  data.table(gene_id   = d$gene_id[1],
             n_studies = uniqueN(d$study),
             n_rnaseq  = uniqueN(d$study[d$modality == "rnaseq"]),
             n_array   = uniqueN(d$study[d$modality == "microarray"]),
             beta      = as.numeric(m$beta),      # pooled log2FC
             se        = m$se,
             zval      = m$zval,
             pval      = m$pval,
             ci_lb     = m$ci.lb, ci_ub = m$ci.ub,
             I2        = m$I2)                    # heterogeneity (%)
}
res <- deg[, run_meta(.SD), by = gene_id]
res[, fdr := p.adjust(pval, method = "BH")]
setorder(res, pval)
fwrite(res, file.path(cfg$paths$meta_dir, "meta_effects.tsv"), sep = "\t")

# robustly up-regulated genes (evidence stream A)
sig <- res[fdr < cfg$meta_analysis$fdr_cutoff & beta > 0]
fwrite(sig, file.path(cfg$paths$meta_dir, "meta_robust_up.tsv"), sep = "\t")
cat("[DONE] meta-analysis:", nrow(sig), "genes robustly up-regulated across studies (FDR <",
    cfg$meta_analysis$fdr_cutoff, ")\n")

# positive controls: known stilbene-pathway genes should be recovered
sym <- fread("resources/catalogue/gene_symbol_unified.tsv")
s2g <- setNames(sym$gene_id, sym$symbol)
markers <- unique(c(sub("^V[qv]", "", cfg$reference$marker_genes$sts),
                    sub("^V[qv]", "", cfg$reference$marker_genes$tf_known)))
markers <- markers[markers %in% names(s2g)]
mids <- unique(s2g[markers])
hit <- res[gene_id %in% mids][order(-beta)]
# attach gene symbols
g2s <- sym[, .(symbol = paste(unique(symbol), collapse = "|")), by = gene_id]
hit <- merge(hit, g2s, by = "gene_id", all.x = TRUE, sort = FALSE)
fwrite(hit, file.path(cfg$paths$meta_dir, "marker_genes_check.tsv"), sep = "\t")
cat("[POSITIVE CONTROLS] known STS / MYB / WRKY genes:\n"); print(hit)
