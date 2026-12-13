#!/usr/bin/env Rscript
# 09_s06_tpm.R - S06 (V. piasezkii Baishui-40 time course; excluded from the primary
# synthesis) from its Salmon quantifications:
#   results/08_figures/s06_gene_tpm.tsv            gene-level TPM (Figure 8)
#   results/04_meta/excluded_studies/S06_deg.tsv   inoculated vs 0 hpi, DESeq2 exactly as in
#                                                  step 04 (Supplementary Methods)
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))
suppressPackageStartupMessages({ library(tximport); library(DESeq2); library(data.table); library(yaml) })
cfg <- yaml::read_yaml("config/config.yaml")
samp <- fread("config/samplesheet.tsv")[study_id == "S06"]
qf <- file.path(cfg$paths$quant_dir, samp$run, "quant.sf"); names(qf) <- samp$run
stopifnot(all(file.exists(qf)))

gtf <- fread(cmd = paste("grep -v '^#'", cfg$reference$annotation_gtf), sep = "\t", header = FALSE,
             col.names = c("seq","src","feat","start","end","score","strand","frame","attr"))
tx <- gtf[feat == "transcript"]
tx[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
tx[, gene_id       := sub('.*gene_id "([^"]+)".*',       "\\1", attr)]
tx2gene <- unique(tx[, .(transcript_id = sub("\\..*", "", transcript_id),
                         gene_id       = sub("\\..*", "", gene_id))])
sup <- fread(file.path(cfg$paths$ref_dir, "tx2gene_supplement.tsv"))
tx2gene <- unique(rbindlist(list(tx2gene, sup[, .(transcript_id, gene_id)])))
qhdr <- fread(qf[1], select = 1)$Name
miss_tx <- setdiff(qhdr, tx2gene$transcript_id)
if (length(miss_tx)) {
  base_tx <- sub("\\.[0-9]+\\.[0-9a-f]{8}$", "", miss_tx)
  alias <- tx2gene[match(base_tx, transcript_id)]
  alias[, transcript_id := miss_tx]
  alias <- alias[!is.na(gene_id)]
  tx2gene <- unique(rbindlist(list(tx2gene, alias[, .(transcript_id, gene_id)])))
}
txi <- tximport(qf, type = "salmon", tx2gene = tx2gene, txOut = FALSE,
                countsFromAbundance = "lengthScaledTPM")   # as in step 03
dir.create("results/08_figures", recursive = TRUE, showWarnings = FALSE)
fwrite(as.data.table(txi$abundance, keep.rownames = "gene_id"),
       "results/08_figures/s06_gene_tpm.tsv", sep = "\t")
cat("[DONE] S06 TPM:", nrow(txi$abundance), "genes x", ncol(txi$abundance), "samples\n")

# per-study differential table, same procedure and filters as 04_deg_per_study.R.
# lengthScaledTPM counts depend on the set of samples imported together; as in the
# original analysis, S06 is imported together with the samples of the primary matrix.
prim <- fread("config/samplesheet.clean.tsv")$run
qf_all <- c(file.path(cfg$paths$quant_dir, prim, "quant.sf"), qf)
names(qf_all) <- c(prim, names(qf))
cnt <- tximport(qf_all, type = "salmon", tx2gene = tx2gene, txOut = FALSE,
                countsFromAbundance = "lengthScaledTPM")$counts[, samp$run]
cld <- data.frame(group = factor(samp$group, levels = c("control", "treatment")))
dds <- DESeqDataSetFromMatrix(countData = round(cnt), colData = cld,
                              design = ~ group)
dds <- dds[rowSums(counts(dds) >= 10) >= cfg$deg$min_reps, ]
dds <- DESeq(dds, quiet = TRUE)
r <- results(dds, contrast = c("group", "treatment", "control"))
dt <- data.table(gene_id = rownames(r), log2fc = r$log2FoldChange, lfcse = r$lfcSE,
                 pvalue = r$pvalue, padj = r$padj, study = "S06")
dir.create(file.path(cfg$paths$meta_dir, "excluded_studies"), recursive = TRUE, showWarnings = FALSE)
fwrite(dt, file.path(cfg$paths$meta_dir, "excluded_studies", "S06_deg.tsv"), sep = "\t")
cat("[DONE] S06 differential table:", nrow(dt), "genes\n")
