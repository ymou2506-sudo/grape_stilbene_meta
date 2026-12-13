#!/usr/bin/env Rscript
# ============================================================
# 03_build_expression_matrix.R
# Aggregate Salmon quant.sf files into gene-level TPM and count matrices
# (tximport, countsFromAbundance = "lengthScaledTPM").
# Input : results/02_quant/<run>/quant.sf, config/samplesheet.tsv,
#         config/exclude_studies.tsv, resources/ref/*.gtf + tx2gene_supplement.tsv
# Output: results/03_matrix/gene_tpm.tsv, gene_counts.tsv,
#         excluded_zero_samples.tsv, excluded_study_samples.tsv,
#         config/samplesheet.clean.tsv (samples entering the analysis)
# ============================================================
# run from the repository root regardless of the calling directory
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))

suppressPackageStartupMessages({
  library(tximport); library(data.table); library(yaml)
})
cfg <- yaml::read_yaml("config/config.yaml")

# --- 1. sample sheet ---
samp <- fread("config/samplesheet.tsv")
samp <- samp[!is.na(run) & run != ""]
samp[, run := as.character(run)]
quant_files <- file.path(cfg$paths$quant_dir, samp$run, "quant.sf")
names(quant_files) <- samp$run
ok <- file.exists(quant_files)
if (!all(ok)) {
  warning(sprintf("[WARN] %d/%d runs are not quantified; building the matrix from the %d available (run steps 01/02 first)",
                  sum(!ok), length(ok), sum(ok)))
  quant_files <- quant_files[ok]
  samp <- samp[ok]
}
stopifnot(length(quant_files) > 0)

# --- 1b. drop samples with zero assigned reads (e.g. 3'-DGE tag-seq, S14) ---
tot <- vapply(quant_files, function(f) sum(fread(f, select = "NumReads")$NumReads), numeric(1))
zero <- names(which(tot == 0))
if (length(zero)) {
  cat("[INFO] dropping samples with zero assigned reads (not quantifiable by the transcript pipeline, typically 3'-DGE tag-seq):\n")
  cat("      ", paste(zero, collapse = ", "), "\n")
  dir.create(cfg$paths$matrix_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(data.table(run = zero, total_numreads = 0,
                    reason = "salmon_zero_numreads_tagseq_excluded"),
         file.path(cfg$paths$matrix_dir, "excluded_zero_samples.tsv"), sep = "\t")
  keep <- setdiff(names(quant_files), zero)
  quant_files <- quant_files[keep]
  samp <- samp[run %in% keep]
}

# --- 1c. study-level exclusion from the primary synthesis (config/exclude_studies.tsv) ---
excl_f <- "config/exclude_studies.tsv"
if (file.exists(excl_f)) {
  excl <- fread(excl_f)
  hit <- samp$study_id %in% excl$study_id
  if (sum(hit)) {
    cat("[INFO] excluding studies listed in config/exclude_studies.tsv from the primary matrix:\n")
    for (sid in unique(samp$study_id[hit])) {
      why <- excl[study_id == sid, reason][1]
      cat(sprintf("       %s  n=%d  reason: %s\n", sid,
                  sum(samp$study_id == sid), why))
    }
    dir.create(cfg$paths$matrix_dir, recursive = TRUE, showWarnings = FALSE)
    ex_dt <- merge(samp[hit], excl[, .(study_id, reason)], by = "study_id")
    fwrite(ex_dt, file.path(cfg$paths$matrix_dir, "excluded_study_samples.tsv"), sep = "\t")
    samp <- samp[!hit]
    quant_files <- quant_files[samp$run]
  }
}

# --- 2. transcript-to-gene map (parsed from the GTF) ---
gtf <- fread(cmd = paste("grep -v '^#'", cfg$reference$annotation_gtf),
             sep = "\t", header = FALSE,
             col.names = c("seq","src","feat","start","end","score","strand","frame","attr"))
tx <- gtf[feat == "transcript"]
tx[, transcript_id := sub('.*transcript_id "([^"]+)".*', "\\1", attr)]
tx[, gene_id       := sub('.*gene_id "([^"]+)".*',       "\\1", attr)]
tx2gene <- unique(tx[, .(transcript_id = sub("\\..*", "", transcript_id),
                         gene_id       = sub("\\..*", "", gene_id))])
# supplementary v4.3 transcripts (genes absent from Ensembl release 60, e.g. the STS cluster)
supp_tx2g <- file.path(cfg$paths$ref_dir, "tx2gene_supplement.tsv")
if (file.exists(supp_tx2g)) {
  sup <- fread(supp_tx2g)
  tx2gene <- unique(rbindlist(list(tx2gene, sup[, .(transcript_id, gene_id)])))
  cat("[INFO] added", nrow(sup), "supplementary v4.3 transcript mappings; total", nrow(tx2gene), "\n")
}
# With --keepDuplicates, duplicated sequences carry a .<n>.<8-hex hash> suffix in
# quant.sf; map such names back to the gene of their base transcript.
qhdr <- fread(quant_files[1], select = 1)$Name
miss_tx <- setdiff(qhdr, tx2gene$transcript_id)
if (length(miss_tx)) {
  base_tx <- sub("\\.[0-9]+\\.[0-9a-f]{8}$", "", miss_tx)
  alias <- tx2gene[match(base_tx, transcript_id)]
  alias[, transcript_id := miss_tx]
  alias <- alias[!is.na(gene_id)]
  tx2gene <- unique(rbindlist(list(tx2gene, alias[, .(transcript_id, gene_id)])))
  cat("[INFO] duplicate-suffix transcript aliases:", nrow(alias), "\n")
}
txi <- tximport(quant_files, type = "salmon", tx2gene = tx2gene,
                txOut = FALSE, countsFromAbundance = "lengthScaledTPM")

# --- 3. write gene-level matrices ---
dir.create(cfg$paths$matrix_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(as.data.table(txi$abundance, keep.rownames = "gene_id"),
       file.path(cfg$paths$matrix_dir, "gene_tpm.tsv"), sep = "\t")
fwrite(as.data.table(txi$counts, keep.rownames = "gene_id"),
       file.path(cfg$paths$matrix_dir, "gene_counts.tsv"), sep = "\t")
fwrite(samp, "config/samplesheet.clean.tsv", sep = "\t")
cat("[DONE] gene-level matrices written to", cfg$paths$matrix_dir, "\n")
cat("  genes:", nrow(txi$abundance), " samples:", ncol(txi$abundance), "\n")
