#!/usr/bin/env Rscript
# 04c_microarray_S11.R
# S11, GSE59436: NimbleGen 090918_Vitus_exp array; berry skin, UV-C vs dark, 1 h, n = 3.
# calls.txt files are already gene level (PM_AVG per transcript); log2 + quantile -> limma.
# SEQ_IDs such as CHR10_GSVIVT00006725001_T01 (Genoscope 8x/12X ids) are mapped to VCost v4.
suppressPackageStartupMessages({ library(limma); library(data.table) })
ROOT <- "."
DIR  <- file.path(ROOT, "results/03_microarray/s11")
MAP  <- file.path(ROOT, "resources/catalogue/map_gsvivg000_to_v4.tsv")
OUTM <- file.path(ROOT, "results/04_meta"); dir.create(OUTM, showWarnings = FALSE, recursive = TRUE)
OUT  <- file.path(ROOT, "results/04_microarray/S11"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

calls <- list.files(DIR, pattern = "calls\\.txt\\.gz$", full.names = TRUE)
stopifnot(length(calls) == 6)
read_call <- function(f) {
  d <- fread(cmd = paste("gzip -dc", shQuote(f)), header = TRUE, sep = "\t",
             data.table = FALSE, showProgress = FALSE)
  setNames(d$PM_AVG, d$SEQ_ID)
}
mats <- lapply(calls, read_call)
pn <- names(mats[[1]])
stopifnot(all(sapply(mats, function(x) identical(names(x), pn))))
E <- do.call(cbind, mats)
rownames(E) <- pn
gsm <- sub("^(GSM[0-9]+)_.*$", "\\1", basename(calls))
colnames(E) <- gsm
cat("expression matrix:", nrow(E), "genes x", ncol(E), "samples\n")

# sample annotation (GEO titles): dark_1hour rep1-3 / uv_1hour rep1-3
pd <- data.frame(
  row.names = gsm,
  group = factor(c("dark","dark","dark","uv","uv","uv"), levels = c("dark","uv")))
print(pd)

# preprocessing
E[E <= 0] <- NA
E <- log2(E)
E <- normalizeBetweenArrays(E, method = "quantile")
allna <- rowSums(is.na(E)) == ncol(E)
if (any(allna)) E <- E[!allna, ]
for (i in which(rowSums(is.na(E)) > 0)) {
  x <- E[i, ]; E[i, is.na(x)] <- median(x, na.rm = TRUE)
}

design <- model.matrix(~ group, data = pd)
fit <- eBayes(lmFit(E, design))
tt <- topTable(fit, coef = "groupuv", number = Inf, sort.by = "P")
tt$old_gene <- sub("^CHR[0-9A-Z]+_(GSVIVT[0-9]+)_T[0-9]+$",
                   "\\1", rownames(tt))
tt$old_gene <- sub("^GSVIVT", "GSVIVG", tt$old_gene)

gmap <- fread(MAP, data.table = FALSE)
g2v4 <- setNames(gmap$v4_gene, gmap$old_gene)
# JGVV and other gene models: map from BLAST of the 60-mer probes against the augmented transcriptome
NMAP <- file.path(ROOT, "resources/catalogue/map_nimble_seqid_to_v4.tsv")
nmap <- fread(NMAP, data.table = FALSE)
n2v4 <- setNames(nmap$v4_gene, nmap$seq_id)
gene_of <- function(seqid, oldg) {
  if (grepl("^GSVIVG", oldg) && !is.na(g2v4[oldg])) return(g2v4[oldg])
  if (!is.na(n2v4[seqid])) return(n2v4[seqid])
  NA_character_
}
tt$gene_id <- mapply(gene_of, rownames(tt), tt$old_gene, USE.NAMES = FALSE)
tt <- tt[order(-abs(tt$t)), ]
mapped <- tt[!is.na(tt$gene_id), ]; mapped <- mapped[!duplicated(mapped$gene_id), ]

# DEG table in the RNA-seq format (input to step 05)
deg <- data.table(gene_id = mapped$gene_id,
                  log2fc  = mapped$logFC,
                  lfcse   = abs(mapped$logFC / mapped$t),
                  pvalue  = mapped$P.Value,
                  padj    = mapped$adj.P.Val,
                  study   = "S11")
fwrite(deg, file.path(OUT, "S11_deg.tsv"), sep = "\t")
fwrite(tt,  file.path(OUT, "S11_limma_groupuv_full.tsv"), sep = "\t")
cat(sprintf("[S11] DEG FDR<0.05 up=%d down=%d; v4 genes mapped %d\n",
            sum(deg$padj < 0.05 & deg$log2fc > 0),
            sum(deg$padj < 0.05 & deg$log2fc < 0), nrow(deg)))
cat("[DONE]\n")
