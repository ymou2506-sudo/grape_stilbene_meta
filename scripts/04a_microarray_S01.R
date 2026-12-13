#!/usr/bin/env Rscript
# 04a_microarray_S01.R
# S01, GSE42312: Affymetrix GrapeGen array (GPL11004); Monastrell suspension cells,
# control / MeJA / cyclodextrin / MeJA + cyclodextrin x 0 h / 24 h, n = 3.
# Text CDF -> cdfenv -> RMA -> limma; each elicitor vs control at 24 h. The value
# entering the meta-analysis is the mean elicitor effect ((MJ + CD + MJCD)/3 - C at 24 h).
suppressPackageStartupMessages({
  library(affy); library(makecdfenv); library(limma); library(data.table)
})
ROOT <- "."
DIR  <- file.path(ROOT, "results/03_microarray/s01")
MAP  <- file.path(ROOT, "resources/catalogue/map_vvtu_to_v4.tsv")
OUTM <- file.path(ROOT, "results/04_meta"); dir.create(OUTM, showWarnings = FALSE, recursive = TRUE)
OUT  <- file.path(ROOT, "results/04_microarray/S01"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
TMP  <- file.path(DIR, "cels"); dir.create(TMP, showWarnings = FALSE)

# ---------- 1. decompress CEL files ----------
cels <- list.files(TMP, pattern = "\\.CEL$", full.names = TRUE)
if (length(cels) < 24) {
  gz <- list.files(DIR, pattern = "\\.CEL\\.gz$", full.names = TRUE)
  for (f in gz) {
    dest <- file.path(TMP, sub("\\.gz$", "", basename(f)))
    if (!file.exists(dest)) system2("gzip", c("-dc", shQuote(f)), stdout = dest)
  }
  cels <- list.files(TMP, pattern = "\\.CEL$", full.names = TRUE)
}
stopifnot(length(cels) == 24)

# ---------- 2. text CDF -> cdfenv, then register it ----------
CDF <- "GrapeGena520510F"
cdffile <- file.path(DIR, "GPL11004_GrapeGena520510F.cdf")
if (!file.exists(cdffile))
  system2("gzip", c("-dc", shQuote(paste0(cdffile, ".gz"))), stdout = cdffile)
cdfenv <- make.cdf.env(filename = "GPL11004_GrapeGena520510F.cdf",
                       cdf.path = DIR, compress = FALSE, verbose = FALSE)
ab <- ReadAffy(filenames = cels)
ab@cdfName <- CDF
# register the custom CDF: affy looks it up through the BioC$affy$probesloc environment entry
cdfholder <- new.env(parent = emptyenv())
assign(CDF, cdfenv, envir = cdfholder)
opt <- getOption("BioC")
opt$affy$probesloc <- c(list(list(what = "environment", where = cdfholder)),
                        opt$affy$probesloc)
options(BioC = opt)
cat("RMA normalisation...\n")
E <- rma(ab, verbose = FALSE)
ex <- exprs(E)
cat("RMA matrix:", nrow(ex), "probesets x", ncol(ex), "samples\n")

# ---------- 3. annotation (groups are encoded in the file names) ----------
base <- sub("\\.CEL$", "", basename(cels))
gsm  <- sub("^(GSM[0-9]+)_.*$", "\\1", base)
code <- sub("^GSM[0-9]+_([0-9]+)([A-Z]+)[0-9]$", "\\1_\\2", base)
colnames(ex) <- gsm
pd <- data.frame(row.names = gsm,
                 time  = ifelse(startsWith(code, "0"), "t0", "t24"),
                 treat = sub("^[0-9]+_", "", code))
pd$grp  <- factor(paste0(pd$time, ".", pd$treat))
pd$treat <- relevel(factor(pd$treat), ref = "C")
print(pd)

design <- model.matrix(~ 0 + grp, data = pd)
colnames(design) <- levels(pd$grp)
fit <- lmFit(ex, design)
cm <- makeContrasts(
  MJ_24   = t24.MJ   - t24.C,
  CD_24   = t24.CD   - t24.C,
  MJCD_24 = t24.MJCD - t24.C,
  elicitor_mean_24 = (t24.MJ + t24.CD + t24.MJCD) / 3 - t24.C,
  levels = design)
fit2 <- eBayes(contrasts.fit(fit, cm))
for (cf in colnames(cm)) {
  tt <- topTable(fit2, coef = cf, number = Inf, sort.by = "P")
  fwrite(tt, file.path(OUT, paste0("S01_limma_", cf, ".tsv")), sep = "\t",
         row.names = TRUE)
  cat(cf, "FDR<0.05:", sum(tt$adj.P.Val < 0.05), "\n")
}

# ---------- 4. probeset -> v4 gene (mean elicitor effect), input to step 05 ----------
gmap <- fread(MAP, data.table = FALSE)
p2v4 <- setNames(gmap$v4_gene, gmap$probeset)
tt <- topTable(fit2, coef = "elicitor_mean_24", number = Inf, sort.by = "P")
tt$probeset <- rownames(tt)
tt$gene_id <- p2v4[tt$probeset]
fwrite(tt, file.path(OUT, "S01_limma_elicitor_mean_24_full.tsv"), sep = "\t")
m <- tt[!is.na(tt$gene_id), ]
m <- m[order(-abs(m$t)), ]; m <- m[!duplicated(m$gene_id), ]
deg <- data.table(gene_id = m$gene_id, log2fc = m$logFC,
                  lfcse = abs(m$logFC / m$t), pvalue = m$P.Value,
                  padj = m$adj.P.Val, study = "S01")
fwrite(deg, file.path(OUT, "S01_deg.tsv"), sep = "\t")
cat(sprintf("[S01] mean elicitor effect: up=%d down=%d; v4 genes mapped %d\n",
            sum(deg$padj < 0.05 & deg$log2fc > 0),
            sum(deg$padj < 0.05 & deg$log2fc < 0), nrow(deg)))
cat("[DONE]\n")
