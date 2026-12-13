#!/usr/bin/env Rscript
# 04b_microarray_S08.R
# S08, GSE206244: Agilent-028416 one-colour array (GPL30912); downy-mildew-tolerant
# (N23-018) and susceptible (N20-020) genotypes, inoculated vs mock, 6 h and 24 h, n = 3.
# 24 gProcessedSignal files -> log2, quantile normalisation -> limma
# (~ genotype * inoculation + time); probes collapsed GSVIVT -> VCost v4 gene.
# The inoculation main effect is exported in the same format as the RNA-seq DEG tables.
suppressPackageStartupMessages({ library(limma); library(data.table) })
ROOT <- "."
DIR  <- file.path(ROOT, "results/03_microarray/S08")
MAP  <- file.path(ROOT, "resources/catalogue/map_gsvivg010_to_v4.tsv")
OUTM <- file.path(ROOT, "results/04_meta"); dir.create(OUTM, showWarnings = FALSE, recursive = TRUE)
OUT  <- file.path(ROOT, "results/04_microarray/S08"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# ---------- 1. read the 24 Feature Extraction files ----------
files <- readLines(file.path(DIR, "files.txt"))
files <- files[grepl("gProcessedSignal", files)]
read_fe <- function(f) {
  # gProcessedSignal.txt.gz: ProbeName/SystematicName/PositionX/PositionY/gProcessedSignal
  # control probes (GE_BrightCorner, DarkCorner, ...) lack the CUST_ prefix
  d <- fread(cmd = paste("gzip -dc", shQuote(file.path(DIR, f))),
             header = TRUE, sep = "\t", data.table = FALSE, showProgress = FALSE)
  ok <- grepl("^CUST_", d$ProbeName) & grepl("^GSVIVT", d$SystematicName)
  d <- d[ok, ]
  setNames(d$gProcessedSignal, d$ProbeName)
}
mats <- lapply(files, read_fe)
# replicate spots of a probe are averaged
agg <- function(v) {
  n <- names(v)
  if (!anyDuplicated(n)) return(v)
  tapply(v, n, mean)
}
mats <- lapply(mats, agg)
pn <- names(mats[[1]])
stopifnot(all(sapply(mats, function(x) all(names(x) == pn))))
E <- do.call(cbind, mats)
rownames(E) <- pn
colnames(E) <- sub("_gProcessedSignal.txt.gz$", "", files)
cat("expression matrix:", nrow(E), "probes x", ncol(E), "samples\n")

# ---------- 2. sample annotation from file names, e.g. S_I_24_R1 ----------
sids <- colnames(E)
sp <- strsplit(sids, "_")
pd <- data.frame(
  row.names = sids,
  genotype = factor(ifelse(sapply(sp, `[`, 2) == "T", "tolerant", "susceptible")),
  inoc     = factor(ifelse(sapply(sp, `[`, 3) == "I", "inoc", "mock")),
  time     = factor(paste0(sapply(sp, `[`, 4), "h"), levels = c("6h", "24h")),
  rep      = sapply(sp, `[`, 5)
)
print(pd)

# ---------- 3. preprocessing ----------
E[E <= 0] <- NA
E <- log2(E)
E <- normalizeBetweenArrays(E, method = "quantile")
# non-positive values: imputed with the row median; all-NA rows removed
allna <- rowSums(is.na(E)) == ncol(E)
if (any(allna)) E <- E[!allna, ]
hasna <- which(rowSums(is.na(E)) > 0)
for (i in hasna) {
  x <- E[i, ]; E[i, is.na(x)] <- median(x, na.rm = TRUE)
}

# ---------- 4. limma: inoculation effect and genotype x inoculation interaction ----------
pd$genotype <- relevel(pd$genotype, "susceptible")
pd$inoc <- relevel(pd$inoc, "mock")
design <- model.matrix(~ genotype * inoc + time, data = pd)
fit <- lmFit(E, design)
fit <- eBayes(fit)
coef_interest <- c("inocinoc", "genotypetolerant:inocinoc")
res <- list()
for (cf in coef_interest) {
  tt <- topTable(fit, coef = cf, number = Inf, sort.by = "P")
  tt$probe <- rownames(tt)
  res[[cf]] <- tt
}

# ---------- 5. probe -> GSVIVT -> v4 gene ----------
# probe -> GSVIVT is the SystematicName column of the data files (identical to the GPL table)
d0 <- fread(cmd = paste("gzip -dc", shQuote(file.path(DIR, files[1]))),
            header = TRUE, sep = "\t", data.table = FALSE, showProgress = FALSE)
d0 <- d0[grepl("^CUST_", d0$ProbeName), c("ProbeName", "SystematicName")]
probe2tx <- setNames(d0$SystematicName, d0$ProbeName)
if (file.exists(MAP)) {
  gmap <- fread(MAP, data.table = FALSE)
  # includes release-60 genes and the supplementary v4.3 genes (STS cluster)
  g2v4 <- setNames(gmap$v4_gene, gmap$old_gene)
} else {
  warning("GSVIVG010 -> v4 map missing; writing GSVIVT-level results only")
  g2v4 <- character(0)
}
collapse <- function(tt, expr_mat) {
  tt$gsvivg <- sub("^GSVIVT", "GSVIVG", probe2tx[tt$probe])
  tt$v4gene <- if (length(g2v4)) g2v4[tt$gsvivg] else NA_character_
  # one probe per v4 gene (largest |t|); unmapped probes are kept
  tt <- tt[order(-abs(tt$t)), ]
  mapped <- tt[!is.na(tt$v4gene), ]; mapped <- mapped[!duplicated(mapped$v4gene), ]
  rbind(mapped, tt[is.na(tt$v4gene), ])
}
for (cf in names(res)) {
  res[[cf]] <- collapse(res[[cf]], E)
  out <- file.path(OUT, paste0("S08_limma_", make.names(cf), ".tsv"))
  fwrite(res[[cf]], out, sep = "\t")
  cat(cf, "significant (FDR < 0.05):", sum(res[[cf]]$adj.P.Val < 0.05, na.rm = TRUE),
      "->", out, "\n")
}
# inoculation effect -> DEG table in the RNA-seq format (input to step 05)
main <- res[["inocinoc"]]
main <- main[!is.na(main$v4gene), ]
deg08 <- data.table(gene_id = main$v4gene,
                    log2fc  = main$logFC,
                    lfcse   = abs(main$logFC / main$t),
                    pvalue  = main$P.Value,
                    padj    = main$adj.P.Val,
                    study   = "S08")
fwrite(deg08, file.path(OUT, "S08_deg.tsv"), sep = "\t")
cat("[S08] DEG table written:", nrow(deg08), "genes\n")
saveRDS(list(E = E, pd = pd, probe2tx = probe2tx, fit = fit),
        file.path(OUT, "S08_limma_fit.rds"))
cat("[DONE]\n")
