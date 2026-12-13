#!/usr/bin/env Rscript
# ============================================================
# 13a_robustness_meta.R
# Robustness checks for the random-effects meta-analysis.
#  (a) STS family total: counts summed over all STS loci before DESeq2, so that reads
#      mis-assigned between near-identical paralogues cannot affect the estimate
#  (b) genome-wide refits: leave-one-study-out, only time-matched controls, no snRNA-seq
#      proxy, and Hartung-Knapp (t-based) tests instead of Wald z tests
#  (c) stress-class subgroup estimates for the core markers
# Outputs: results/13_robustness/{sts_family_per_study,sts_family_meta,refit_summary,
#          refit_markers,subgroup}.tsv
# ============================================================
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))
suppressPackageStartupMessages({library(DESeq2); library(metafor); library(data.table); library(parallel)})
nc  <- max(1L, as.integer(Sys.getenv("THREADS", "8")))
out <- "results/13_robustness"; dir.create(out, recursive = TRUE, showWarnings = FALSE)

# ---------- inputs ----------
deg <- fread("results/04_meta/all_studies_deg.tsv")[, .(gene_id, log2fc, lfcse, study)]
for (s in c("S01", "S08", "S11"))
  deg <- rbind(deg, fread(sprintf("results/04_microarray/%s/%s_deg.tsv", s, s))[, .(gene_id, log2fc, lfcse, study)])
deg <- deg[is.finite(log2fc) & is.finite(lfcse) & lfcse > 0]
s06 <- fread("results/04_meta/excluded_studies/S06_deg.tsv")[, .(gene_id, log2fc, lfcse, study = "S06")]
main <- fread("results/04_meta/meta_effects.tsv")
robust <- fread("results/04_meta/meta_robust_up.tsv")$gene_id
sym <- fread("resources/catalogue/gene_symbol_unified.tsv")
sts <- unique(sym[grepl("^STS[0-9]+", symbol), gene_id])
markers <- c(STS48 = "Vitvi16g01484", STS21 = "Vitvi16g01464", `WRKY03/8` = "Vitvi01g01680",
             `WRKY24/33` = "Vitvi08g00793", MYB15 = "Vitvi05g01733", MYB14 = "Vitvi07g00598")

fit <- function(y, se, test = "z") {
  m <- tryCatch(rma(yi = y, sei = se, method = "REML", test = test), error = function(e) NULL)
  if (is.null(m)) m <- tryCatch(rma(yi = y, sei = se, method = "REML", test = test,
                                    control = list(stepadj = 0.5, maxiter = 1000)), error = function(e) NULL)
  if (is.null(m)) return(NULL)
  data.table(k = m$k, beta = as.numeric(m$beta), se = m$se, ci_lb = m$ci.lb, ci_ub = m$ci.ub, pval = m$pval, I2 = m$I2)
}

# ---------- (a) STS family total ----------
samp <- fread("config/samplesheet.clean.tsv")
cnt <- fread("results/03_matrix/gene_counts.tsv"); mat <- as.matrix(cnt[, -1]); rownames(mat) <- cnt$gene_id
in_sts <- rownames(mat) %in% sts
mat2 <- rbind(mat[!in_sts, ], STS_family = colSums(mat[in_sts, ]))
cat("[INFO] STS loci summed:", sum(in_sts), "\n")
fam <- rbindlist(mclapply(unique(samp$study_id), function(sid) {
  s <- samp[study_id == sid]
  cld <- data.frame(group = factor(s$group, levels = c("control", "treatment"))); fml <- ~ group
  if (uniqueN(s$genotype) > 1) { cld$genotype <- factor(s$genotype); fml <- ~ genotype + group }
  d <- DESeqDataSetFromMatrix(round(mat2[, s$run]), cld, fml)
  d <- DESeq(d[rowSums(counts(d) >= 10) >= 2, ], quiet = TRUE)
  r <- results(d, contrast = c("group", "treatment", "control"))["STS_family", ]
  data.table(study = sid, log2fc = r$log2FoldChange, lfcse = r$lfcSE, pvalue = r$pvalue,
             sts_share_control_pct = 100 * mean(mat2["STS_family", s[group == "control", run]] / colSums(mat[, s[group == "control", run]])))
}, mc.cores = nc))
fwrite(fam, file.path(out, "sts_family_per_study.tsv"), sep = "\t"); print(fam)
noTM <- c("S07", "S10", "S12")            # 0 h / 0 d samples are the only controls
PM <- c("S02", "S04", "S05", "S16", "S17"); DM <- c("S07", "S08", "S09", "S10"); COLD <- c("S12", "S13")
fm <- rbindlist(lapply(list(all = fam$study, time_matched_controls = setdiff(fam$study, noTM),
                            powdery_mildew = PM, downy_mildew = DM, cold = COLD), function(x) {
  d <- fam[study %in% x]; rbind(cbind(test = "z", fit(d$log2fc, d$lfcse)), cbind(test = "Hartung-Knapp", fit(d$log2fc, d$lfcse, "knha"))) }), idcol = "set")
fwrite(fm, file.path(out, "sts_family_meta.tsv"), sep = "\t"); print(fm)

# ---------- (b) genome-wide refits ----------
scen <- c(list(published = character(0), hartung_knapp = character(0), time_matched_controls = noTM,
               without_snRNA_proxy = "S02", rnaseq_only = c("S01", "S08", "S11")),
          setNames(as.list(sort(unique(deg$study))), paste0("without_", sort(unique(deg$study)))))
refit <- function(drop, test) {
  d <- deg[!study %in% drop]; d <- d[, if (.N >= 3) .SD, by = gene_id]
  ids <- unique(d$gene_id); ch <- split(ids, cut(seq_along(ids), nc * 4, labels = FALSE)); setkey(d, gene_id)
  r <- rbindlist(mclapply(ch, function(g) d[.(g), fit(log2fc, lfcse, test), by = gene_id], mc.cores = nc))
  r[, fdr := p.adjust(pval, "BH")][]
}
sm <- list(); mk <- list()
for (n in names(scen)) {
  r <- refit(scen[[n]], if (n == "hartung_knapp") "knha" else "z")
  up <- r[fdr < .05 & beta > 0, gene_id]; b <- r[match(robust, gene_id), beta]
  sm[[n]] <- data.table(refit = n, studies = uniqueN(deg[!study %in% scen[[n]], study]), genes_tested = nrow(r), robust_up = length(up),
    shared_with_749 = sum(up %in% robust), pct_749_tested = 100 * mean(!is.na(b)), pct_749_still_positive = 100 * mean(b > 0, na.rm = TRUE),
    pct_749_nominal_p05 = 100 * mean(r[match(robust, gene_id), pval] < .05, na.rm = TRUE), sts_in_robust = sum(up %in% sts),
    sts_positive = sum(r[gene_id %in% sts, beta > 0]), sts_tested = sum(r$gene_id %in% sts))
  mk[[n]] <- cbind(refit = n, marker = names(markers), r[match(markers, gene_id)])
  cat(n, length(up), "\n")
}
sm <- rbindlist(sm); mk <- rbindlist(mk)
fwrite(sm, file.path(out, "refit_summary.tsv"), sep = "\t"); fwrite(mk, file.path(out, "refit_markers.tsv"), sep = "\t")
print(sm); stopifnot(sm[refit == "published", robust_up] == length(robust))

# ---------- (c) subgroups ----------
cls <- data.table(study = c(PM, DM, COLD), class = c(rep("powdery_mildew", 5), rep("downy_mildew", 4), rep("cold", 2)))
sb <- rbindlist(lapply(names(markers), function(m) {
  d <- merge(deg[gene_id == markers[[m]]], cls, by = "study")
  q <- rma(log2fc, sei = lfcse, mods = ~ class, data = d, method = "REML", test = "knha")
  cbind(marker = m, d[, fit(log2fc, lfcse, "knha"), by = class], QM_p = q$QMp, R2 = q$R2) }), fill = TRUE)
d <- merge(fam, cls, by = "study"); q <- rma(log2fc, sei = lfcse, mods = ~ class, data = d, method = "REML", test = "knha")
sb <- rbind(sb, cbind(marker = "STS_family", d[, fit(log2fc, lfcse, "knha"), by = class], QM_p = q$QMp, R2 = q$R2))
fwrite(sb, file.path(out, "subgroup.tsv"), sep = "\t"); print(sb)
cat("[DONE] robustness tables in", out, "\n")
