#!/usr/bin/env Rscript
# ============================================================
# 13c_baseline_heterogeneity.R
#  (a) STS share of the library in control and treated samples of every RNA-seq study, and
#      meta-regression of the STS family effect on the control-sample baseline
#  (b) is that relation specific to STS? same statistics for all other genes
#  (c) genome-wide Hartung-Knapp refits for all studies and for studies with time-matched controls
# Outputs: results/13_robustness/{sts_baseline,baseline_regression,baseline_all_genes,hartung_knapp}.tsv
# ============================================================
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))
suppressPackageStartupMessages({library(metafor); library(data.table); library(parallel)})
nc <- max(1L, as.integer(Sys.getenv("THREADS", "8"))); out <- "results/13_robustness"
fam <- fread(file.path(out, "sts_family_per_study.tsv"))
sym <- fread("resources/catalogue/gene_symbol_unified.tsv"); sts <- unique(sym[grepl("^STS[0-9]+", symbol), gene_id])
samp <- fread("config/samplesheet.clean.tsv"); tpm <- fread("results/03_matrix/gene_tpm.tsv")
M <- as.matrix(tpm[, -1]); rownames(M) <- tpm$gene_id
tot <- colSums(M[rownames(M) %in% sts, ])
b <- samp[, .(run, study = study_id, group, sts_tpm = tot[run])][, .(n = .N, median_tpm = median(sts_tpm), q1 = quantile(sts_tpm, .25), q3 = quantile(sts_tpm, .75),
      mean_log2 = mean(log2(sts_tpm + 1))), by = .(study, group)]
s6 <- fread("results/08_figures/s06_gene_tpm.tsv"); m6 <- as.matrix(s6[, -1]); rownames(m6) <- s6[[1]]; t6 <- colSums(m6[rownames(m6) %in% sts, ])
g6 <- ifelse(grepl("BS00", names(t6)), "control", "treatment")
b <- rbind(b, data.table(g = g6, v = t6)[, .(study = "S06", n = .N, median_tpm = median(v), q1 = quantile(v, .25), q3 = quantile(v, .75), mean_log2 = mean(log2(v + 1))), by = .(group = g)], use.names = TRUE)
b[, control_type := fifelse(study %in% c("S06", "S07", "S10", "S12"), "time zero only", "time-matched")]
fwrite(b, file.path(out, "sts_baseline.tsv"), sep = "\t"); print(b[order(group, median_tpm)])
w <- dcast(b, study ~ group, value.var = "mean_log2"); x <- merge(fam, w, by = "study")
q <- rma(log2fc, sei = lfcse, mods = ~ control, data = x, method = "REML", test = "knha"); print(q)
q0 <- rma(log2fc, sei = lfcse, data = x, method = "REML")
ct <- x[, .(sd_control = sd(control), sd_treatment = sd(treatment), r = cor(control, log2fc), rho = cor(control, log2fc, method = "spearman"))]; print(ct)
x[, tm := !study %in% c("S07", "S10", "S12")]; qt <- rma(log2fc, sei = lfcse, mods = ~ tm, data = x, method = "REML", test = "knha"); print(qt)
fwrite(data.table(slope = q$beta[2], ci_lb = q$ci.lb[2], ci_ub = q$ci.ub[2], p = q$pval[2], R2 = q$R2, tau2_null = q0$tau2, tau2_mod = q$tau2, I2_null = q0$I2, I2_mod = q$I2,
  ct, p_time_matched = qt$pval[2], R2_time_matched = qt$R2), file.path(out, "baseline_regression.tsv"), sep = "\t")
# (b) all genes: SD of control and treated means across studies
L <- log2(M + 1); st <- unique(samp$study_id)
mm <- function(g) sapply(st, function(s) rowMeans(L[, samp[study_id == s & group == g, run], drop = FALSE]))
C <- mm("control"); T <- mm("treatment"); ok <- rowMeans(L) > 1; C <- C[ok, ]; T <- T[ok, ]
sdC <- apply(C, 1, sd); sdT <- apply(T, 1, sd); r <- sapply(seq_len(nrow(C)), function(i) cor(C[i, ], T[i, ] - C[i, ]))
cat("genes", length(sdC), " SDc/SDt of STS total", ct$sd_control / ct$sd_treatment, " percentile", mean(sdC / sdT < ct$sd_control / ct$sd_treatment),
    "\n SDc STS", ct$sd_control, "percentile", mean(sdC < ct$sd_control), "\n r(control, change): STS", ct$r, " median gene", median(r, na.rm = TRUE), " fraction of genes <= STS", mean(r <= ct$r, na.rm = TRUE), "\n")
fwrite(data.table(gene_id = rownames(C), sd_control = sdC, sd_treatment = sdT, r_control_change = r), file.path(out, "baseline_all_genes.tsv"), sep = "\t")
# (c)
deg <- fread("results/04_meta/all_studies_deg.tsv")[, .(gene_id, log2fc, lfcse, study)]
for (s in c("S01", "S08", "S11")) deg <- rbind(deg, fread(sprintf("results/04_microarray/%s/%s_deg.tsv", s, s))[, .(gene_id, log2fc, lfcse, study)])
deg <- deg[is.finite(log2fc) & is.finite(lfcse) & lfcse > 0]; robust <- fread("results/04_meta/meta_robust_up.tsv")$gene_id
hk <- function(st) { d <- deg[study %in% st][, if (.N >= 3) .SD, by = gene_id]; setkey(d, gene_id); ids <- unique(d$gene_id); ch <- split(ids, cut(seq_along(ids), nc * 4, labels = FALSE))
  r <- rbindlist(mclapply(ch, function(g) d[.(g), { m <- tryCatch(rma(log2fc, sei = lfcse, method = "REML", test = "knha"), error = function(e) tryCatch(rma(log2fc, sei = lfcse, method = "REML", test = "knha", control = list(stepadj = .5, maxiter = 1000)), error = function(e) NULL))
     if (is.null(m)) NULL else .(k = m$k, beta = as.numeric(m$beta), ci_lb = m$ci.lb, ci_ub = m$ci.ub, p_hk = m$pval) }, by = gene_id], mc.cores = nc)); r[, fdr_hk := p.adjust(p_hk, "BH")][] }
all <- unique(deg$study); A <- list(all = all, time_matched = setdiff(all, c("S07", "S10", "S12")), powdery_mildew = c("S02", "S04", "S05", "S16", "S17"))
res <- rbindlist(lapply(A, hk), idcol = "set"); fwrite(res, file.path(out, "hartung_knapp.tsv"), sep = "\t")
print(res[, .(tested = .N, up05 = sum(fdr_hk < .05 & beta > 0), up10 = sum(fdr_hk < .1 & beta > 0), rob = sum(gene_id %in% robust), rob_nominal = sum(gene_id %in% robust & p_hk < .05 & beta > 0), rob_pos = sum(gene_id %in% robust & beta > 0),
  rob_fdr05 = sum(gene_id %in% robust & fdr_hk < .05 & beta > 0), rob_fdr10 = sum(gene_id %in% robust & fdr_hk < .1 & beta > 0), sts05 = sum(gene_id %in% sts & fdr_hk < .05 & beta > 0), sts_n = sum(gene_id %in% sts)), by = set])
mk <- c(STS48 = "Vitvi16g01484", STS21 = "Vitvi16g01464", WRKY03 = "Vitvi01g01680", WRKY24 = "Vitvi08g00793", MYB15 = "Vitvi05g01733", MYB14 = "Vitvi07g00598", NAC = "Vitvi07g01929", WRKY35 = "Vitvi12g00048", WRKY08 = "Vitvi04g00511", bZIP14 = "Vitvi05g00108", NAC26 = "Vitvi01g01038")
for (s in names(A)) print(cbind(m = names(mk), res[set == s][match(mk, gene_id)]))
