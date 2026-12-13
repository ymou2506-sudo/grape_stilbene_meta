#!/usr/bin/env Rscript
# ============================================================
# 13d_baseline_validation.R
# Is the relation between STS baseline and STS induction real or an artefact of regressing a
# change on its starting value?
#  (a) Oldham / Pitman-Morgan test: change vs mean of control and treated levels (between studies)
#  (b) out-of-sample prediction of S06, which was not used for the regression
#  (c) within-study test across genotype x time cells with time-matched controls (S04, S05),
#      baseline and change taken from different control plants
# Outputs: results/13_robustness/{baseline_validation,baseline_within_study}.tsv
# ============================================================
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))
suppressPackageStartupMessages({library(metafor); library(data.table)})
set.seed(1); out <- "results/13_robustness"
b <- fread(file.path(out, "sts_baseline.tsv")); fam <- fread(file.path(out, "sts_family_per_study.tsv"))
w <- dcast(b, study ~ group, value.var = "mean_log2"); x <- merge(fam, w, by = "study")
rows <- list(); add <- function(a, e, l = NA, u = NA, p = NA, n = NA) rows[[length(rows) + 1]] <<- data.table(analysis = a, estimate = e, ci_lb = l, ci_ub = u, p = p, n = n)
ct <- function(x, y, m = "pearson") { r <- suppressWarnings(cor.test(x, y, method = m)); list(r$estimate[[1]], if (m == "pearson") r$conf.int else c(NA, NA), r$p.value) }
# (a)
r <- ct(x$treatment - x$control, (x$treatment + x$control) / 2); add("Oldham r (change vs mean level), 10 studies", r[[1]], r[[2]][1], r[[2]][2], r[[3]], 10)
l <- lm(treatment ~ control, x); ci <- confint(l)[2, ]; t1 <- (coef(l)[2] - 1) / sqrt(vcov(l)[2, 2])
add("slope of treated on control level (H0: 1), 10 studies", coef(l)[[2]], ci[1], ci[2], 2 * pt(-abs(t1), 8), 10)
# (b)
m <- rma(log2fc, sei = lfcse, mods = ~ control, data = x, method = "REML", test = "knha")
s6 <- w[study == "S06"]; p <- predict(m, newmods = s6$control); add("S06 observed change (log2 TPM)", s6$treatment - s6$control, n = 15)
add("S06 predicted change (95% prediction interval)", p$pred, p$pi.lb, p$pi.ub)
# (c)
S <- fread("config/samplesheet.clean.tsv"); tpm <- fread("results/03_matrix/gene_tpm.tsv")
sym <- fread("resources/catalogue/gene_symbol_unified.tsv"); sts <- unique(sym[grepl("^STS[0-9]+", symbol), gene_id])
tot <- colSums(as.matrix(tpm[gene_id %in% sts, -1])); S[, v := log2(tot[run] + 1)]
d <- S[study_id %in% c("S04", "S05")]
cell <- d[, .(control = mean(v[group == "control"]), treatment = mean(v[group == "treatment"]), n_c = sum(group == "control"), n_t = sum(group == "treatment")), by = .(study_id, genotype, timepoint)]
cell[, change := treatment - control]; fwrite(cell, file.path(out, "baseline_within_study.tsv"), sep = "\t")
cross <- function(d) {                      # baseline from one control plant, change from the other two
  one <- d[, { c0 <- v[group == "control"]; i <- sample(length(c0), 1); .(base = c0[i], change = mean(v[group == "treatment"]) - mean(c0[-i])) }, by = .(genotype, timepoint)]
  coef(lm(change ~ base, one))[[2]] }
for (s in c("S04", "S05")) { c1 <- cell[study_id == s]; ds <- d[study_id == s]; g <- unique(ds$genotype)
  r <- ct(c1$control, c1$change); add(paste(s, "r(baseline, change), naive"), r[[1]], r[[2]][1], r[[2]][2], r[[3]], nrow(c1))
  r <- ct(c1$change, (c1$treatment + c1$control) / 2); add(paste(s, "Oldham r"), r[[1]], r[[2]][1], r[[2]][2], r[[3]], nrow(c1))
  est <- mean(replicate(500, cross(ds)))
  bs <- replicate(1000, { k <- sample(g, replace = TRUE); cross(rbindlist(lapply(seq_along(k), function(i) ds[genotype == k[i]][, genotype := paste0(genotype, "_", i)]))) })
  add(paste(s, "split-control slope (genotype bootstrap CI)"), est, quantile(bs, .025), quantile(bs, .975), NA, nrow(c1)) }
res <- rbindlist(rows); fwrite(res, file.path(out, "baseline_validation.tsv"), sep = "\t"); print(res)
print(cell[, .(sd_c = sd(control), sd_t = sd(treatment), min_c = min(control), max_c = max(control)), by = study_id])
x[, dm := study %in% c("S07", "S09", "S10")]; print(x[, .(study, control, treatment, log2fc, dm)])
print(rma(log2fc, sei = lfcse, mods = ~ control, data = x[dm == FALSE], method = "REML", test = "knha"))
