#!/usr/bin/env Rscript
# ============================================================
# 06_wgcna.R
# Cross-study signed co-expression network (WGCNA) on the RNA-seq compendium:
# log2(TPM+1), z-scored within study; identifies the module that contains most
# STS genes and ranks its members by module membership (kME).
# Output: results/05_wgcna/sts_module_hub_genes.tsv, module_trait_corr.tsv
# ============================================================
# run from the repository root regardless of the calling directory
.f0 <- sub("^--file=", "", commandArgs(trailingOnly = FALSE)[grep("^--file=", commandArgs(trailingOnly = FALSE))][1])
if (!is.na(.f0)) setwd(file.path(dirname(normalizePath(.f0)), ".."))

suppressPackageStartupMessages({
  library(WGCNA); library(data.table); library(yaml)
})
options(stringsAsFactors = FALSE)
cfg <- yaml::read_yaml("config/config.yaml")
dir.create(cfg$paths$wgcna_dir, recursive = TRUE, showWarnings = FALSE)

tpm <- fread(file.path(cfg$paths$matrix_dir, "gene_tpm.tsv"))
expr <- as.matrix(tpm[, -"gene_id"]); rownames(expr) <- tpm$gene_id
logexpr <- log2(expr + 1)
samp <- fread("config/samplesheet.clean.tsv")
samp <- samp[match(colnames(logexpr), samp$run), ]

# within-study z-scores remove study/platform/depth effects but keep treatment responses
zexpr <- logexpr
for (st in unique(samp$study_id)) {
  ix <- which(samp$study_id == st)
  if (length(ix) < 3) next
  mu <- rowMeans(logexpr[, ix, drop = FALSE], na.rm = TRUE)
  sdv <- apply(logexpr[, ix, drop = FALSE], 1, sd, na.rm = TRUE)
  zexpr[, ix] <- (logexpr[, ix] - mu) / (sdv + 1e-6)
}
zexpr[!is.finite(zexpr)] <- 0

# gene filter: the k genes with the highest within-study z-score variance, where
# k = min(8000, number of genes with variance > 0.1 and mean log2(TPM+1) > 0.5);
# all STS genes are forced in
v <- apply(zexpr, 1, var); m <- rowMeans(logexpr)
sym <- fread("resources/catalogue/gene_symbol_unified.tsv")
all_sts <- sym[grepl("^STS[0-9]+$", symbol), unique(gene_id)]
force <- intersect(all_sts, rownames(zexpr))
pool <- names(sort(v, decreasing = TRUE))[1:min(8000, sum(v > 0.1 & m > 0.5))]
keep <- unique(c(force, pool))
dat <- t(zexpr[keep, ])                        # samples x genes
# remove constant genes
const_g <- colnames(dat)[apply(dat, 2, var) == 0]
if (length(const_g)) {
  dat <- dat[, !(colnames(dat) %in% const_g)]
  cat("[INFO] removed constant genes:", length(const_g), "\n")
}

# --- soft-thresholding power ---
powers <- cfg$wgcna$power_candidate
sft <- pickSoftThreshold(dat, powerVector = powers, verbose = 0,
                         networkType = "signed")
power <- sft$powerEstimate; if (is.na(power)) power <- 12
cat("[INFO] soft-thresholding power =", power, "\n")

# --- network construction and module detection ---
net <- blockwiseModules(
  dat, power = power, networkType = "signed", TOMType = "signed",
  minModuleSize = cfg$wgcna$min_module_size,
  reassignThreshold = 0, mergeCutHeight = cfg$wgcna$merge_cutheight,
  numericLabels = TRUE, saveTOMs = FALSE, verbose = 0, maxBlockSize = 9000)
module_colors <- labels2colors(net$colors)

# --- module containing most STS genes ---
sts <- intersect(all_sts, colnames(dat))
sts_mod <- table(module_colors[match(sts, colnames(dat))])
sts_mod <- sts_mod[names(sts_mod) != ""]
target_mod <- if (length(sts_mod)) names(which.max(sts_mod)) else "grey"
cat("[INFO] STS genes in network:", length(sts), "; STS module:", target_mod, "\n")

# --- hub genes (highest kME) and module-trait correlation with treatment ---
ME <- moduleEigengenes(dat, module_colors)$eigengenes
trait <- as.numeric(samp[match(rownames(dat), run)]$group == "treatment")
gs <- as.data.frame(cor(ME, trait, use = "p")); colnames(gs) <- "r_induced"

KME <- signedKME(dat, ME, outputColumnName = "kME")
kcol <- paste0("kME", target_mod)
if (!kcol %in% names(KME)) {   # fallback: the module most correlated with treatment
  mcol <- rownames(gs)[which.max(abs(gs$r_induced))]
  kcol <- paste0("kME", sub("^ME", "", mcol))
  target_mod <- sub("^kME", "", kcol)
}
hub <- data.table(gene_id = colnames(dat),
                  module  = module_colors,
                  kME_target = abs(KME[[paste0("kME", target_mod)]]))
hub <- hub[module == target_mod][order(-kME_target)]
fwrite(hub, file.path(cfg$paths$wgcna_dir, "sts_module_hub_genes.tsv"), sep = "\t")
fwrite(gs, file.path(cfg$paths$wgcna_dir, "module_trait_corr.tsv"), sep = "\t",
       row.names = TRUE)
cat("[DONE] STS-module genes written (evidence stream B):", nrow(hub), "\n")
