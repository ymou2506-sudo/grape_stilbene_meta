# Install the R packages used in the study and report their versions.
# The published analysis used R 4.5.2 with Bioconductor 3.22:
#   DESeq2 1.50.2, limma 3.66.0, tximport 1.38.2, affy 1.88.0, makecdfenv 1.86.0,
#   metafor 5.0-1, WGCNA 1.74, data.table 1.18.6.1, yaml 2.3.12
# (full session information: envs/R_sessionInfo.txt)
# Usage: Rscript envs/install_r_packages.R
options(repos = c(CRAN = "https://cloud.r-project.org"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(version = "3.22", ask = FALSE, update = FALSE)
cran <- c("metafor", "WGCNA", "data.table", "yaml")
bioc <- c("DESeq2", "limma", "tximport", "affy", "makecdfenv",
          "impute", "preprocessCore", "GO.db")          # WGCNA Bioconductor dependencies
BiocManager::install(setdiff(c(bioc, cran), rownames(installed.packages())),
                     ask = FALSE, update = FALSE)
used <- c("DESeq2", "limma", "tximport", "affy", "makecdfenv", "metafor", "WGCNA", "data.table", "yaml")
print(data.frame(package = used,
                 version = vapply(used, function(p) as.character(packageVersion(p)), "")),
      row.names = FALSE)
