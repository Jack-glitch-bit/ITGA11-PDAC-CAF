#!/usr/bin/env Rscript

# Install only when packages are absent. Internet access is required.

cran_repo <- "https://cloud.r-project.org"

if (!requireNamespace("GeneNMF", quietly = TRUE)) {
  install.packages("GeneNMF", repos = cran_repo)
}

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = cran_repo)
}

if (!requireNamespace("miloR", quietly = TRUE)) {
  BiocManager::install(version = "3.19", ask = FALSE, update = FALSE)
  BiocManager::install("miloR", ask = FALSE, update = FALSE)
}

message("GeneNMF: ", packageVersion("GeneNMF"))
message("miloR: ", packageVersion("miloR"))
