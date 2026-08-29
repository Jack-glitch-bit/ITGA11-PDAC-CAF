# Apply the deterministic manual marker-based major-cell annotation mapping.
# Environment and exact historical package versions are declared in 00_environment_config.R.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "00_environment_config.R"))
check_packages(c("Seurat","dplyr"))
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(pkg_path("reproduced","checkpoints","03_integrated_dims30.rds"))
ann <- read.delim(pkg_path("inputs","manual_marker_mappings","01_major_cluster_manual_marker_mapping.tsv"), check.names=FALSE)
cluster_col <- "cluster_d30_res.0.05"
major_map <- setNames(ann$celltype_major, as.character(ann$cluster))
cl <- as.character(obj@meta.data[[cluster_col]])
obj$cluster_res0.05 <- cl
obj$celltype_major_res0.05 <- unname(major_map[cl])
obj$celltype_major_res0.05[is.na(obj$celltype_major_res0.05)] <- "Tiny/Excluded"
ann_cluster <- as.character(ann$cluster)
obj$celltype_detail_res0.05 <- unname(setNames(ann$celltype_detail, ann_cluster)[cl])
obj$celltype_merged <- unname(setNames(ann$celltype_merged, ann_cluster)[cl])
obj$annotation_source_res0.05 <- ifelse(is.na(obj$celltype_detail_res0.05), "excluded_tiny_cluster", "manual_classic_marker_mapping")
obj$is_tiny_cluster_res0.05 <- obj$celltype_major_res0.05 == "Tiny/Excluded"
# The paper's final object excludes the tiny clusters before CAF extraction (53,399 cells retained).
obj <- subset(obj, cells=colnames(obj)[!obj$is_tiny_cluster_res0.05])
saveRDS(obj, pkg_path("reproduced","checkpoints","04_major_annotated.rds"))
