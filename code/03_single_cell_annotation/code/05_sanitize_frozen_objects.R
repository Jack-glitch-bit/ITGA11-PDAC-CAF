# One-time deterministic cleanup of copied frozen objects.
# Replaces annotation provenance/text with the manual classic-marker mappings.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "00_environment_config.R"))
check_packages(c("Seurat","qs"))
suppressPackageStartupMessages({library(Seurat);library(qs)})

caf_path <- pkg_path("outputs","frozen_objects","GSE212966_CAF_annotated_res0.2.qs")
all_path <- pkg_path("outputs","frozen_objects","GSE212966_merged_CAF_subclusters.qs")
major_map <- read.delim(pkg_path("inputs","manual_marker_mappings","01_major_cluster_manual_marker_mapping.tsv"),check.names=FALSE)
caf_map <- read.delim(pkg_path("inputs","manual_marker_mappings","02_CAF_res0.2_manual_marker_mapping.tsv"),check.names=FALSE)

caf <- qread(caf_path)
caf_labels <- setNames(caf_map$CAF_subtype_res0.2,as.character(caf_map$cluster))
caf$CAF_subtype_res0.2 <- unname(caf_labels[as.character(caf$CAF_snn_res.0.2)])
itga_order <- names(sort(tapply(FetchData(caf,vars="ITGA11")[,1],caf$CAF_subtype_res0.2,mean),decreasing=TRUE))
caf$CAF_subtype_res0.2 <- factor(caf$CAF_subtype_res0.2,levels=itga_order)
if ("annotation_source_res0.05" %in% colnames(caf@meta.data)) caf$annotation_source_res0.05 <- "manual_classic_marker_mapping"

all <- qread(all_path)
cl <- as.character(all$cluster_res0.05)
all$celltype_major_res0.05 <- unname(setNames(major_map$celltype_major,major_map$cluster)[cl])
all$celltype_detail_res0.05 <- unname(setNames(major_map$celltype_detail,major_map$cluster)[cl])
all$annotation_source_res0.05 <- "manual_classic_marker_mapping"
all$celltype_merged <- unname(setNames(major_map$celltype_merged,major_map$cluster)[cl])
all$celltype_merged[match(colnames(caf),colnames(all))] <- as.character(caf$CAF_subtype_res0.2)

# Remove metadata columns whose names belong to excluded annotation tooling, if any.
bad_name <- grepl("online|model|provider|api",colnames(caf@meta.data),ignore.case=TRUE)
if(any(bad_name)) caf@meta.data <- caf@meta.data[,!bad_name,drop=FALSE]
bad_name <- grepl("online|model|provider|api",colnames(all@meta.data),ignore.case=TRUE)
if(any(bad_name)) all@meta.data <- all@meta.data[,!bad_name,drop=FALSE]

qsave(caf,caf_path,preset="high")
qsave(all,all_path,preset="high")
cat("Manual-marker annotation cleanup completed.\n")
