# Apply the deterministic six-label manual marker mapping at resolution 0.2.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "00_environment_config.R"))
check_packages(c("Seurat","qs"))
suppressPackageStartupMessages({library(Seurat); library(qs)})
caf <- readRDS(pkg_path("reproduced","checkpoints","05_CAF_multi_resolution.rds"))
cl <- as.integer(as.character(caf$CAF_snn_res.0.2))
mapping <- read.delim(pkg_path("inputs","manual_marker_mappings","02_CAF_res0.2_manual_marker_mapping.tsv"), check.names=FALSE)
labels <- setNames(mapping$CAF_subtype_res0.2, mapping$cluster)
caf$CAF_subtype_res0.2 <- unname(labels[as.character(cl)])
# Historical object ordered factor levels by mean ITGB5; this affects display order, not labels.
itgb5 <- FetchData(caf, vars="ITGB5")[,1]
itgb5_order <- names(sort(tapply(itgb5, caf$CAF_subtype_res0.2, mean), decreasing=TRUE))
caf$CAF_subtype_res0.2 <- factor(caf$CAF_subtype_res0.2, levels=itgb5_order)
qsave(caf, pkg_path("reproduced","GSE212966_CAF_annotated_res0.2.qs"), preset="high")

main <- readRDS(pkg_path("reproduced","checkpoints","04_major_annotated.rds"))
shorten <- function(x) {
 if(grepl("Endothelial|Capillary|Angiogenic|Venous",x)) return("Endothelial")
 if(grepl("CD8|MAIT|exhausted|TRM",x)) return("CD8+ T cells")
 if(grepl("CD4|Th|Treg|Tfh",x)) return("CD4+ T cells")
 if(grepl("B cell|Marginal|Naive|Plasmablast",x)) return("B cells")
 if(grepl("neutrophil|NET|N1",x,ignore.case=TRUE)) return("Neutrophils")
 if(grepl("ductal|PanIN|IPMN|mucinous",x,ignore.case=TRUE)) return("Ductal/Tumor")
 if(grepl("acinar|REG|ADM",x,ignore.case=TRUE)) return("Acinar")
 if(grepl("Schwann|neuron|nerve",x,ignore.case=TRUE)) return("Neuronal")
 if(grepl("TREM2|macrophage|M2|TAM",x,ignore.case=TRUE)) return("Macrophage")
 if(grepl("mast|Tryptase",x,ignore.case=TRUE)) return("Mast cells")
 if(grepl("smooth muscle|Pericyte|stellate|VSMC",x,ignore.case=TRUE)) return("Pericytes/VSMC")
 x }
if (!"celltype_merged" %in% colnames(main@meta.data)) main$celltype_merged <- vapply(as.character(main$celltype_detail_res0.05), shorten, character(1))
main$celltype_merged[colnames(caf)] <- as.character(caf$CAF_subtype_res0.2)
main$celltype_source <- ifelse(colnames(main) %in% colnames(caf), "CAF_subcluster", "major")
qsave(main, pkg_path("reproduced","GSE212966_merged_CAF_subclusters.qs"), preset="high")
