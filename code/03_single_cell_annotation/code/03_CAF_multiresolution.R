# Major CAF subset -> functional scores -> Harmony graph multi-resolution clustering.
# Historical parameters: dims 1:30, k=20, algorithm=1, resolutions 0.05-0.50; frozen choice 0.20.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "00_environment_config.R"))
check_packages(required_for_full)
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(pkg_path("reproduced","checkpoints","04_major_annotated.rds"))
caf <- subset(obj, subset=celltype_major_res0.05 == "CAF")
rm(obj); gc()
DefaultAssay(caf) <- "RNA"
signatures <- list(
 ECM_CAF=c("POSTN","COL1A1","COL1A2","COL3A1","COL5A1","COL5A2","DCN","LUM","FAP","LRRC15","THY1","FN1","SPARC","BGN","CTHRC1","LOX","MMP2","MMP11"),
 myCAF=c("ACTA2","TAGLN","MYL9","TPM2","CNN1","MYLK","MYH11","TPM1","ACTG2","DES"),
 iCAF=c("IL6","CXCL12","CXCL14","CCL2","LIF","CXCL1","CXCL2","IL1B","CFD","C3","C7"),
 apCAF=c("HLA-DRA","HLA-DPA1","HLA-DPB1","CD74","HLA-DRB1","HLA-DQA1","HLA-DQB1","HLA-DMA"),
 pericyte_check=c("RGS5","PDGFRB","MCAM","CSPG4","NOTCH3","CD248"))
for(nm in names(signatures)) {
 g <- intersect(signatures[[nm]], rownames(caf)); if(length(g)>=2) {
  caf <- AddModuleScore(caf, list(g), name=paste0(nm,"_score"), ctrl=100)
  names(caf@meta.data)[names(caf@meta.data)==paste0(nm,"_score1")] <- paste0(nm,"_score")
 }}
caf <- FindNeighbors(caf, reduction="harmony50", dims=1:30, k.param=20)
for(res in c(0.05,0.10,0.15,0.20,0.30,0.40,0.50))
 caf <- FindClusters(caf, resolution=res, cluster.name=paste0("CAF_snn_res.",res), algorithm=1)
Idents(caf) <- "CAF_snn_res.0.2"
markers <- FindAllMarkers(caf, only.pos=TRUE, min.pct=0.1, logfc.threshold=0.1)
write.csv(markers, pkg_path("reproduced","CAF_markers_res_0_2.csv"), row.names=FALSE)
saveRDS(caf, pkg_path("reproduced","checkpoints","05_CAF_multi_resolution.rds"))
