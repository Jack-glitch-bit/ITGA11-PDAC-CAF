# Full computational step: raw 10X -> QC -> LogNormalize/HVG/PCA/Harmony -> dims30 graph/UMAP.
# Environment and exact historical package versions are declared in 00_environment_config.R.
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "00_environment_config.R"))
check_packages(required_for_full)
suppressPackageStartupMessages({library(Seurat); library(harmony)})

meta <- read.csv(pkg_path("inputs", "metadata", "sample_metadata.csv"), check.names=FALSE)
raw_root <- pkg_path("inputs", "raw_10x")
out <- ensure_dir("reproduced", "checkpoints")
log_dir <- ensure_dir("logs")

objs <- lapply(seq_len(nrow(meta)), function(i) {
  x <- Read10X(file.path(raw_root, meta$geo_accession[i]))
  s <- CreateSeuratObject(x, project="GSE212966", min.cells=0, min.features=0)
  for (nm in c("geo_accession","sample_name","group","tissue","condition","pair_id")) s[[nm]] <- meta[[nm]][i]
  s[["percent.mt"]] <- PercentageFeatureSet(s, pattern="^MT-")
  s
})
names(objs) <- meta$sample_name
obj <- merge(objs[[1]], objs[-1], add.cell.ids=meta$sample_name, project="GSE212966")
saveRDS(obj, file.path(out, "01_merged_unfiltered.rds"))

keep <- obj$nFeature_RNA >= 500 & obj$nCount_RNA >= 1000 & obj$percent.mt <= 20
obj <- subset(obj, cells=colnames(obj)[keep])
if (inherits(obj[["RNA"]], "Assay5")) obj[["RNA"]] <- JoinLayers(obj[["RNA"]])
detected <- rowSums(GetAssayData(obj, assay="RNA", layer="counts") > 0)
obj <- obj[detected >= 10, ]
saveRDS(obj, file.path(out, "02_qc_filtered.rds"))

obj <- NormalizeData(obj, normalization.method="LogNormalize", scale.factor=10000)
obj <- FindVariableFeatures(obj, selection.method="vst", nfeatures=3000)
obj <- ScaleData(obj, features=VariableFeatures(obj))
obj <- RunPCA(obj, features=VariableFeatures(obj), npcs=50)
obj <- RunHarmony(obj, group.by.vars="sample_name", reduction.use="pca", dims.use=1:50,
                  reduction.save="harmony50")
obj <- FindNeighbors(obj, reduction="harmony50", dims=1:30,
                     graph.name="RNA_snn_harmony30", k.param=20)
for (res in c(round(seq(0.01,0.2,length.out=10),4), 0.05)) {
  obj <- FindClusters(obj, graph.name="RNA_snn_harmony30",
                      cluster.name=paste0("cluster_d30_res.",res),
                      resolution=res, algorithm=1)
}
obj <- RunUMAP(obj, reduction="harmony50", dims=1:30, reduction.name="umap_harmony30",
               reduction.key="UMAPH30_", n.neighbors=30, min.dist=0.3, spread=1, seed.use=1234)
saveRDS(obj, file.path(out, "03_integrated_dims30.rds"))
writeLines(capture.output(sessionInfo()), file.path(log_dir,"sessionInfo_full_step01.txt"))
