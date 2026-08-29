# Read-only validation of frozen GSE212966 objects.
# Runtime and expected versions: see 00_environment_config.R (R 4.4.3; Seurat 5.1.0; qs 0.26.3).
source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1])), "00_environment_config.R"))
check_packages(required_for_validation)
suppressPackageStartupMessages({library(Seurat); library(qs)})

qa_dir <- ensure_dir("qa"); tab_dir <- ensure_dir("outputs","tables"); env_dir <- ensure_dir("environment")
caf_path <- pkg_path("outputs","frozen_objects","GSE212966_CAF_annotated_res0.2.qs")
all_path <- pkg_path("outputs","frozen_objects","GSE212966_merged_CAF_subclusters.qs")

checks <- list()
add_check <- function(id, item, observed, expected, pass, evidence) {
  checks[[length(checks)+1L]] <<- data.frame(id=id,item=item,observed=as.character(observed),
    expected=as.character(expected),pass=as.logical(pass),evidence=evidence,stringsAsFactors=FALSE)
}
add_check("Q01","CAF qs exists",file.exists(caf_path),TRUE,file.exists(caf_path),caf_path)
add_check("Q02","merged qs exists",file.exists(all_path),TRUE,file.exists(all_path),all_path)

pkg_versions <- check_packages(required_for_validation)
write.table(pkg_versions, file.path(env_dir,"current_validation_package_versions.tsv"), sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()), file.path(env_dir,"current_validation_sessionInfo.txt"))

caf <- qread(caf_path)
add_check("Q03","CAF object class",class(caf)[1],"Seurat",inherits(caf,"Seurat"),caf_path)
add_check("Q04","CAF cell count",ncol(caf),8318,ncol(caf)==8318,caf_path)
add_check("Q05","CAF gene count positive",nrow(caf),">0",nrow(caf)>0,caf_path)
add_check("Q06","CAF subtype field exists","CAF_subtype_res0.2","present","CAF_subtype_res0.2" %in% colnames(caf@meta.data),caf_path)
subtab <- as.data.frame(table(CAF_subtype_res0.2=as.character(caf$CAF_subtype_res0.2)),stringsAsFactors=FALSE)
subtab <- subtab[subtab$Freq>0,,drop=FALSE]
write.table(subtab,file.path(tab_dir,"01_CAF_subtype_res0.2_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
expected_labels <- c("ECM-CAF (cCAF)","iCAF (inflammatory)","apCAF (antigen-presenting)","myCAF (perivascular)","ECM-CAF/myCAF hybrid","IFN-response CAF")
add_check("Q07","CAF subtype count",nrow(subtab),6,nrow(subtab)==6,caf_path)
add_check("Q08","CAF labels exact",paste(sort(subtab$CAF_subtype_res0.2),collapse=";"),paste(sort(expected_labels),collapse=";"),setequal(subtab$CAF_subtype_res0.2,expected_labels),caf_path)
add_check("Q09","CAF resolution column exists","CAF_snn_res.0.2","present","CAF_snn_res.0.2" %in% colnames(caf@meta.data),caf_path)
add_check("Q10","CAF cell names unique",anyDuplicated(colnames(caf)),0,anyDuplicated(colnames(caf))==0,caf_path)

md <- caf@meta.data
sample_candidates <- intersect(c("sample_name","orig.ident","geo_accession"),colnames(md))
for(nm in sample_candidates) {
  z <- as.data.frame(table(value=as.character(md[[nm]])),stringsAsFactors=FALSE)
  write.table(z,file.path(tab_dir,paste0("02_CAF_by_",nm,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
}
add_check("Q11","CAF sample metadata available",paste(sample_candidates,collapse=","),">=1 field",length(sample_candidates)>=1,caf_path)

all <- qread(all_path)
add_check("Q12","Merged object class",class(all)[1],"Seurat",inherits(all,"Seurat"),all_path)
add_check("Q13","Final all-cell count",ncol(all),53399,ncol(all)==53399,all_path)
add_check("Q14","Final gene count positive",nrow(all),">0",nrow(all)>0,all_path)
final_celltype_field <- if ("celltype_merged" %in% colnames(all@meta.data)) "celltype_merged" else if ("celltype_final" %in% colnames(all@meta.data)) "celltype_final" else NA_character_
add_check("Q15","Final celltype field exists",final_celltype_field,"celltype_merged",identical(final_celltype_field,"celltype_merged"),all_path)
add_check("Q16","Final cell names unique",anyDuplicated(colnames(all)),0,anyDuplicated(colnames(all))==0,all_path)
add_check("Q17","CAF cells included in merged object",sum(colnames(caf) %in% colnames(all)),ncol(caf),all(colnames(caf) %in% colnames(all)),paste(caf_path,all_path,sep=" | "))
merged_labels <- as.character(all@meta.data[[final_celltype_field]])
matched_labels <- merged_labels[match(colnames(caf),colnames(all))]
add_check("Q18","CAF celltype labels agree",sum(matched_labels==as.character(caf$CAF_subtype_res0.2)),ncol(caf),all(matched_labels==as.character(caf$CAF_subtype_res0.2)),paste(caf_path,all_path,sep=" | "))
ct <- as.data.frame(table(celltype_final=merged_labels),stringsAsFactors=FALSE); ct<-ct[ct$Freq>0,,drop=FALSE]
write.table(ct,file.path(tab_dir,"03_final_celltype_counts.tsv"),sep="\t",row.names=FALSE,quote=FALSE)

for(nm in intersect(c("sample_name","geo_accession","group","condition","pair_id"),colnames(all@meta.data))) {
 z <- as.data.frame(table(value=as.character(all@meta.data[[nm]])),stringsAsFactors=FALSE)
 write.table(z,file.path(tab_dir,paste0("04_final_by_",nm,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
}
add_check("Q19","Final sample_name count",length(unique(as.character(all$sample_name))),12,"sample_name" %in% colnames(all@meta.data) && length(unique(as.character(all$sample_name)))==12,all_path)
add_check("Q20","Expected reductions in merged object",paste(Reductions(all),collapse=","),"harmony50 and umap_harmony30",all(c("harmony50","umap_harmony30") %in% Reductions(all)),all_path)
add_check("Q21","Raw 10X file count",length(list.files(pkg_path("inputs","raw_10x"),recursive=TRUE,pattern="(barcodes|features|matrix).+gz$")),36,length(list.files(pkg_path("inputs","raw_10x"),recursive=TRUE,pattern="(barcodes|features|matrix).+gz$"))==36,pkg_path("inputs","raw_10x"))
add_check("Q22","Raw GSM directory count",length(list.dirs(pkg_path("inputs","raw_10x"),recursive=FALSE)),12,length(list.dirs(pkg_path("inputs","raw_10x"),recursive=FALSE))==12,pkg_path("inputs","raw_10x"))
add_check("Q23","Manual CAF marker mapping present",file.exists(pkg_path("inputs","manual_marker_mappings","02_CAF_res0.2_manual_marker_mapping.tsv")),TRUE,file.exists(pkg_path("inputs","manual_marker_mappings","02_CAF_res0.2_manual_marker_mapping.tsv")),pkg_path("inputs","manual_marker_mappings"))
add_check("Q24","Manual major-cell marker mapping present",file.exists(pkg_path("inputs","manual_marker_mappings","01_major_cluster_manual_marker_mapping.tsv")),TRUE,file.exists(pkg_path("inputs","manual_marker_mappings","01_major_cluster_manual_marker_mapping.tsv")),pkg_path("inputs","manual_marker_mappings"))

rm(caf,all); gc()
qa <- do.call(rbind,checks)
write.table(qa,file.path(qa_dir,"02_reproduction_validation.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if(any(!qa$pass)) stop("Validation failed: ",paste(qa$id[!qa$pass],collapse=", "))
cat("All ",nrow(qa)," validation checks passed.\n",sep="")
