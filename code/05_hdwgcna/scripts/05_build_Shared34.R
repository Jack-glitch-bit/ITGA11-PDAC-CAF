#!/usr/bin/env Rscript
# Deterministically reconstruct Shared34 as intersect(HWM4, frozen MP2).
# Environment and program versions are recorded in config/analysis_config.R.
suppressPackageStartupMessages({library(data.table);library(qs)})
arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
root_dir <- dirname(dirname(normalizePath(sub("^--file=","",arg),winslash="/",mustWork=TRUE)))
source(file.path(root_dir,"config","analysis_config.R"),encoding="UTF-8")
membership <- fread(file.path(root_dir,"results","07_GSE_all_module_membership.tsv"))
hub_ranking <- fread(file.path(root_dir,"results","10_GSE_module_hub_ranking.tsv"))
projection <- qread(nmf_projection_qs)
hwm4 <- unique(membership[module=="HWM4",gene_name])
mp2 <- unique(as.character(projection$UCell_features$MP2))
network_universe <- unique(membership$gene_name)
shared <- intersect(mp2,hwm4)
if(length(hwm4)!=289L) stop("HWM4 size differs from 289")
if(length(mp2)!=118L) stop("MP2 size differs from 118")
if(length(shared)!=34L) stop("Shared set size differs from 34")
if("ITGA11" %in% shared) stop("ITGA11 must not be in Shared34")
shared_tbl <- data.table(
  gene=shared,
  rank_in_MP2=match(shared,mp2),
  rank_in_HWM4_kME=hub_ranking[module=="HWM4"][match(shared,gene_name),hub_rank]
)
setorder(shared_tbl,rank_in_MP2)
fwrite(shared_tbl,file.path(root_dir,"results","20_Shared34_consensus_genes.tsv"),sep="\t")
a <- length(shared); b <- length(hwm4)-a; c <- length(intersect(mp2,network_universe))-a; d <- length(network_universe)-a-b-c
ft <- fisher.test(matrix(c(a,b,c,d),nrow=2))
stat <- data.table(HWM4_n=length(hwm4),MP2_in_network_n=length(intersect(mp2,network_universe)),Shared34_n=a,universe_n=length(network_universe),odds_ratio=unname(ft$estimate),p_value=ft$p.value)
overlap <- fread(file.path(root_dir,"results","19_hdWGCNA_NMF_signature_overlap.tsv"))
stat[,BH_q_from_all_HWMxMP:=overlap[module=="HWM4" & NMF_program=="MP2",q_value]]
fwrite(stat,file.path(root_dir,"results","21_Shared34_recomputed_statistics.tsv"),sep="\t")
cat("Shared34 reconstructed:",length(shared),"genes; ITGA11 absent.\n")
