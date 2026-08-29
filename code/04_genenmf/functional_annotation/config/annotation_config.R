# Frozen formal annotation configuration and environment record.
# R 4.4.3; GeneNMF 0.9.2; clusterProfiler 4.10.1; ReactomePA 1.48.0;
# fgsea 1.28.0; msigdbr 7.5.1; AnnotationDbi 1.70.0; org.Hs.eg.db 3.18.0.
config_file <- normalizePath(sys.frame(1)$ofile,winslash="/",mustWork=TRUE)
module_dir_from_config <- dirname(dirname(config_file))
parent_nmf_dir <- dirname(module_dir_from_config)
analysis_date <- "2026-07-23"
analysis_seed <- 20260723L
r_executable <- Sys.getenv("RSCRIPT_EXE", unset = "Rscript")
r_user_library <- Sys.getenv("R_LIBS_USER", unset = NA_character_)
primary_fit_qs <- file.path(parent_nmf_dir,"objects","01_geneNMF_programs_primary.qs")
primary_mp_qs <- file.path(parent_nmf_dir,"objects","02_geneNMF_metaprograms_all_sensitivities.qs")
frozen_discovery_qs <- file.path(parent_nmf_dir,"objects","03_frozen_geneNMF_discovery_object.qs")
retained_gene_table <- file.path(parent_nmf_dir,"results","05_primary_metaprogram_genes_weights.tsv")
hvg_table <- file.path(parent_nmf_dir,"results","02_shared_HVGs.tsv")
specificity_weight <- 5
primary_mp_object_name <- "primary_nMP5"
ora_p_adjust_method <- "BH"
ora_p_value_cutoff <- 1
ora_q_value_cutoff <- 1
min_gene_set_size <- 10L
max_gene_set_size <- 500L
significance_cutoff <- 0.05
msigdb_collections <- list(
 HALLMARK=list(category="H",subcategory=NULL),
 REACTOME=list(category="C2",subcategory="CP:REACTOME"),
 GO_BP=list(category="C5",subcategory="GO:BP"),
 KEGG=list(category="C2",subcategory="CP:KEGG"))
focus_theme_regex <- list(
 COLLAGEN_ECM="COLLAGEN|EXTRACELLULAR_MATRIX|ECM_|MATRIX_ORGANIZATION|MATRIX_ASSEMBLY",
 FOCAL_INTEGRIN_ADHESION="FOCAL_ADHESION|INTEGRIN|CELL_MATRIX_ADHESION|SUBSTRATE_ADHESION",
 ACTOMYOSIN_CONTRACTION="ACTOMYOSIN|MUSCLE_CONTRACTION|SMOOTH_MUSCLE|CONTRACTILE|ACTIN_MYOSIN|ACTIN_FILAMENT",
 TGFB="TGF_BETA|TGFB|SMAD", INTERFERON="INTERFERON|IFN_|ANTIVIRAL|RESPONSE_TO_VIRUS",
 AP1_IMMEDIATE_EARLY="AP_1|IMMEDIATE_EARLY|RESPONSE_TO_STRESS|HEAT_SHOCK|MAPK|ERK|JUN|FOS",
 HYPOXIA="HYPOXIA|OXYGEN_LEVEL", NFKB_INFLAMMATION="NFKB|NF_KAPPA|INFLAMMATORY|TNFA_SIGNALING")
