# =============================================================================
# Frozen full-cell, dual-cohort virtual-knockout configuration.
# Runtime: Windows 11 x86_64; R 4.4.3 (2025-02-28 ucrt).
# Core versions: scTenifoldKnk 1.0.2; scTenifoldNet 1.3; Seurat 5.1.0;
# SeuratObject 5.0.2; Matrix 1.7-2; RSpectra 0.16-2; RhpcBLASctl 0.23-42.
# qs 0.26.3; data.table 1.16.0. Exact runtime versions are recorded in QA.
# No patient balancing, target-positive filtering, or sensitivity analysis.
# =============================================================================

# Do not normalize: it would resolve the ASCII junction to a non-ASCII path.
analysis_root <- file.path(dirname(sys.frame(1)$ofile), "..")

input_link_root <- Sys.getenv("ITGA11_VKO_INPUT_LINK_ROOT", unset = "")
if (!nzchar(input_link_root)) {
  stop("ITGA11_VKO_INPUT_LINK_ROOT is not set; run the top-level run_all.ps1 wrapper.")
}
decouple_input_dir <- file.path(input_link_root, "decouple_inputs")
hdwgcna_result_dir <- file.path(input_link_root, "hdwgcna_results")

gse_input <- file.path(decouple_input_dir, "03_GSE_network_with_frozen_module_scores_manual_marker.qs")
cra_input <- file.path(decouple_input_dir, "06_CRA_matrix_with_frozen_hdWGCNA_scores.qs")
hwm4_input <- file.path(decouple_input_dir, "12_frozen_top50_module_UCell_signatures.tsv")
mp2_input <- file.path(decouple_input_dir, "NMF_primary_metaprogram_genes_weights.tsv")
shared34_input <- file.path(hdwgcna_result_dir, "20_Shared34_consensus_genes.tsv")

cohort_inputs <- c(GSE212966 = gse_input, CRA001160 = cra_input)
expected_cells <- c(GSE212966 = 3616L, CRA001160 = 2100L)
target_genes <- c("ITGA11", "TGFBR1", "TGFBR2", "SMAD2", "SMAD3")

# Common space: detected in >=5% of cells in both cohorts, then top 5,000
# by the mean of within-cohort log-data variance ranks.
network_gene_cap <- 5000L
detection_fraction_min <- 0.05

# Frozen scTenifoldKnk 1.0.2 core parameters.
# All cells form the eligible pool; each network bootstraps 500 with replacement.
nc_lambda <- 0
nc_nNet <- 10L
nc_nCells <- 500L
nc_nComp <- 3L
nc_scaleScores <- TRUE
nc_symmetric <- FALSE
nc_q <- 0.90
td_K <- 3L
td_maxIter <- 1000L
td_maxError <- 1e-5
td_nDecimal <- 3L
ma_nDim <- 2L
n_cores_per_cohort <- 7L
network_workers_per_cohort <- 5L

cohort_seeds <- c(GSE212966 = 2026081501L, CRA001160 = 2026081502L)

derived_dir <- file.path(analysis_root, "derived_inputs")
objects_dir <- file.path(analysis_root, "objects")
outputs_dir <- file.path(analysis_root, "outputs")
figures_dir <- file.path(analysis_root, "figures")
qa_dir <- file.path(analysis_root, "qa")
logs_dir <- file.path(analysis_root, "logs")
temp_dir <- file.path(analysis_root, "temp")
