#!/usr/bin/env Rscript
# See config/analysis_config.R for environment and versions.

suppressPackageStartupMessages({
  library(qs)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
})

options(stringsAsFactors = FALSE, width = 180, scipen = 999)
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg)
source(file.path(dirname(dirname(script_path)), "config", "analysis_config.R"), encoding = "UTF-8")

invisible(lapply(c(derived_dir, objects_dir, outputs_dir, figures_dir, qa_dir, logs_dir, temp_dir),
                 dir.create, recursive = TRUE, showWarnings = FALSE))

required_files <- c(cohort_inputs, hwm4_input, mp2_input, shared34_input)
if (any(!file.exists(required_files))) {
  stop("Missing input files: ", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

message("[1/5] Loading the two frozen Seurat objects")
gse <- qread(gse_input)
cra <- qread(cra_input)
objs <- list(GSE212966 = gse, CRA001160 = cra)

message("[2/5] Validating objects, RNA counts, cell counts, and KO targets")
input_qc <- rbindlist(lapply(names(objs), function(cohort) {
  obj <- objs[[cohort]]
  if (!inherits(obj, "Seurat")) stop(cohort, " is not a Seurat object")
  if (!"RNA" %in% Assays(obj)) stop(cohort, " lacks the RNA assay")
  if (!"counts" %in% Layers(obj[["RNA"]])) stop(cohort, " lacks the RNA counts layer")
  counts <- LayerData(obj, assay = "RNA", layer = "counts")
  data.table(
    cohort = cohort,
    n_genes = nrow(counts),
    n_cells = ncol(counts),
    expected_cells = expected_cells[[cohort]],
    cell_count_pass = ncol(counts) == expected_cells[[cohort]],
    duplicate_gene_names = sum(duplicated(rownames(counts))),
    duplicate_cell_names = sum(duplicated(colnames(counts))),
    min_library_size = min(Matrix::colSums(counts)),
    max_library_size = max(Matrix::colSums(counts)),
    all_targets_present = all(target_genes %in% rownames(counts))
  )
}))
fwrite(input_qc, file.path(qa_dir, "00_input_object_QC.tsv"), sep = "\t")
if (any(!input_qc$cell_count_pass) || any(!input_qc$all_targets_present) ||
    any(input_qc$duplicate_gene_names > 0) || any(input_qc$duplicate_cell_names > 0)) {
  stop("Input validation failed; see qa/00_input_object_QC.tsv")
}

gse_counts <- LayerData(gse, assay = "RNA", layer = "counts")
cra_counts <- LayerData(cra, assay = "RNA", layer = "counts")
gse_data <- LayerData(gse, assay = "RNA", layer = "data")
cra_data <- LayerData(cra, assay = "RNA", layer = "data")

message("[3/5] Computing common detectable genes and target detection")
shared <- intersect(rownames(gse_counts), rownames(cra_counts))
gse_detect <- Matrix::rowMeans(gse_counts[shared, , drop = FALSE] != 0)
cra_detect <- Matrix::rowMeans(cra_counts[shared, , drop = FALSE] != 0)
eligible <- shared[gse_detect >= detection_fraction_min & cra_detect >= detection_fraction_min]

target_qc <- data.table(
  gene = target_genes,
  GSE212966_detected_fraction = as.numeric(gse_detect[target_genes]),
  CRA001160_detected_fraction = as.numeric(cra_detect[target_genes]),
  shared_detectable_5pct = target_genes %in% eligible
)
fwrite(target_qc, file.path(qa_dir, "01_target_gene_detection_QC.tsv"), sep = "\t")
if (!all(target_qc$shared_detectable_5pct)) stop("At least one KO target fails the 5% threshold")

message("[4/5] Freezing programs and selecting the common 5,000-gene space")
hwm <- fread(hwm4_input)[module == "HWM4", .(program = "HWM4_no_ITGA11", gene = gene_name)]
mp <- fread(mp2_input)[metaprogram == "MP2", .(program = "MP2", gene)]
sh <- fread(shared34_input)[, .(program = "Shared34", gene)]
programs <- unique(rbindlist(list(hwm, mp, sh)))
programs <- programs[gene != "ITGA11"]
programs[, eligible_in_both := gene %in% eligible]
fwrite(programs, file.path(derived_dir, "02_frozen_program_gene_sets.tsv"), sep = "\t")

sparse_variance <- function(x) {
  mu <- Matrix::rowMeans(x)
  pmax(0, Matrix::rowMeans(x ^ 2) - mu ^ 2)
}
vg <- sparse_variance(gse_data[eligible, , drop = FALSE])
vc <- sparse_variance(cra_data[eligible, , drop = FALSE])
ranking <- data.table(
  gene = eligible,
  GSE212966_detected_fraction = as.numeric(gse_detect[eligible]),
  CRA001160_detected_fraction = as.numeric(cra_detect[eligible]),
  GSE212966_logdata_variance = as.numeric(vg),
  CRA001160_logdata_variance = as.numeric(vc)
)
ranking[, GSE_variance_rank := frank(-GSE212966_logdata_variance, ties.method = "average")]
ranking[, CRA_variance_rank := frank(-CRA001160_logdata_variance, ties.method = "average")]
ranking[, cross_cohort_mean_rank := (GSE_variance_rank + CRA_variance_rank) / 2]

forced <- unique(c(target_genes, programs[eligible_in_both == TRUE, gene]))
forced <- intersect(forced, eligible)
ranking[, forced_target_or_program := gene %in% forced]
setorder(ranking, -forced_target_or_program, cross_cohort_mean_rank, gene)
selected <- ranking[seq_len(min(network_gene_cap, .N))]
selected[, network_rank := seq_len(.N)]
if (nrow(selected) != network_gene_cap || !all(target_genes %in% selected$gene)) {
  stop("The common network space is not 5,000 genes or lacks a KO target")
}
fwrite(selected, file.path(derived_dir, "01_common_5000_network_genes.tsv"), sep = "\t")
fwrite(ranking, file.path(derived_dir, "01_all_shared_detectable_gene_ranking.tsv.gz"), sep = "\t")

coverage <- programs[, .(
  frozen_gene_n = uniqueN(gene),
  eligible_gene_n = uniqueN(gene[eligible_in_both]),
  selected_network_gene_n = uniqueN(gene[gene %in% selected$gene])
), by = program]
coverage[, selected_fraction := selected_network_gene_n / frozen_gene_n]
fwrite(coverage, file.path(qa_dir, "01_program_gene_coverage_QC.tsv"), sep = "\t")

parameter_table <- data.table(
  parameter = c(
    "analysis_design", "patient_balancing", "positive_cell_filter", "sensitivity_analysis",
    "GSE212966_cells", "CRA001160_cells", "target_genes", "shared_present_genes",
    "shared_detectable_genes", "network_gene_cap", "detection_fraction_min",
    "nc_lambda", "nc_nNet", "nc_nCells", "nc_nComp", "nc_scaleScores",
    "nc_symmetric", "nc_q", "td_K", "td_maxIter", "td_maxError", "td_nDecimal",
    "ma_nDim", "parallel_cohorts", "cores_per_cohort", "network_workers_per_cohort"
  ),
  value = c(
    "all cells; cohorts independently networked and knocked out", "none", "none", "none",
    expected_cells[["GSE212966"]], expected_cells[["CRA001160"]], paste(target_genes, collapse = ";"),
    length(shared), length(eligible), network_gene_cap, detection_fraction_min,
    nc_lambda, nc_nNet, nc_nCells, nc_nComp, nc_scaleScores, nc_symmetric, nc_q,
    td_K, td_maxIter, td_maxError, td_nDecimal, ma_nDim, TRUE, n_cores_per_cohort,
    network_workers_per_cohort
  )
)
fwrite(parameter_table, file.path(derived_dir, "00_frozen_analysis_parameters.tsv"), sep = "\t")

message("[5/5] Recording runtime environment")
packages <- c("R", "scTenifoldKnk", "scTenifoldNet", "Seurat", "SeuratObject", "Matrix",
              "RSpectra", "RhpcBLASctl", "qs", "data.table", "ggplot2")
versions <- data.table(
  software = packages,
  version = c(R.version.string, vapply(packages[-1], function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else "NOT_INSTALLED"
  }, character(1)))
)
fwrite(versions, file.path(qa_dir, "02_runtime_versions.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(qa_dir, "02_sessionInfo.txt"), useBytes = TRUE)

rm(gse, cra, objs, gse_counts, cra_counts, gse_data, cra_data)
invisible(gc(full = TRUE))
message("Input validation complete; common network genes: ", nrow(selected))
