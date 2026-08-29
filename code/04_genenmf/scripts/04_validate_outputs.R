#!/usr/bin/env Rscript

# Independent output validation for the reconstructed NMF module.

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(data.table)
  library(qs)
})

options(stringsAsFactors = FALSE, width = 180)

args0 <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args0, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
module_dir <- dirname(dirname(script_path))
source(file.path(module_dir, "config", "analysis_config.R"), encoding = "UTF-8")

results_dir <- file.path(module_dir, "results")
objects_dir <- file.path(module_dir, "objects")
docs_dir <- file.path(module_dir, "docs")
dir.create(docs_dir, recursive = TRUE, showWarnings = FALSE)

checks <- list()
add_check <- function(name, pass, observed, expected, severity = "blocker") {
  checks[[length(checks) + 1L]] <<- data.table(
    check = name,
    pass = isTRUE(pass),
    observed = as.character(observed),
    expected = as.character(expected),
    severity = severity
  )
}

required_outputs <- c(
  "00_package_versions.tsv",
  "00_input_manifest.tsv",
  "01_input_ECM_CAF_sample_QC.tsv",
  "02_shared_HVGs.tsv",
  "02_ITGA11_ITGB1_feature_policy.tsv",
  "03_geneNMF_model_manifest.tsv",
  "04_primary_metaprogram_metrics.tsv",
  "04_primary_metaprogram_composition.tsv",
  "05_primary_metaprogram_genes_weights.tsv",
  "06_primary_W_matrix_QC.tsv",
  "07_ECM_CAF_cell_program_scores.tsv.gz",
  "08_score_type_concordance.tsv",
  "11_ITGA11_program_patient_associations.tsv",
  "11_ITGA11_program_patient_association_summary.tsv",
  "12_projection_and_policy_QC.tsv",
  "13_primary_metaprogram_working_labels.tsv",
  "14_figure_chart_map.tsv"
)
missing_outputs <- required_outputs[!file.exists(file.path(results_dir, required_outputs))]
add_check(
  "required_result_files_present",
  length(missing_outputs) == 0L,
  if (length(missing_outputs)) paste(missing_outputs, collapse = "; ") else "all present",
  "all required result files"
)

required_figures <- as.vector(outer(
  paste0("Figure_", 1:4),
  c(".png", ".pdf"),
  paste0
))
actual_figure_files <- list.files(file.path(module_dir, "figures"))
add_check(
  "eight_figure_exports_present",
  length(actual_figure_files) == 8L &&
    sum(grepl("\\.png$", actual_figure_files)) == 4L &&
    sum(grepl("\\.pdf$", actual_figure_files)) == 4L,
  paste(length(actual_figure_files), "files"),
  "four PNG and four PDF files"
)

pkg <- fread(file.path(results_dir, "00_package_versions.tsv"))
gene_nmf_version <- pkg[package == "GeneNMF", version]
milor_version <- pkg[package == "miloR", version]
add_check("GeneNMF_version", identical(gene_nmf_version, "0.9.2"), gene_nmf_version, "0.9.2")
add_check("miloR_version", identical(milor_version, "2.0.0"), milor_version, "2.0.0")

disc <- qs::qread(file.path(objects_dir, "03_frozen_geneNMF_discovery_object.qs"))
scores_obj <- qs::qread(file.path(objects_dir, "04_ECM_CAF_program_projection_scores.qs"))
scores <- fread(file.path(results_dir, "07_ECM_CAF_cell_program_scores.tsv.gz"))

add_check("cell_rows", nrow(scores) == 3918L, nrow(scores), 3918L)
add_check("unique_cell_ids", uniqueN(scores$cell_id) == 3918L, uniqueN(scores$cell_id), 3918L)
add_check(
  "tumor_cell_rows",
  scores[tissue_context == "Tumor", .N] == 3616L,
  scores[tissue_context == "Tumor", .N],
  3616L
)
add_check(
  "tumor_patient_count",
  scores[tissue_context == "Tumor", uniqueN(sample_name)] == 6L,
  scores[tissue_context == "Tumor", uniqueN(sample_name)],
  6L
)

mp_names <- paste0("MP", 1:5)
fraction_cols <- paste0(mp_names, "_NMF_fraction")
absolute_cols <- paste0(mp_names, "_NMF_absolute")
ucell_cols <- paste0(mp_names, "_UCell")
fraction_error <- max(abs(rowSums(as.matrix(scores[, ..fraction_cols])) - 1))
add_check("fraction_row_sum", fraction_error < 1e-10, format(fraction_error, scientific = TRUE), "<1e-10")
add_check(
  "absolute_finite_nonnegative",
  all(is.finite(as.matrix(scores[, ..absolute_cols]))) &&
    all(as.matrix(scores[, ..absolute_cols]) >= 0),
  "all finite and nonnegative",
  "TRUE"
)
add_check(
  "UCell_finite_range",
  all(is.finite(as.matrix(scores[, ..ucell_cols]))) &&
    all(as.matrix(scores[, ..ucell_cols]) >= 0) &&
    all(as.matrix(scores[, ..ucell_cols]) <= 1),
  paste0(
    "range=",
    paste(range(as.matrix(scores[, ..ucell_cols])), collapse = " to ")
  ),
  "finite values in [0,1]"
)

policy <- fread(file.path(results_dir, "02_ITGA11_ITGB1_feature_policy.tsv"))
add_check(
  "ITGA11_only_explicit_gene_block",
  identical(disc$explicit_blocklist, "ITGA11") &&
    policy[gene == "ITGA11", explicit_blocklist] &&
    !policy[gene == "ITGB1", explicit_blocklist],
  paste(disc$explicit_blocklist, collapse = ","),
  "ITGA11 only"
)
add_check(
  "ITGA11_not_in_HVG",
  !"ITGA11" %in% disc$shared_hvg,
  "ITGA11 absent",
  "absent"
)
add_check(
  "ITGB1_ordinary_selection_outcome",
  !policy[gene == "ITGB1", explicit_blocklist],
  paste0("selected_as_HVG=", policy[gene == "ITGB1", selected_as_shared_HVG]),
  "not explicitly blocked"
)

W <- scores_obj$W
weight_sum_error <- max(abs(colSums(W) - 1))
add_check("consensus_W_column_sum", weight_sum_error < 1e-10, format(weight_sum_error, scientific = TRUE), "<1e-10")

message("Independent spot-check: reload requested QS and verify direct ITGA11 extraction")
caf <- qs::qread(input_qs)
DefaultAssay(caf) <- "RNA"
check_cells <- scores$cell_id[c(1L, 101L, 1001L, 2001L, 3918L)]
direct <- as.numeric(GetAssayData(caf, assay = "RNA", layer = "data")["ITGA11", check_cells])
reported <- scores[match(check_cells, cell_id), ITGA11_log1p]
direct_error <- max(abs(direct - reported))
add_check("ITGA11_direct_RNA_data_spotcheck", direct_error < 1e-12, format(direct_error, scientific = TRUE), "<1e-12")
rm(caf)
invisible(gc())

concordance <- fread(file.path(results_dir, "08_score_type_concordance.tsv"))
mp3_recorded <- concordance[
  metaprogram == "MP3" & score_1 == "absolute" & score_2 == "UCell",
  spearman_rho_tumor_ECM_CAF
]
mp3_recomputed <- cor(
  scores[tissue_context == "Tumor", MP3_NMF_absolute],
  scores[tissue_context == "Tumor", MP3_UCell],
  method = "spearman"
)
add_check(
  "score_concordance_spotcheck",
  abs(mp3_recorded - mp3_recomputed) < 1e-12,
  sprintf("%.12f", mp3_recomputed),
  sprintf("%.12f", mp3_recorded)
)

association <- fread(file.path(results_dir, "11_ITGA11_program_patient_associations.tsv"))
recorded <- association[
  metaprogram == "MP2" & score_type == "UCell" & sample_name == "PDAC2",
  spearman_rho
]
recomputed <- cor(
  scores[sample_name == "PDAC2" & tissue_context == "Tumor", ITGA11_log1p],
  scores[sample_name == "PDAC2" & tissue_context == "Tumor", MP2_UCell],
  method = "spearman"
)
add_check(
  "ITGA11_MP2_patient_correlation_spotcheck",
  abs(recorded - recomputed) < 1e-12,
  sprintf("%.12f", recomputed),
  sprintf("%.12f", recorded)
)

validation <- rbindlist(checks)
fwrite(validation, file.path(results_dir, "15_independent_validation_checks.tsv"), sep = "\t")

overall <- if (any(!validation$pass & validation$severity == "blocker")) {
  "Needs revision"
} else if (any(!validation$pass)) {
  "Share with caveats"
} else {
  "Ready to share"
}

report_lines <- c(
  "# NMF 模块质控与验证报告",
  "",
  paste0("**总体结论：", overall, "**"),
  "",
  "## 验证范围",
  "",
  "- 输入对象、细胞范围与样本数；",
  "- ITGA11/ITGB1 基因处理政策；",
  "- NMF 绝对投影、fraction 与 UCell 的数值完整性；",
  "- ITGA11 从 Seurat RNA data 层直接提取的独立抽查；",
  "- 关键相关系数的独立重算；",
  "- 结果表和图件是否齐全。",
  "",
  "## 验证结果",
  "",
  paste0(
    "- 通过：", sum(validation$pass),
    "；未通过：", sum(!validation$pass),
    "；总检查数：", nrow(validation), "。"
  ),
  "",
  "完整逐项结果见 `results/15_independent_validation_checks.tsv`。",
  "",
  "## 方法学边界",
  "",
  "- GeneNMF 程序是无监督共变结构，不等同于固定 CAF 亚型。",
  "- UCell 是主要的非组成性投影；NMF fraction 是总和为 1 约束下的补充评分。",
  "- 患者内细胞相关用于描述状态协变；跨患者一致方向比细胞级 p 值更重要。",
  "- 结果不能单独证明 ITGA11 导致程序变化，因果机制仍需扰动或组织实验。"
)
writeLines(
  report_lines,
  file.path(docs_dir, "质控与验证报告.md"),
  useBytes = TRUE
)

if (overall == "Needs revision") stop("Validation blockers detected")
message("Validation completed: ", overall)
