#!/usr/bin/env Rscript
# Runtime: R 4.4.3; qs 0.26.3; data.table 1.16.0. Parameters: config/analysis_config.R.

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(qs)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 04_validate_outputs.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
result_dir <- file.path(module_root, "results")
figure_dir <- file.path(module_root, "figures")
object_dir <- file.path(module_root, "objects")

projection <- qread(file.path(object_dir, "CRA001160_frozen_MP_projection_matrices.qs"))
dt <- as.data.table(projection$cell_metadata)
overlap <- fread(file.path(result_dir, "01_gene_overlap_QC.tsv"))
sample_counts <- fread(file.path(result_dir, "03_fibroblast_core_sample_counts.tsv"))
within <- fread(file.path(result_dir, "04_ITGA11_program_within_patient.tsv"))
meta <- fread(file.path(result_dir, "04_ITGA11_program_meta_summary.tsv"))
two_part <- fread(file.path(result_dir, "04_ITGA11_program_two_part_sensitivity.tsv"))
lopo <- fread(file.path(result_dir, "04_ITGA11_program_leave_one_patient_out.tsv"))

fraction_error <- max(abs(colSums(projection$H_fraction, na.rm = TRUE) - 1))
checks <- data.table(
  check = c(
    "cell_rows_equal_10232",
    "fibroblast_core_equal_5572",
    "unique_cell_ids",
    "eligible_patient_n_equal_19",
    "W_shared_gene_n_equal_307",
    "minimum_weight_retained_ge_0.90",
    "minimum_UCell_gene_fraction_ge_0.90",
    "ITGA11_absent_from_W",
    "ITGA11_absent_from_all_UCell_signatures",
    "all_UCell_finite",
    "all_NMF_absolute_finite_nonnegative",
    "fraction_sum_error_le_1e-8",
    "patient_effect_rows_complete",
    "meta_summary_rows_equal_3",
    "two_part_rows_equal_1",
    "LOPO_rows_complete",
    "all_png_figures_exist",
    "all_pdf_figures_exist"
  ),
  pass = c(
    nrow(dt) == 10232,
    sum(dt$analysis_compartment == "fibroblast_core") == 5572,
    !anyDuplicated(dt$cell),
    sum(sample_counts$main_inference_eligible) == 19,
    nrow(projection$W_shared_l1) == 307,
    min(overlap$frozen_weight_retained) >= 0.90,
    min(overlap$UCell_gene_fraction) >= 0.90,
    !("ITGA11" %in% rownames(projection$W_frozen)),
    !any(vapply(projection$frozen_UCell_features, function(x) "ITGA11" %in% x, logical(1))),
    all(is.finite(projection$UCell)),
    all(is.finite(projection$H_absolute) & projection$H_absolute >= -1e-12),
    fraction_error <= 1e-8,
    nrow(within) == 19 * 3,
    nrow(meta) == 3,
    nrow(two_part) == 1,
    nrow(lopo) == 19 * 3,
    all(file.exists(file.path(figure_dir, sprintf("%02d_%s.png", 1:5, c(
      "projection_gene_coverage",
      "score_concordance",
      "frozen_program_UMAP",
      "patient_ITGA11_program_correlations",
      "programs_by_local_fibroblast_state"
    ))))),
    all(file.exists(file.path(figure_dir, sprintf("%02d_%s.pdf", 1:5, c(
      "projection_gene_coverage",
      "score_concordance",
      "frozen_program_UMAP",
      "patient_ITGA11_program_correlations",
      "programs_by_local_fibroblast_state"
    )))))
  ),
  detail = c(
    nrow(dt),
    sum(dt$analysis_compartment == "fibroblast_core"),
    uniqueN(dt$cell),
    sum(sample_counts$main_inference_eligible),
    nrow(projection$W_shared_l1),
    min(overlap$frozen_weight_retained),
    min(overlap$UCell_gene_fraction),
    !("ITGA11" %in% rownames(projection$W_frozen)),
    !any(vapply(projection$frozen_UCell_features, function(x) "ITGA11" %in% x, logical(1))),
    all(is.finite(projection$UCell)),
    all(is.finite(projection$H_absolute) & projection$H_absolute >= -1e-12),
    fraction_error,
    nrow(within),
    nrow(meta),
    nrow(two_part),
    nrow(lopo),
    sum(file.exists(list.files(figure_dir, pattern = "\\.png$", full.names = TRUE))),
    sum(file.exists(list.files(figure_dir, pattern = "\\.pdf$", full.names = TRUE)))
  )
)
fwrite(checks, file.path(result_dir, "99_output_validation.tsv"), sep = "\t")
if (!all(checks$pass)) {
  print(checks[pass == FALSE])
  stop("Output validation failed")
}
cat("All", nrow(checks), "output validation checks passed.\n")
