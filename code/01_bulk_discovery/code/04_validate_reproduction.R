# Program: GSE62452 reproduction validation
# Program version: 1.1.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used: base R utils/stats 4.4.3.
# Validation policy: 28 checks, including raw-P-only output and unpaired design.
# Historical adjusted-P columns are intentionally excluded from comparison.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, winslash = "/")), "utils.R"))
project_dir <- project_dir_from_args()
ensure_dirs(project_dir)

ref_dir <- file.path(project_dir, "historical_reference")
out_dir <- file.path(project_dir, "outputs")
tol <- 1e-10
checks <- list()
add_check <- function(check, pass, observed, expected, severity = "blocker") {
  checks[[length(checks) + 1L]] <<- qa_row(check, if (isTRUE(pass)) "PASS" else "FAIL", observed, expected, severity)
}

# Differential-expression validation.
hist_lim <- read.csv(file.path(ref_dir, "limma差异分析结果.csv"), row.names = 1, check.names = FALSE)
rep_lim <- read.csv(file.path(out_dir, "01_limma_all_genes.csv"), row.names = 1, check.names = FALSE)
add_check("limma_gene_order", identical(rownames(hist_lim), rownames(rep_lim)), identical(rownames(hist_lim), rownames(rep_lim)), TRUE)
for (column in c("logFC", "AveExpr", "t", "P.Value", "B")) {
  d <- max_abs_diff(hist_lim[[column]], rep_lim[[column]])
  add_check(paste0("limma_", column, "_max_abs_diff"), d < tol, format(d, scientific = TRUE), paste0("<", tol))
}
add_check("limma_change_labels", identical(hist_lim$change, rep_lim$change), sum(hist_lim$change != rep_lim$change), 0)
add_check("limma_no_adjusted_p_columns", !any(c("adj.P.Val", "FDR", "Bonferroni") %in% names(rep_lim)), paste(names(rep_lim), collapse = ","), "no adjusted-P columns")

hist_wil <- read.csv(file.path(ref_dir, "非参数秩和检验结果.csv"), row.names = 1, check.names = FALSE)
rep_wil <- read.csv(file.path(out_dir, "05_wilcoxon_all_genes.csv"), row.names = 1, check.names = FALSE)
add_check("wilcoxon_gene_order", identical(rownames(hist_wil), rownames(rep_wil)), identical(rownames(hist_wil), rownames(rep_wil)), TRUE)
for (column in c("logFC", "P.Value")) {
  d <- max_abs_diff(hist_wil[[column]], rep_wil[[column]])
  add_check(paste0("wilcoxon_", column, "_max_abs_diff"), d < tol, format(d, scientific = TRUE), paste0("<", tol))
}
add_check("wilcoxon_no_adjusted_p_columns", !any(c("adj.P.Val", "FDR", "Bonferroni") %in% names(rep_wil)), paste(names(rep_wil), collapse = ","), "no adjusted-P columns")

meta <- read.csv(file.path(project_dir, "inputs", "GSE62452_sample_metadata.csv"), check.names = FALSE)
add_check("unpaired_design_no_pair_block", !"pair_id" %in% names(meta), paste(names(meta), collapse = ","), "sample_id,source_sample_label,group")

hist_lim_selected <- read.csv(file.path(ref_dir, "limma_上下调基因.csv"), check.names = FALSE)
rep_lim_selected <- read.csv(file.path(out_dir, "03_limma_selected_up_down.csv"), check.names = FALSE)
add_check("limma_selected_gene_set", setequal(hist_lim_selected$gene_symbol, rep_lim_selected$gene_symbol), length(setdiff(union(hist_lim_selected$gene_symbol, rep_lim_selected$gene_symbol), intersect(hist_lim_selected$gene_symbol, rep_lim_selected$gene_symbol))), 0)

hist_wil_selected <- read.csv(file.path(ref_dir, "Wilco_Test_上下调基因.csv"), check.names = FALSE)
rep_wil_selected <- read.csv(file.path(out_dir, "07_wilcoxon_selected_up_down.csv"), check.names = FALSE)
add_check("wilcoxon_selected_gene_set", setequal(hist_wil_selected$gene_symbol, rep_wil_selected$gene_symbol), length(setdiff(union(hist_wil_selected$gene_symbol, rep_wil_selected$gene_symbol), intersect(hist_wil_selected$gene_symbol, rep_wil_selected$gene_symbol))), 0)

# WGCNA validation.
hist_rt <- read.delim(file.path(ref_dir, "rt_filter.xls"), row.names = 1, check.names = FALSE)
rep_rt <- read.delim(file.path(out_dir, "11_rt_filter_reproduced.xls"), row.names = 1, check.names = FALSE)
add_check("rt_filter_dimensions", identical(dim(hist_rt), dim(rep_rt)), paste(dim(rep_rt), collapse = "x"), paste(dim(hist_rt), collapse = "x"))
add_check("rt_filter_gene_order", identical(rownames(hist_rt), rownames(rep_rt)), identical(rownames(hist_rt), rownames(rep_rt)), TRUE)
add_check("rt_filter_sample_order", identical(colnames(hist_rt), colnames(rep_rt)), identical(colnames(hist_rt), colnames(rep_rt)), TRUE)
rt_diff <- max_abs_diff(as.matrix(hist_rt), as.matrix(rep_rt))
add_check("rt_filter_expression_max_abs_diff", rt_diff < tol, format(rt_diff, scientific = TRUE), paste0("<", tol))

hist_assign <- read.csv(file.path(ref_dir, "all_genes.csv"), check.names = FALSE)
rep_assign <- read.csv(file.path(out_dir, "15_all_genes_module_assignments.csv"), check.names = FALSE)
hist_color <- setNames(hist_assign$moduleColor, hist_assign$probes)
rep_color <- setNames(rep_assign$moduleColor, rep_assign$probes)
common <- intersect(names(hist_color), names(rep_color))
add_check("WGCNA_module_gene_coverage", length(common) == 6500L, length(common), 6500)
module_mismatch <- sum(hist_color[common] != rep_color[common])
add_check("WGCNA_module_color_assignments", module_mismatch == 0L, module_mismatch, 0)

hist_gsmm <- read.delim(file.path(ref_dir, "GS_MM.xls"), check.names = FALSE)
rep_gsmm <- read.delim(file.path(out_dir, "16_GS_MM_reproduced.xls"), check.names = FALSE)
hist_gsmm <- hist_gsmm[match(rep_gsmm$probes, hist_gsmm$probes), , drop = FALSE]
add_check("GS_MM_column_names", identical(names(hist_gsmm), names(rep_gsmm)), paste(names(rep_gsmm), collapse = ","), paste(names(hist_gsmm), collapse = ","))
numeric_cols <- intersect(names(hist_gsmm)[vapply(hist_gsmm, is.numeric, logical(1))], names(rep_gsmm)[vapply(rep_gsmm, is.numeric, logical(1))])
gsmm_diff <- max(vapply(numeric_cols, function(column) max_abs_diff(hist_gsmm[[column]], rep_gsmm[[column]]), numeric(1)))
add_check("GS_MM_numeric_max_abs_diff", gsmm_diff < tol, format(gsmm_diff, scientific = TRUE), paste0("<", tol))

selected_modules <- read.delim(file.path(out_dir, "17_tumor_positive_significant_modules.tsv"), check.names = FALSE)$module
add_check("tumor_positive_WGCNA_modules", setequal(selected_modules, c("blue", "brown", "green")), paste(sort(selected_modules), collapse = ","), "blue,brown,green")

# Three-way candidate validation and manuscript headline spot-checks.
hist_487 <- read.csv(file.path(ref_dir, "取交集基因名单.csv"), check.names = FALSE)$gene
rep_487 <- read.csv(file.path(out_dir, "21_reproduced_487_gene_list.csv"), check.names = FALSE)$gene
add_check("487_gene_count", length(rep_487) == 487L, length(rep_487), 487)
add_check("487_gene_set", setequal(hist_487, rep_487), length(setdiff(union(hist_487, rep_487), intersect(hist_487, rep_487))), 0)

itga11 <- read.delim(file.path(out_dir, "10_ITGA11_differential_statistics.tsv"), check.names = FALSE)
add_check("ITGA11_limma_logFC_claim", abs(itga11$limma_logFC - 1.177) < 0.001, format(itga11$limma_logFC, digits = 12), "1.177 (rounded)", "headline")
add_check("ITGA11_limma_raw_P_value", abs(itga11$limma_P_value - hist_lim["ITGA11", "P.Value"]) < tol, format(itga11$limma_P_value, scientific = TRUE, digits = 12), format(hist_lim["ITGA11", "P.Value"], scientific = TRUE, digits = 12), "headline")

checks <- do.call(rbind, checks)
write_tsv(checks, file.path(project_dir, "qa", "02_reproduction_validation.tsv"))

status_summary <- as.data.frame(table(checks$status), stringsAsFactors = FALSE)
names(status_summary) <- c("status", "count")
write_tsv(status_summary, file.path(project_dir, "qa", "03_validation_status_summary.tsv"))

record_session_info(project_dir)
if (any(checks$status == "FAIL" & checks$severity == "blocker")) {
  print(checks[checks$status == "FAIL", ])
  stop("One or more blocker-level reproduction checks failed.")
}
cat("All blocker-level reproduction checks passed.\n")
print(status_summary)
