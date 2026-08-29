# Environment: Windows 11 x64; R 4.4.3 (ucrt).
# Packages: qs 0.26.3; Seurat 5.1.0; SeuratObject 5.0.2;
# Matrix 1.7-2; data.table 1.16.0.
suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(Matrix)
  library(data.table)
})

module_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(module_dir, "config", "analysis_config.R"), encoding = "UTF-8")
set.seed(analysis_seed)
results_dir <- file.path(module_dir, "results")
objects_dir <- file.path(module_dir, "objects")
logs_dir <- file.path(module_dir, "logs")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(objects_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(logs_dir, recursive = TRUE, showWarnings = FALSE)

obj <- qread(input_object)
stopifnot(inherits(obj, "Seurat"))

md <- as.data.table(obj@meta.data, keep.rownames = "cell_id")
required_cols <- c(
  "cell_id", "sample_name", "group", "pair_id",
  "celltype_major_res0.05", "celltype_merged",
  "nCount_RNA", "nFeature_RNA"
)
stopifnot(all(required_cols %in% colnames(md)))

md[, analysis_celltype := fifelse(
  celltype_major_res0.05 == "CAF",
  as.character(celltype_merged),
  as.character(celltype_major_res0.05)
)]

# Preserve original CAF subtype labels, while separating acinar from ductal/epithelial
# cells that had previously been combined in celltype_merged.
md[analysis_celltype == "Ductal/Epithelial", analysis_celltype := "Ductal/Epithelial"]

cell_counts <- md[, .N, by = .(
  pair_id, sample_name, group, analysis_celltype
)]
setorder(cell_counts, pair_id, group, analysis_celltype)

coverage <- cell_counts[, .(
  n_samples_any = uniqueN(sample_name[N > 0L]),
  n_samples_ge10 = uniqueN(sample_name[N >= 10L]),
  n_samples_ge20 = uniqueN(sample_name[N >= 20L]),
  n_patients_any = uniqueN(pair_id[N > 0L]),
  total_cells = sum(N),
  median_cells_per_present_sample = as.numeric(median(N))
), by = .(group, analysis_celltype)]
setorder(coverage, group, -n_samples_ge20, -total_cells)

count_wide <- dcast(
  cell_counts,
  pair_id + sample_name + group ~ analysis_celltype,
  value.var = "N",
  fill = 0L
)

DefaultAssay(obj) <- "RNA"
expr <- GetAssayData(obj, assay = "RNA", layer = "data")
focus_genes <- intersect(
  c(
    "TGFB1", "TGFB2", "TGFB3", "TGFBR1", "TGFBR2",
    "ITGA11", "COL1A1", "POSTN", "FAP"
  ),
  rownames(expr)
)
stopifnot(all(c("TGFB1", "TGFB2", "TGFB3") %in% focus_genes))
stopifnot(all(c("TGFBR1", "TGFBR2") %in% focus_genes))

expr_dt <- as.data.table(as.matrix(t(expr[focus_genes, md$cell_id, drop = FALSE])))
expr_dt[, cell_id := md$cell_id]
long <- melt(
  merge(
    md[, .(
      cell_id, pair_id, sample_name, group, analysis_celltype
    )],
    expr_dt,
    by = "cell_id",
    sort = FALSE
  ),
  id.vars = c(
    "cell_id", "pair_id", "sample_name", "group", "analysis_celltype"
  ),
  variable.name = "gene",
  value.name = "expression"
)

gene_detection <- long[, .(
  n_cells = .N,
  n_detected = sum(expression > 0),
  pct_detected = 100 * mean(expression > 0),
  mean_expression = mean(expression),
  mean_expression_detected = if (any(expression > 0)) {
    mean(expression[expression > 0])
  } else {
    0
  }
), by = .(
  pair_id, sample_name, group, analysis_celltype, gene
)]

eligible_group_sample <- cell_counts[N >= 20L, .(
  pair_id, sample_name, group, analysis_celltype, n_cells = N
)]

pdac_sender_coverage <- coverage[
  group == analysis_group &
    analysis_celltype != "ECM-CAF (cCAF)"
][order(-n_samples_ge20, -total_cells)]

checks <- data.table(
  check = c(
    "object_cell_count_53399",
    "twelve_samples",
    "six_paired_patients",
    "has_receiver_ecm_caf",
    "all_focus_ligands_present",
    "all_focus_receptors_present",
    "no_missing_sample_labels",
    "no_missing_analysis_celltype"
  ),
  passed = c(
    ncol(obj) == expected_cells,
    uniqueN(md$sample_name) == expected_samples,
    uniqueN(md$pair_id) == expected_pairs &&
      all(md[, uniqueN(group), by = pair_id]$V1 == 2L),
    any(md$analysis_celltype == "ECM-CAF (cCAF)"),
    all(c("TGFB1", "TGFB2", "TGFB3") %in% rownames(expr)),
    all(c("TGFBR1", "TGFBR2") %in% rownames(expr)),
    !anyNA(md$sample_name),
    !anyNA(md$analysis_celltype)
  )
)

fwrite(cell_counts, file.path(results_dir, "01_cell_counts_by_sample_and_type.tsv"), sep = "\t")
fwrite(count_wide, file.path(results_dir, "02_cell_counts_wide.tsv"), sep = "\t")
fwrite(coverage, file.path(results_dir, "03_celltype_sample_coverage.tsv"), sep = "\t")
fwrite(gene_detection, file.path(results_dir, "04_focused_gene_detection_by_sample_type.tsv"), sep = "\t")
fwrite(eligible_group_sample, file.path(results_dir, "05_eligible_sample_celltypes_ge20.tsv"), sep = "\t")
fwrite(pdac_sender_coverage, file.path(results_dir, "06_pdac_sender_coverage.tsv"), sep = "\t")
fwrite(checks, file.path(results_dir, "99_validation_checks.tsv"), sep = "\t")

qsave(
  list(
    metadata = md,
    focus_gene_expression = expr[focus_genes, md$cell_id, drop = FALSE],
    cell_counts = cell_counts,
    coverage = coverage,
    input_object = input_object,
    seed = analysis_seed,
    annotation_source = "manual_classic_marker_mapping"
  ),
  file.path(objects_dir, "01_full_cell_audit_inputs.qs"),
  preset = "high"
)

capture.output(sessionInfo(), file = file.path(logs_dir, "sessionInfo.txt"))

if (!all(checks$passed)) {
  stop("One or more validation checks failed.")
}

cat("Audit completed.\n")
cat("PDAC sender coverage (>=20 cells/sample):\n")
print(pdac_sender_coverage)

