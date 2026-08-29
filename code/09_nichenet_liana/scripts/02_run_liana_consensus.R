# Environment: Windows 11 x64; R 4.4.3 (ucrt).
# Packages: qs 0.26.3; Seurat 5.1.0; SeuratObject 5.0.2;
# SingleCellExperiment 1.26.0; liana 0.1.14; data.table 1.16.0.
suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(SingleCellExperiment)
  library(liana)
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
md <- as.data.table(obj@meta.data, keep.rownames = "cell_id")
md[, analysis_celltype := fifelse(
  celltype_major_res0.05 == "CAF",
  as.character(celltype_merged),
  as.character(celltype_major_res0.05)
)]

cell_counts <- md[, .N, by = .(sample_name, group, analysis_celltype)]
eligible_types <- cell_counts[
  group == analysis_group & N >= min_cells_per_sample_type,
  .(n_samples_ge20 = uniqueN(sample_name)),
  by = analysis_celltype
][n_samples_ge20 == required_pdac_samples, analysis_celltype]
stopifnot(receiver_type %in% eligible_types)

label_map <- data.table(
  analysis_celltype = eligible_types,
  liana_celltype = make.names(eligible_types, unique = TRUE)
)
fwrite(label_map, file.path(results_dir, "07_liana_celltype_label_map.tsv"), sep = "\t")

keep_cells <- md[
  group == analysis_group & analysis_celltype %in% eligible_types,
  cell_id
]
obj <- subset(obj, cells = keep_cells)
obj$analysis_celltype <- md[match(colnames(obj), cell_id), analysis_celltype]
obj$liana_celltype <- label_map[
  match(obj$analysis_celltype, analysis_celltype),
  liana_celltype
]
obj$sample_name <- factor(
  obj$sample_name,
  levels = sort(unique(as.character(obj$sample_name)))
)

DefaultAssay(obj) <- "RNA"
sce <- as.SingleCellExperiment(obj, assay = "RNA")

methods_used <- liana_methods
cache_path <- file.path(objects_dir, "02_liana_four_method_consensus_by_sample.qs")
if (file.exists(cache_path) && Sys.getenv("LIGAND_FORCE_RECOMPUTE") != "1") {
  cached <- qread(cache_path)
  liana_by_sample <- cached$results
} else {
  liana_by_sample <- liana_bysample(
    sce = sce,
    idents_col = "liana_celltype",
    sample_col = "sample_name",
    method = methods_used,
    resource = liana_resource,
    min_cells = min_cells_per_sample_type,
    expr_prop = liana_expr_prop,
    return_all = liana_return_all,
    aggregate_how = liana_aggregate_how,
    verbose = TRUE,
    inplace = FALSE
  )

  qsave(
    list(
      results = liana_by_sample,
      methods = methods_used,
      resource = liana_resource,
      min_cells = min_cells_per_sample_type,
      expr_prop = liana_expr_prop,
      seed = analysis_seed,
      eligible_types = eligible_types,
      label_map = label_map
    ),
    cache_path,
    preset = "high"
  )
}

result_dt <- rbindlist(
  lapply(names(liana_by_sample), function(sample_id) {
    x <- as.data.table(liana_by_sample[[sample_id]])
    x[, sample_name := sample_id]
    x
  }),
  use.names = TRUE,
  fill = TRUE
)
if ("ligand.complex" %in% colnames(result_dt)) {
  setnames(result_dt, "ligand.complex", "ligand_complex")
}
if ("receptor.complex" %in% colnames(result_dt)) {
  setnames(result_dt, "receptor.complex", "receptor_complex")
}

receiver_label <- label_map[
  analysis_celltype == receiver_type,
  liana_celltype
]
stopifnot(length(receiver_label) == 1L)

receiver_dt <- result_dt[target == receiver_label]
stopifnot(nrow(receiver_dt) > 0L)

receiver_dt <- merge(
  receiver_dt,
  label_map[, .(
    source = liana_celltype,
    source_celltype = analysis_celltype
  )],
  by = "source",
  all.x = TRUE
)

fwrite(
  result_dt,
  file.path(results_dir, "08_liana_all_interactions_by_sample.tsv.gz"),
  sep = "\t"
)
fwrite(
  receiver_dt,
  file.path(results_dir, "09_liana_to_ecm_caf_by_sample.tsv.gz"),
  sep = "\t"
)

id_cols <- intersect(
  c(
    "source", "source_celltype", "target",
    "ligand_complex", "receptor_complex"
  ),
  colnames(receiver_dt)
)
score_cols <- intersect(
  c("magnitude_rank", "specificity_rank"),
  colnames(receiver_dt)
)
stopifnot(length(score_cols) == 2L)

receiver_summary <- receiver_dt[, .(
  n_samples_present = uniqueN(sample_name),
  median_magnitude_rank = median(magnitude_rank, na.rm = TRUE),
  max_magnitude_rank = max(magnitude_rank, na.rm = TRUE),
  n_samples_magnitude_rank_lt_0_05 = sum(magnitude_rank < 0.05, na.rm = TRUE),
  median_specificity_rank = median(specificity_rank, na.rm = TRUE),
  n_samples_specificity_rank_lt_0_05 = sum(specificity_rank < 0.05, na.rm = TRUE)
), by = id_cols]
setorder(
  receiver_summary,
  -n_samples_present,
  median_magnitude_rank,
  median_specificity_rank
)

is_focus_receptor <- vapply(
  receiver_summary$receptor_complex,
  function(x) any(vapply(
    focus_receptors,
    function(r) grepl(r, x, fixed = TRUE),
    logical(1)
  )),
  logical(1)
)
focused_summary <- receiver_summary[
  ligand_complex %in% focus_ligands & is_focus_receptor
]
setorder(
  focused_summary,
  ligand_complex,
  median_magnitude_rank,
  -n_samples_present
)

fwrite(
  receiver_summary,
  file.path(results_dir, "10_liana_to_ecm_caf_patient_consensus.tsv"),
  sep = "\t"
)
fwrite(
  focused_summary,
  file.path(results_dir, "11_liana_focused_tgfb_to_ecm_caf.tsv"),
  sep = "\t"
)

checks <- data.table(
  check = c(
    "six_pdac_samples",
    "receiver_present_all_samples",
    "four_methods_used",
    "all_result_scores_finite",
    "receiver_results_nonempty",
    "focused_results_nonempty"
  ),
  passed = c(
    length(liana_by_sample) == required_pdac_samples,
    all(vapply(
      liana_by_sample,
      function(x) receiver_label %in% x$target,
      logical(1)
    )),
    identical(methods_used, liana_methods),
    all(is.finite(receiver_dt$magnitude_rank)) &&
      all(is.finite(receiver_dt$specificity_rank)),
    nrow(receiver_dt) > 0L,
    nrow(focused_summary) > 0L
  )
)
fwrite(checks, file.path(results_dir, "99_liana_validation_checks.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(logs_dir, "sessionInfo_liana.txt"))

if (!all(checks$passed)) {
  stop("One or more LIANA validation checks failed.")
}

cat("LIANA completed.\n")
cat("Eligible cell types:", length(eligible_types), "\n")
cat("Receiver interactions:", nrow(receiver_dt), "\n")
cat("Focused interactions:", nrow(focused_summary), "\n")
print(focused_summary)
