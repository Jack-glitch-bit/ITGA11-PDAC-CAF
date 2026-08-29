# Environment: Windows 11 x64; R 4.4.3 (ucrt).
# Packages: qs 0.26.3; Seurat 5.1.0; SeuratObject 5.0.2;
# Matrix 1.7-2; data.table 1.16.0; nichenetr 2.2.1.1.
suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(nichenetr)
})

module_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(module_dir, "config", "analysis_config.R"), encoding = "UTF-8")
set.seed(analysis_seed)
results_dir <- file.path(module_dir, "results")
objects_dir <- file.path(module_dir, "objects")
logs_dir <- file.path(module_dir, "logs")

obj <- qread(input_object)
upstream_obj <- qread(upstream_object_path)
ligand_target_matrix <- readRDS(ligand_target_path)
lr_network <- as.data.table(readRDS(lr_network_path))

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

keep_cells <- md[
  group == analysis_group & analysis_celltype %in% eligible_types,
  cell_id
]
obj <- subset(obj, cells = keep_cells)
DefaultAssay(obj) <- "RNA"
expr <- GetAssayData(obj, assay = "RNA", layer = "data")
md <- md[match(colnames(expr), cell_id)]
stopifnot(identical(md$cell_id, colnames(expr)))

sample_detection <- function(celltype_name) {
  samples <- sort(unique(md$sample_name[md$analysis_celltype == celltype_name]))
  rbindlist(lapply(samples, function(sample_id) {
    cells <- md[
      sample_name == sample_id & analysis_celltype == celltype_name,
      cell_id
    ]
    data.table(
      sample_name = sample_id,
      analysis_celltype = celltype_name,
      gene = rownames(expr),
      pct_detected = 100 * Matrix::rowMeans(expr[, cells, drop = FALSE] > 0)
    )
  }))
}

detection_dt <- rbindlist(lapply(eligible_types, sample_detection))
fwrite(
  detection_dt,
  file.path(results_dir, "12_all_gene_detection_eligible_types_by_sample.tsv.gz"),
  sep = "\t"
)

expression_consistency <- detection_dt[, .(
  n_samples = uniqueN(sample_name),
  n_samples_pct_ge_10 = sum(pct_detected >= 100 * expression_detection_fraction),
  median_pct_detected = median(pct_detected),
  min_pct_detected = min(pct_detected),
  max_pct_detected = max(pct_detected)
), by = .(analysis_celltype, gene)]
fwrite(
  expression_consistency,
  file.path(results_dir, "13_gene_expression_consistency_by_celltype.tsv.gz"),
  sep = "\t"
)

receiver_expressed <- expression_consistency[
  analysis_celltype == receiver_type &
    n_samples_pct_ge_10 >= expression_required_patients,
  gene
]
sender_expressed <- expression_consistency[
  analysis_celltype %in% eligible_types &
    n_samples_pct_ge_10 >= expression_required_patients,
  unique(gene)
]

lr_network <- unique(lr_network[, .(from, to)])
potential_ligands <- lr_network[
  to %in% receiver_expressed & from %in% sender_expressed,
  unique(from)
]
potential_ligands <- intersect(
  potential_ligands,
  colnames(ligand_target_matrix)
)

background <- intersect(
  receiver_expressed,
  rownames(ligand_target_matrix)
)
hwm4 <- intersect(
  upstream_obj$signatures$HWM4,
  background
)
mp2 <- intersect(
  upstream_obj$signatures$MP2,
  background
)
stopifnot(!"ITGA11" %in% hwm4)
stopifnot(!"ITGA11" %in% mp2)
stopifnot(length(hwm4) >= 20L)
stopifnot(length(mp2) >= 20L)

run_activity <- function(geneset, outcome) {
  res <- as.data.table(predict_ligand_activities(
    geneset = geneset,
    background_expressed_genes = background,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands
  ))
  res[, outcome := outcome]
  setorder(res, -pearson)
  res[, pearson_rank := frank(-pearson, ties.method = "min")]
  res[, pearson_percentile := pearson_rank / .N]
  res[]
}

nichenet_results <- rbindlist(list(
  run_activity(hwm4, "HWM4"),
  run_activity(mp2, "MP2")
), use.names = TRUE, fill = TRUE)
fwrite(
  nichenet_results,
  file.path(results_dir, "14_nichenet_ligand_activity_hwm4_mp2.tsv"),
  sep = "\t"
)

focus_nichenet <- nichenet_results[test_ligand %in% focus_ligands]
setorder(focus_nichenet, outcome, pearson_rank)
fwrite(
  focus_nichenet,
  file.path(results_dir, "15_nichenet_focused_tgfb.tsv"),
  sep = "\t"
)

focus_source_expression <- expression_consistency[
  gene %in% focus_ligands & analysis_celltype %in% eligible_types
]
setorder(
  focus_source_expression,
  gene,
  -n_samples_pct_ge_10,
  -median_pct_detected
)
fwrite(
  focus_source_expression,
  file.path(results_dir, "16_focused_ligand_source_expression.tsv"),
  sep = "\t"
)

focus_receiver_receptors <- expression_consistency[
  analysis_celltype == receiver_type & gene %in% extended_receptors
]
setorder(focus_receiver_receptors, -n_samples_pct_ge_10, -median_pct_detected)
fwrite(
  focus_receiver_receptors,
  file.path(results_dir, "17_focused_receptor_expression_in_ecm_caf.tsv"),
  sep = "\t"
)

qsave(
  list(
    results = nichenet_results,
    focus_results = focus_nichenet,
    background = background,
    target_sets = list(HWM4 = hwm4, MP2 = mp2),
    potential_ligands = potential_ligands,
    expression_consistency = expression_consistency,
    ligand_target_path = ligand_target_path,
    lr_network_path = lr_network_path,
    seed = analysis_seed
  ),
  file.path(objects_dir, "03_nichenet_program_anchoring.qs"),
  preset = "high"
)

checks <- data.table(
  check = c(
    "six_eligible_pdac_samples",
    "receiver_background_nonempty",
    "hwm4_target_set_ge20",
    "mp2_target_set_ge20",
    "itga11_excluded_from_targets",
    "potential_ligands_nonempty",
    "focused_ligands_returned",
    "all_activity_scores_finite"
  ),
  passed = c(
    uniqueN(md$sample_name) == required_pdac_samples,
    length(background) > 1000L,
    length(hwm4) >= 20L,
    length(mp2) >= 20L,
    !"ITGA11" %in% c(hwm4, mp2),
    length(potential_ligands) > 20L,
    nrow(focus_nichenet) > 0L,
    all(is.finite(nichenet_results$pearson))
  )
)
fwrite(checks, file.path(results_dir, "99_nichenet_validation_checks.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(logs_dir, "sessionInfo_nichenet.txt"))

if (!all(checks$passed)) {
  stop("One or more NicheNet validation checks failed.")
}

cat("NicheNet program anchoring completed.\n")
cat("Background genes:", length(background), "\n")
cat("HWM4 genes:", length(hwm4), "\n")
cat("MP2 genes:", length(mp2), "\n")
cat("Potential ligands:", length(potential_ligands), "\n")
print(focus_nichenet)
