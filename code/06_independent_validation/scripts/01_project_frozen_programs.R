#!/usr/bin/env Rscript

# Environment and all frozen parameters are recorded in config/analysis_config.R.
options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(qs)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(UCell)
  library(RcppML)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 01_project_frozen_programs.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
source(file.path(module_root,"config","analysis_config.R"),encoding="UTF-8")
set.seed(projection_seed)

result_dir <- file.path(module_root, "results")
object_dir <- file.path(module_root, "objects")
log_dir <- file.path(module_root, "logs")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_con <- file(file.path(log_dir, "01_projection.log"), open = "wt", encoding = "UTF-8")
sink(log_con, type = "output")
sink(log_con, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

cat("Frozen projection started:", format(Sys.time()), "\n")
cat("Clean stromal object:", input_clean, "\n")
cat("Frozen discovery object:", input_frozen, "\n")

stopifnot(file.exists(input_clean), file.exists(input_frozen))
obj <- qread(input_clean)
frozen <- qread(input_frozen)

stopifnot("RNA" %in% Assays(obj))
stopifnot(all(c("counts", "data") %in% Layers(obj[["RNA"]])))
stopifnot(all(c("W", "UCell_features") %in% names(frozen)))

W_frozen <- as.matrix(frozen$W)
storage.mode(W_frozen) <- "double"
programs <- colnames(W_frozen)
stopifnot(identical(programs, paste0("MP", 1:5)))
stopifnot(!("ITGA11" %in% rownames(W_frozen)))
stopifnot(!any(vapply(frozen$UCell_features, function(x) "ITGA11" %in% x, logical(1))))

rna_data <- GetAssayData(obj, assay = "RNA", layer = "data")
rna_counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
stopifnot(identical(colnames(rna_data), colnames(rna_counts)))
stopifnot(identical(colnames(rna_data), colnames(obj)))

shared_w_genes <- intersect(rownames(W_frozen), rownames(rna_data))
missing_w_genes <- setdiff(rownames(W_frozen), rownames(rna_data))
W_shared_raw <- W_frozen[shared_w_genes, , drop = FALSE]
weight_retained <- colSums(W_shared_raw) / colSums(W_frozen)
W_shared_l1 <- sweep(W_shared_raw, 2, colSums(W_shared_raw), "/")

overlap_qc <- rbindlist(lapply(programs, function(mp) {
  sig <- unique(frozen$UCell_features[[mp]])
  shared_sig <- intersect(sig, rownames(rna_counts))
  data.table(
    program = mp,
    frozen_W_gene_n = nrow(W_frozen),
    shared_W_gene_n = length(shared_w_genes),
    missing_W_gene_n = length(missing_w_genes),
    frozen_weight_retained = unname(weight_retained[[mp]]),
    frozen_UCell_gene_n = length(sig),
    shared_UCell_gene_n = length(shared_sig),
    UCell_gene_fraction = length(shared_sig) / length(sig)
  )
}))
fwrite(overlap_qc, file.path(result_dir, "01_gene_overlap_QC.tsv"), sep = "\t")

missing_dt <- data.table(gene = missing_w_genes)
if (nrow(missing_dt) == 0L) missing_dt <- data.table(gene = character())
fwrite(missing_dt, file.path(result_dir, "01_missing_frozen_W_genes.tsv"), sep = "\t")

missing_ucell <- rbindlist(lapply(programs, function(mp) {
  z <- setdiff(unique(frozen$UCell_features[[mp]]), rownames(rna_counts))
  if (length(z) == 0L) return(data.table(program = character(), gene = character()))
  data.table(program = mp, gene = z)
}))
fwrite(missing_ucell, file.path(result_dir, "01_missing_frozen_UCell_genes.tsv"), sep = "\t")

w_qc <- data.table(
  program = programs,
  frozen_column_sum = colSums(W_frozen),
  shared_raw_column_sum = colSums(W_shared_raw),
  shared_l1_column_sum = colSums(W_shared_l1),
  weight_retained = unname(weight_retained)
)
fwrite(w_qc, file.path(result_dir, "01_W_normalization_QC.tsv"), sep = "\t")

cat("Projecting fixed W with RcppML::project on RNA data layer...\n")
A <- rna_data[shared_w_genes, , drop = FALSE]
H_l1 <- as.matrix(RcppML::project(A = A, w = W_shared_l1, nonneg = TRUE))
H_raw <- as.matrix(RcppML::project(A = A, w = W_shared_raw, nonneg = TRUE))
rownames(H_l1) <- programs
rownames(H_raw) <- programs
colnames(H_l1) <- colnames(obj)
colnames(H_raw) <- colnames(obj)

H_total <- colSums(H_l1)
H_fraction <- sweep(H_l1, 2, H_total, "/")
H_fraction[, !is.finite(H_total) | H_total <= 0] <- NA_real_

cat("Computing frozen UCell signatures on RNA counts layer...\n")
ucell_features_common <- lapply(programs, function(mp) {
  intersect(unique(frozen$UCell_features[[mp]]), rownames(rna_counts))
})
names(ucell_features_common) <- programs
U <- UCell::ScoreSignatures_UCell(
  matrix = rna_counts,
  features = ucell_features_common,
  maxRank = ucell_max_rank,
  chunk.size = ucell_chunk_size,
  ncores = ucell_ncores,
  force.gc = TRUE
)
U <- as.data.frame(U, check.names = FALSE)
stopifnot(nrow(U) == ncol(obj))
rownames(U) <- colnames(obj)
expected_ucell_names <- paste0(programs, "_UCell")
if (!all(expected_ucell_names %in% colnames(U))) {
  if (ncol(U) == length(programs)) {
    colnames(U) <- expected_ucell_names
  } else {
    stop("Unexpected UCell output columns: ", paste(colnames(U), collapse = ", "))
  }
}
U <- as.matrix(U[, expected_ucell_names, drop = FALSE])
colnames(U) <- programs

itga11_log1p <- if ("ITGA11" %in% rownames(rna_data)) {
  as.numeric(rna_data["ITGA11", ])
} else {
  stop("ITGA11 is absent from CRA001160 RNA data layer")
}
itga11_counts <- as.numeric(rna_counts["ITGA11", ])
itga11_detected <- itga11_counts > 0

for (i in seq_along(programs)) {
  mp <- programs[[i]]
  obj[[paste0(mp, "_UCell")]] <- U[, mp]
  obj[[paste0(mp, "_NMF_absolute")]] <- H_l1[mp, ]
  obj[[paste0(mp, "_NMF_fraction")]] <- H_fraction[mp, ]
  obj[[paste0(mp, "_NMF_absolute_rawW")]] <- H_raw[mp, ]
}
obj[["ITGA11_log1p"]] <- itga11_log1p
obj[["ITGA11_counts"]] <- itga11_counts
obj[["ITGA11_detected"]] <- itga11_detected

selected_meta <- c(
  "cell_id", "sample_name", "condition", "tissue_type",
  "published_celltype1", "published_celltype3", "primary_recluster",
  "local_audit_label", "analysis_compartment", "local_curation_status"
)
selected_meta <- intersect(selected_meta, colnames(obj@meta.data))
cell_dt <- as.data.table(obj@meta.data[, selected_meta, drop = FALSE], keep.rownames = "cell")
cell_dt[, ITGA11_log1p := itga11_log1p]
cell_dt[, ITGA11_counts := itga11_counts]
cell_dt[, ITGA11_detected := itga11_detected]
for (mp in programs) {
  cell_dt[, (paste0(mp, "_UCell")) := U[, mp]]
  cell_dt[, (paste0(mp, "_NMF_absolute")) := H_l1[mp, ]]
  cell_dt[, (paste0(mp, "_NMF_fraction")) := H_fraction[mp, ]]
  cell_dt[, (paste0(mp, "_NMF_absolute_rawW")) := H_raw[mp, ]]
}
fwrite(cell_dt, file.path(result_dir, "02_cell_program_scores.tsv.gz"), sep = "\t")

compartments <- list(
  clean_stroma = rep(TRUE, ncol(obj)),
  fibroblast_core = obj$analysis_compartment == "fibroblast_core",
  stellate_perivascular = obj$analysis_compartment == "stellate_perivascular"
)
score_concordance <- rbindlist(lapply(names(compartments), function(compartment) {
  keep <- compartments[[compartment]]
  rbindlist(lapply(programs, function(mp) {
    data.table(
      compartment = compartment,
      program = mp,
      n_cells = sum(keep, na.rm = TRUE),
      spearman_UCell_vs_NMF_absolute = suppressWarnings(cor(
        U[keep, mp], H_l1[mp, keep], method = "spearman", use = "pairwise.complete.obs"
      )),
      spearman_NMF_absolute_l1_vs_rawW = suppressWarnings(cor(
        H_l1[mp, keep], H_raw[mp, keep], method = "spearman", use = "pairwise.complete.obs"
      )),
      spearman_UCell_vs_fraction = suppressWarnings(cor(
        U[keep, mp], H_fraction[mp, keep], method = "spearman", use = "pairwise.complete.obs"
      ))
    )
  }))
}))
fwrite(score_concordance, file.path(result_dir, "02_score_concordance.tsv"), sep = "\t")

projection_qc <- data.table(
  check = c(
    "clean_stroma_cell_n",
    "fibroblast_core_cell_n",
    "unique_cell_ids",
    "all_UCell_finite",
    "all_NMF_absolute_finite_nonnegative",
    "fraction_column_sum_max_error",
    "ITGA11_excluded_from_W",
    "ITGA11_excluded_from_UCell",
    "minimum_weight_retained",
    "minimum_UCell_gene_fraction"
  ),
  value = c(
    ncol(obj),
    sum(obj$analysis_compartment == "fibroblast_core"),
    !anyDuplicated(colnames(obj)),
    all(is.finite(U)),
    all(is.finite(H_l1) & H_l1 >= -1e-12),
    max(abs(colSums(H_fraction, na.rm = TRUE) - 1)),
    !("ITGA11" %in% rownames(W_frozen)),
    !any(vapply(frozen$UCell_features, function(x) "ITGA11" %in% x, logical(1))),
    min(weight_retained),
    min(overlap_qc$UCell_gene_fraction)
  )
)
fwrite(projection_qc, file.path(result_dir, "02_projection_QC.tsv"), sep = "\t")

projection_object <- list(
  W_frozen = W_frozen,
  W_shared_raw = W_shared_raw,
  W_shared_l1 = W_shared_l1,
  frozen_weight_retained = weight_retained,
  frozen_UCell_features = frozen$UCell_features,
  shared_UCell_features = ucell_features_common,
  H_absolute = H_l1,
  H_absolute_rawW = H_raw,
  H_fraction = H_fraction,
  UCell = U,
  cell_metadata = cell_dt,
  projection_definition = list(
    discovery_basis = input_frozen,
    target_object = input_clean,
    UCell_layer = "RNA counts",
    NMF_layer = "RNA data (log-normalized)",
    W_missing_gene_rule = "Restrict to shared genes and L1-renormalize each MP column; preserve relative within-MP weights",
    primary_score = "UCell",
    weighted_confirmation = "RcppML fixed-basis NMF absolute coefficient",
    compositional_sensitivity = "NMF fraction",
    target_scoring_scope = "All 10,232 clean stromal cells scored once; fibroblast core frozen as primary analysis subset",
    timestamp = format(Sys.time(), tz = "Asia/Shanghai")
  )
)
qsave(
  projection_object,
  file.path(object_dir, "CRA001160_frozen_MP_projection_matrices.qs"),
  preset = "high"
)
qsave(
  obj,
  file.path(object_dir, "CRA001160_clean_stromal_with_frozen_MP_scores.qs"),
  preset = "high"
)

session <- capture.output(sessionInfo())
writeLines(session, file.path(log_dir, "sessionInfo_projection.txt"), useBytes = TRUE)

cat("Frozen projection completed:", format(Sys.time()), "\n")
cat("Cells scored:", ncol(obj), "\n")
cat("Fibroblast core:", sum(obj$analysis_compartment == "fibroblast_core"), "\n")
cat("Output object:", file.path(object_dir, "CRA001160_clean_stromal_with_frozen_MP_scores.qs"), "\n")
