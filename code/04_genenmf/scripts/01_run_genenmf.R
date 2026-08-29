#!/usr/bin/env Rscript

# Primary multi-sample GeneNMF discovery.
# Only ITGA11 is explicitly blocked from the discovery feature set.
# ITGB1 is handled as an ordinary gene and is never force-included or force-excluded.

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(RcppML)
  library(GeneNMF)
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
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(objects_dir, recursive = TRUE, showWarnings = FALSE)

set.seed(primary_seed)

message("[1/7] Loading frozen QS CAF object")
caf <- qs::qread(input_qs)
DefaultAssay(caf) <- "RNA"

required_meta <- c(sample_col, subtype_col, "nCount_RNA", "nFeature_RNA", "percent.mt")
if (!all(required_meta %in% colnames(caf[[]]))) {
  stop("Missing metadata columns: ", paste(setdiff(required_meta, colnames(caf[[]])), collapse = ", "))
}
if (!all(c(target_gene, background_gene) %in% rownames(caf))) {
  stop("Target/background genes missing from RNA assay")
}

ecm_cells <- rownames(caf[[]])[caf[[subtype_col]][, 1] == ecm_label]
if (length(ecm_cells) != 3918L) {
  warning("Expected 3918 ECM-CAF cells, observed ", length(ecm_cells))
}
ecm <- subset(caf, cells = ecm_cells)
rm(caf)
invisible(gc())

ecm$tissue_context <- ifelse(
  grepl(tumor_pattern, ecm[[sample_col]][, 1], ignore.case = TRUE),
  "Tumor", "Adjacent"
)

# Direct extraction from the Seurat RNA data layer.
rna_data <- GetAssayData(ecm, assay = "RNA", layer = "data")
ecm$ITGA11_log1p <- as.numeric(rna_data[target_gene, colnames(ecm)])
ecm$ITGB1_log1p <- as.numeric(rna_data[background_gene, colnames(ecm)])

input_qc <- as.data.table(ecm[[]], keep.rownames = "cell_id")[
  , .(
    n_cells = .N,
    median_nCount_RNA = as.numeric(median(nCount_RNA, na.rm = TRUE)),
    median_nFeature_RNA = as.numeric(median(nFeature_RNA, na.rm = TRUE)),
    median_percent_mt = as.numeric(median(percent.mt, na.rm = TRUE)),
    ITGA11_detected_fraction = mean(ITGA11_log1p > 0),
    ITGB1_detected_fraction = mean(ITGB1_log1p > 0)
  ),
  by = c(sample_col, "tissue_context")
]
fwrite(input_qc, file.path(results_dir, "01_input_ECM_CAF_sample_QC.tsv"), sep = "\t")

tumor_cells <- colnames(ecm)[ecm$tissue_context == "Tumor"]
tumor <- subset(ecm, cells = tumor_cells)
sample_values <- as.character(tumor[[sample_col]][, 1])
sample_counts <- sort(table(sample_values))
if (length(sample_counts) != 6L) warning("Expected six tumor samples, observed ", length(sample_counts))

sample_tbl <- data.table(
  sample_name = names(sample_counts),
  n_tumor_ECM_CAF = as.integer(sample_counts)
)
fwrite(sample_tbl, file.path(results_dir, "01_tumor_sample_cell_counts.tsv"), sep = "\t")

message("[2/7] Splitting tumor ECM-CAF by patient")
obj_list <- SplitObject(tumor, split.by = sample_col)
obj_list <- obj_list[sort(names(obj_list))]
if (any(vapply(obj_list, ncol, numeric(1)) <= min_cells_per_sample)) {
  stop("One or more tumor samples do not meet min_cells_per_sample")
}

message("[3/7] Selecting shared HVGs with ITGA11 as the only explicit blocklist gene")
hvg_objects <- lapply(obj_list, function(obj) {
  GeneNMF::findVariableFeatures_wfilters(
    obj,
    nfeatures = min(5L * nfeatures, nrow(obj)),
    genesBlockList = target_gene,
    min.exp = min_exp,
    max.exp = max_exp
  )
})
shared_hvg <- Seurat::SelectIntegrationFeatures(
  hvg_objects,
  nfeatures = nfeatures,
  verbose = FALSE
)

if (target_gene %in% shared_hvg) stop("ITGA11 leaked into the GeneNMF feature set")

hvg_tbl <- data.table(
  shared_hvg_rank = seq_along(shared_hvg),
  gene = shared_hvg
)
fwrite(hvg_tbl, file.path(results_dir, "02_shared_HVGs.tsv"), sep = "\t")

gene_policy <- data.table(
  gene = c(target_gene, background_gene),
  explicit_blocklist = c(TRUE, FALSE),
  present_in_RNA_assay = c(target_gene, background_gene) %in% rownames(tumor),
  selected_as_shared_HVG = c(target_gene, background_gene) %in% shared_hvg,
  policy = c(
    "Explicitly removed to prevent target leakage",
    "Ordinary gene: neither force-included nor force-excluded"
  )
)
fwrite(gene_policy, file.path(results_dir, "02_ITGA11_ITGB1_feature_policy.tsv"), sep = "\t")

run_multinmf <- function(seed_value, label) {
  message("  GeneNMF seed ", seed_value, " [", label, "]")
  set.seed(seed_value)
  fit <- GeneNMF::multiNMF(
    obj.list = obj_list,
    assay = "RNA",
    slot = "data",
    k = k_values,
    hvg = shared_hvg,
    nfeatures = nfeatures,
    L1 = L1,
    min.exp = min_exp,
    max.exp = max_exp,
    center = FALSE,
    scale = FALSE,
    min.cells.per.sample = min_cells_per_sample,
    hvg.blocklist = target_gene,
    seed = seed_value
  )
  qs::qsave(
    fit,
    file.path(objects_dir, paste0("01_geneNMF_programs_", label, ".qs")),
    preset = "high"
  )
  fit
}

message("[4/7] Running GeneNMF across patients and k=3:8")
fits <- list(primary = run_multinmf(primary_seed, "primary"))

model_manifest <- rbindlist(lapply(names(fits), function(run_label) {
  fit_list <- fits[[run_label]]
  rbindlist(lapply(names(fit_list), function(model_name) {
    model <- fit_list[[model_name]]
    data.table(
      run = run_label,
      seed = primary_seed,
      model = model_name,
      sample_name = sub("\\.k[0-9]+$", "", model_name),
      rank = as.integer(sub("^.*\\.k", "", model_name)),
      n_genes = nrow(model$w),
      n_cells = ncol(model$h),
      iterations = model$iter,
      tolerance = model$tol
    )
  }))
}))
fwrite(model_manifest, file.path(results_dir, "03_geneNMF_model_manifest.tsv"), sep = "\t")

get_mp <- function(nmf_fit, n_mp) {
  GeneNMF::getMetaPrograms(
    nmf.res = nmf_fit,
    nMP = n_mp,
    specificity.weight = specificity_weight,
    weight.explained = weight_explained,
    max.genes = max_genes,
    metric = similarity_metric,
    hclust.method = hclust_method,
    min.confidence = min_confidence,
    remove.empty = TRUE
  )
}

message("[5/7] Building the primary five meta-programs")
primary_mp <- get_mp(fits[["primary"]], primary_nMP)
metric_tbl <- as.data.table(primary_mp$metaprograms.metrics, keep.rownames = "metaprogram")
metric_tbl[, requested_nMP := primary_nMP]
setcolorder(metric_tbl, c("requested_nMP", "metaprogram"))
fwrite(metric_tbl, file.path(results_dir, "04_primary_metaprogram_metrics.tsv"), sep = "\t")

composition_tbl <- as.data.table(primary_mp$metaprograms.composition, keep.rownames = "metaprogram")
composition_tbl <- melt(
  composition_tbl,
  id.vars = "metaprogram",
  variable.name = "sample_name",
  value.name = "n_component_programs"
)
fwrite(composition_tbl, file.path(results_dir, "04_primary_metaprogram_composition.tsv"), sep = "\t")

mp_gene_tbl <- rbindlist(lapply(names(primary_mp$metaprograms.genes.weights), function(mp) {
  w <- primary_mp$metaprograms.genes.weights[[mp]]
  data.table(
    metaprogram = mp,
    gene = names(w),
    weight = as.numeric(w),
    rank = seq_along(w)
  )
}))
setorder(mp_gene_tbl, metaprogram, rank)
fwrite(mp_gene_tbl, file.path(results_dir, "05_primary_metaprogram_genes_weights.tsv"), sep = "\t")

message("[6/7] Saving frozen discovery object")
discovery_object <- list(
  input_qs = input_qs,
  ecm_cells = colnames(ecm),
  tumor_cells = colnames(tumor),
  sample_counts = sample_tbl,
  shared_hvg = shared_hvg,
  explicit_blocklist = target_gene,
  background_gene_policy = gene_policy[gene == background_gene],
  primary_seed = primary_seed,
  k_values = k_values,
  primary_nMP = primary_nMP,
  primary_metaprograms = primary_mp,
  parameters = list(
    nfeatures = nfeatures,
    min_exp = min_exp,
    max_exp = max_exp,
    L1 = L1,
    min_cells_per_sample = min_cells_per_sample,
    specificity_weight = specificity_weight,
    weight_explained = weight_explained,
    max_genes = max_genes,
    similarity_metric = similarity_metric,
    hclust_method = hclust_method,
    min_confidence = min_confidence
  )
)
qs::qsave(
  discovery_object,
  file.path(objects_dir, "03_frozen_geneNMF_discovery_object.qs"),
  preset = "high"
)

writeLines(
  capture.output(sessionInfo()),
  file.path(results_dir, "05_geneNMF_sessionInfo.txt"),
  useBytes = TRUE
)

message("[7/7] GeneNMF discovery completed")
message("ECM-CAF total: ", ncol(ecm))
message("Tumor ECM-CAF: ", ncol(tumor))
message("Shared HVGs: ", length(shared_hvg))
message("ITGA11 selected: ", target_gene %in% shared_hvg)
message("ITGB1 selected: ", background_gene %in% shared_hvg)
message("Primary meta-programs retained: ", length(primary_mp$metaprograms.genes))
