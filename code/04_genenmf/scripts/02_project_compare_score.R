#!/usr/bin/env Rscript

# Project the frozen GeneNMF meta-programs to all original res0.2 ECM-CAF cells.
# Outputs:
#   1) raw non-negative NMF projection coefficients (primary absolute activity);
#   2) row-normalized NMF fractions (reported secondary score);
#   3) UCell scores (primary non-compositional rank-based projection).

suppressPackageStartupMessages({
  library(Seurat)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(RcppML)
  library(UCell)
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

message("[1/8] Loading frozen object and original annotated CAF object")
disc <- qs::qread(file.path(objects_dir, "03_frozen_geneNMF_discovery_object.qs"))
primary_mp <- disc$primary_metaprograms

caf <- qs::qread(input_qs)
DefaultAssay(caf) <- "RNA"
ecm_cells <- rownames(caf[[]])[caf[[subtype_col]][, 1] == ecm_label]
ecm <- subset(caf, cells = ecm_cells)
rm(caf)
invisible(gc())

ecm$tissue_context <- ifelse(
  grepl(tumor_pattern, ecm[[sample_col]][, 1], ignore.case = TRUE),
  "Tumor", "Adjacent"
)

rna_data <- GetAssayData(ecm, assay = "RNA", layer = "data")
rna_counts <- GetAssayData(ecm, assay = "RNA", layer = "counts")
ecm$ITGA11_log1p <- as.numeric(rna_data[target_gene, colnames(ecm)])
ecm$ITGB1_log1p <- as.numeric(rna_data[background_gene, colnames(ecm)])

if (!identical(sort(colnames(ecm)[ecm$tissue_context == "Tumor"]), sort(disc$tumor_cells))) {
  stop("Tumor ECM-CAF cells do not match the frozen discovery set")
}

message("[2/8] Constructing the frozen consensus W matrix")
mp_weights <- primary_mp$metaprograms.genes.weights
mp_genes <- primary_mp$metaprograms.genes
mp_names <- names(mp_weights)
weight_genes <- unique(unlist(lapply(mp_weights, names), use.names = FALSE))
weight_genes <- intersect(weight_genes, rownames(rna_data))

W <- matrix(
  0,
  nrow = length(weight_genes),
  ncol = length(mp_names),
  dimnames = list(weight_genes, mp_names)
)
for (mp in mp_names) {
  w <- mp_weights[[mp]]
  keep <- intersect(names(w), weight_genes)
  W[keep, mp] <- as.numeric(w[keep])
}

weight_qc <- data.table(
  metaprogram = colnames(W),
  n_genes_nonzero = colSums(W > 0),
  weight_sum = colSums(W),
  l2_norm = sqrt(colSums(W^2))
)
fwrite(weight_qc, file.path(results_dir, "06_primary_W_matrix_QC.tsv"), sep = "\t")

message("[3/8] Computing raw NMF projection coefficients")
A <- as(rna_data[rownames(W), colnames(ecm), drop = FALSE], "dgCMatrix")
H_absolute <- RcppML::project(A = A, w = W, nonneg = TRUE)
rownames(H_absolute) <- colnames(W)
colnames(H_absolute) <- colnames(ecm)
if (!all(is.finite(H_absolute)) || any(H_absolute < 0)) {
  stop("Invalid values in raw NMF projections")
}

message("[4/8] Computing compositional NMF fractions")
H_column_sums <- colSums(H_absolute)
H_fraction <- sweep(H_absolute, 2, H_column_sums, "/")
if (!all(is.finite(H_fraction))) stop("Invalid values in NMF fractions")

message("[5/8] Computing UCell scores from the RNA counts layer")
ucell_features <- lapply(mp_names, function(mp) {
  intersect(unique(as.character(mp_genes[[mp]])), rownames(rna_counts))
})
names(ucell_features) <- mp_names
U <- UCell::ScoreSignatures_UCell(
  matrix = rna_counts,
  features = ucell_features,
  maxRank = ucell_max_rank,
  name = "_UCell",
  ncores = ucell_ncores
)
U <- as.data.frame(U, check.names = FALSE)
expected_ucell <- paste0(mp_names, "_UCell")
if (!all(expected_ucell %in% colnames(U))) {
  stop("Unexpected UCell output columns: ", paste(colnames(U), collapse = ", "))
}
U <- as.matrix(U[colnames(ecm), expected_ucell, drop = FALSE])
colnames(U) <- mp_names
if (!all(is.finite(U))) stop("Invalid values in UCell scores")

message("[6/8] Saving cell-level scores and score concordance")
cell_scores <- as.data.table(ecm[[]], keep.rownames = "cell_id")[
  , c("cell_id", sample_col, subtype_col, "tissue_context", "ITGA11_log1p", "ITGB1_log1p"),
  with = FALSE
]
for (mp in mp_names) {
  cell_scores[[paste0(mp, "_NMF_absolute")]] <- as.numeric(H_absolute[mp, cell_scores$cell_id])
  cell_scores[[paste0(mp, "_NMF_fraction")]] <- as.numeric(H_fraction[mp, cell_scores$cell_id])
  cell_scores[[paste0(mp, "_UCell")]] <- as.numeric(U[cell_scores$cell_id, mp])
}
fwrite(
  cell_scores,
  file.path(results_dir, "07_ECM_CAF_cell_program_scores.tsv.gz"),
  sep = "\t",
  compress = "gzip"
)

qs::qsave(
  list(
    W = W,
    H_absolute = H_absolute,
    H_fraction = H_fraction,
    UCell = U,
    cell_metadata = cell_scores[
      , c("cell_id", sample_col, subtype_col, "tissue_context", "ITGA11_log1p", "ITGB1_log1p"),
      with = FALSE
    ],
    UCell_features = ucell_features,
    projection_definition = list(
      absolute = "RcppML::project on GeneNMF consensus W and Seurat RNA data layer",
      fraction = "absolute coefficient divided by the sum of all five coefficients in the same cell",
      UCell = "UCell rank-based signature score from the RNA counts layer"
    )
  ),
  file.path(objects_dir, "04_ECM_CAF_program_projection_scores.qs"),
  preset = "high"
)

pairwise_score_concordance <- rbindlist(lapply(mp_names, function(mp) {
  x <- data.table(
    absolute = as.numeric(H_absolute[mp, ]),
    fraction = as.numeric(H_fraction[mp, ]),
    UCell = as.numeric(U[, mp])
  )
  pairs <- list(
    c("absolute", "UCell"),
    c("fraction", "UCell"),
    c("absolute", "fraction")
  )
  rbindlist(lapply(pairs, function(pair) {
    data.table(
      metaprogram = mp,
      score_1 = pair[1],
      score_2 = pair[2],
      spearman_rho_all_ECM_CAF = cor(x[[pair[1]]], x[[pair[2]]], method = "spearman"),
      spearman_rho_tumor_ECM_CAF = cor(
        x[[pair[1]]][ecm$tissue_context == "Tumor"],
        x[[pair[2]]][ecm$tissue_context == "Tumor"],
        method = "spearman"
      )
    )
  }))
}))
fwrite(pairwise_score_concordance, file.path(results_dir, "08_score_type_concordance.tsv"), sep = "\t")

message("[7/7] Quantifying continuous ITGA11-program associations and final QC")
tumor_scores <- cell_scores[tissue_context == "Tumor"]
association_tbl <- rbindlist(lapply(mp_names, function(mp) {
  rbindlist(lapply(
    c("NMF_absolute", "NMF_fraction", "UCell"),
    function(score_type) {
      score_col <- paste0(mp, "_", score_type)
      tumor_scores[
        ,
        {
          test <- suppressWarnings(cor.test(
            ITGA11_log1p,
            get(score_col),
            method = "spearman",
            exact = FALSE
          ))
          .(
            n_cells = .N,
            ITGA11_detected_fraction = mean(ITGA11_log1p > 0),
            spearman_rho = unname(test$estimate),
            p_value = test$p.value
          )
        },
        by = sample_col
      ][
        ,
        `:=`(
          metaprogram = mp,
          score_type = score_type
        )
      ][
        ,
        c(
          "metaprogram", "score_type", sample_col, "n_cells",
          "ITGA11_detected_fraction", "spearman_rho", "p_value"
        ),
        with = FALSE
      ]
    }
  ))
}))
association_tbl[, p_BH_within_score_type := p.adjust(p_value, method = "BH"), by = score_type]
fwrite(
  association_tbl,
  file.path(results_dir, "11_ITGA11_program_patient_associations.tsv"),
  sep = "\t"
)

association_summary <- association_tbl[
  ,
  .(
    n_patients = .N,
    median_spearman_rho = median(spearman_rho, na.rm = TRUE),
    min_spearman_rho = min(spearman_rho, na.rm = TRUE),
    max_spearman_rho = max(spearman_rho, na.rm = TRUE),
    n_positive = sum(spearman_rho > 0, na.rm = TRUE),
    n_negative = sum(spearman_rho < 0, na.rm = TRUE)
  ),
  by = .(metaprogram, score_type)
]
fwrite(
  association_summary,
  file.path(results_dir, "11_ITGA11_program_patient_association_summary.tsv"),
  sep = "\t"
)

qc_tbl <- data.table(
  check = c(
    "input_object_is_exact_requested_QS",
    "original_res0.2_ECM_CAF_count",
    "tumor_ECM_CAF_count",
    "six_tumor_samples",
    "ITGA11_explicitly_blocked",
    "ITGA11_absent_from_shared_HVG",
    "ITGB1_not_explicitly_blocked",
    "ITGB1_handled_by_ordinary_HVG_rule",
    "all_absolute_scores_finite_nonnegative",
    "all_UCell_scores_finite",
    "NMF_fraction_sums_to_one",
    "RNA_data_direct_ITGA11_extraction"
  ),
  observed = c(
    normalizePath(input_qs, winslash = "/", mustWork = TRUE),
    as.character(ncol(ecm)),
    as.character(sum(ecm$tissue_context == "Tumor")),
    as.character(uniqueN(ecm[[sample_col]][ecm$tissue_context == "Tumor", 1])),
    as.character(identical(disc$explicit_blocklist, target_gene)),
    as.character(!target_gene %in% disc$shared_hvg),
    as.character(!background_gene %in% disc$explicit_blocklist),
    paste0("selected_as_HVG=", background_gene %in% disc$shared_hvg),
    as.character(all(is.finite(H_absolute)) && all(H_absolute >= 0)),
    as.character(all(is.finite(U))),
    format(max(abs(colSums(H_fraction) - 1)), scientific = TRUE),
    "TRUE: Seurat RNA data layer"
  ),
  pass = c(
    identical(normalizePath(input_qs, winslash = "/", mustWork = TRUE), normalizePath(disc$input_qs, winslash = "/", mustWork = TRUE)),
    ncol(ecm) == 3918L,
    sum(ecm$tissue_context == "Tumor") == 3616L,
    uniqueN(ecm[[sample_col]][ecm$tissue_context == "Tumor", 1]) == 6L,
    identical(disc$explicit_blocklist, target_gene),
    !target_gene %in% disc$shared_hvg,
    !background_gene %in% disc$explicit_blocklist,
    TRUE,
    all(is.finite(H_absolute)) && all(H_absolute >= 0),
    all(is.finite(U)),
    max(abs(colSums(H_fraction) - 1)) < 1e-10,
    TRUE
  )
)
fwrite(qc_tbl, file.path(results_dir, "12_projection_and_policy_QC.tsv"), sep = "\t")
if (any(!qc_tbl$pass)) stop("One or more final QC checks failed")

writeLines(
  capture.output(sessionInfo()),
  file.path(results_dir, "12_projection_sessionInfo.txt"),
  useBytes = TRUE
)

message("Primary projection, association analysis, and QC completed.")
