# Runtime/package versions and all frozen parameters are recorded in config/analysis_config.R.
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
  library(Seurat)
  library(harmony)
  library(SingleCellExperiment)
  library(miloR)
  library(UCell)
  library(ggplot2)
  library(patchwork)
  library(BiocParallel)
})

set.seed(20260727)

preprocess_for_milo <- function(
    counts,
    metadata,
    signatures,
    batch_var = "sample_name",
    nfeatures = 3000,
    npcs = 30,
    seed = 20260727) {
  stopifnot(identical(colnames(counts), rownames(metadata)))
  obj <- CreateSeuratObject(
    counts = counts,
    meta.data = metadata,
    min.cells = 0,
    min.features = 0
  )
  obj <- NormalizeData(
    obj,
    normalization.method = "LogNormalize",
    scale.factor = 10000,
    verbose = FALSE
  )
  obj <- FindVariableFeatures(
    obj,
    selection.method = "vst",
    nfeatures = nfeatures,
    verbose = FALSE
  )
  hvgs <- setdiff(VariableFeatures(obj), "ITGA11")
  VariableFeatures(obj) <- hvgs
  obj <- ScaleData(obj, features = hvgs, verbose = FALSE)
  obj <- RunPCA(
    obj,
    features = hvgs,
    npcs = npcs,
    seed.use = seed,
    verbose = FALSE
  )
  obj <- RunHarmony(
    obj,
    group.by.vars = batch_var,
    reduction.use = "pca",
    dims.use = seq_len(npcs),
    assay.use = "RNA",
    plot_convergence = FALSE,
    verbose = FALSE
  )
  obj <- RunUMAP(
    obj,
    reduction = "harmony",
    dims = seq_len(npcs),
    n.neighbors = 30,
    min.dist = 0.3,
    metric = "cosine",
    seed.use = seed,
    verbose = FALSE
  )
  signatures <- lapply(signatures, function(x) {
    setdiff(intersect(unique(x), rownames(obj)), "ITGA11")
  })
  stopifnot(all(lengths(signatures) >= 10))
  obj <- AddModuleScore_UCell(
    obj,
    features = signatures,
    assay = "RNA",
    slot = "counts",
    ncores = 1,
    name = "_UCell"
  )
  rna_data <- LayerData(obj[["RNA"]], layer = "data")
  obj$ITGA11_log1p <- as.numeric(rna_data["ITGA11", colnames(obj)])
  obj$ITGA11_detected <- obj$ITGA11_log1p > 0
  list(
    object = obj,
    hvg = hvgs,
    signatures = signatures
  )
}

run_milo_model <- function(
    obj,
    design_formula,
    design_columns,
    condition_col,
    condition_reference,
    k = 30,
    d = 30,
    prop = 0.10,
    seed = 20260727) {
  set.seed(seed)
  sce <- as.SingleCellExperiment(obj)
  reducedDim(sce, "HARMONY") <- Embeddings(obj, "harmony")[, seq_len(d),
                                                           drop = FALSE]
  reducedDim(sce, "UMAP") <- Embeddings(obj, "umap")
  milo <- Milo(sce)
  milo <- buildGraph(
    milo,
    k = k,
    d = d,
    reduced.dim = "HARMONY",
    BPPARAM = SerialParam()
  )
  milo <- makeNhoods(
    milo,
    prop = prop,
    k = k,
    d = d,
    refined = TRUE,
    reduced_dims = "HARMONY"
  )
  milo <- countCells(
    milo,
    samples = "sample_name",
    meta.data = as.data.frame(colData(milo))
  )
  design <- unique(
    as.data.table(as.data.frame(colData(milo)))[, ..design_columns]
  )
  stopifnot(!anyDuplicated(design$sample_name))
  design[[condition_col]] <- relevel(
    factor(design[[condition_col]]),
    ref = condition_reference
  )
  design <- as.data.frame(design)
  rownames(design) <- design$sample_name
  design <- design[colnames(nhoodCounts(milo)), , drop = FALSE]
  stopifnot(identical(rownames(design), colnames(nhoodCounts(milo))))
  milo <- calcNhoodDistance(
    milo,
    d = d,
    reduced.dim = "HARMONY"
  )
  da <- testNhoods(
    milo,
    design = design_formula,
    design.df = design,
    fdr.weighting = "k-distance",
    robust = TRUE,
    reduced.dim = "HARMONY",
    norm.method = "TMM",
    BPPARAM = SerialParam()
  )
  if ("Nhood" %in% colnames(da)) {
    da <- as.data.table(da)
  } else {
    da <- as.data.table(da, keep.rownames = "Nhood")
  }
  da[, Nhood := as.integer(Nhood)]
  list(
    milo = milo,
    da = da,
    design = as.data.table(design, keep.rownames = "design_row")
  )
}

annotate_milo_neighborhoods <- function(milo, da) {
  nh <- nhoods(milo)
  md <- as.data.table(
    as.data.frame(colData(milo)),
    keep.rownames = "barcode"
  )
  if ("cell_id" %in% names(md)) {
    stopifnot(all(md$barcode == md$cell_id))
    md[, barcode := NULL]
  } else {
    setnames(md, "barcode", "cell_id")
  }
  stopifnot(nrow(nh) == nrow(md))
  nh_size <- Matrix::colSums(nh)
  weighted_mean <- function(x) {
    as.numeric(Matrix::crossprod(nh, as.numeric(x)) / nh_size)
  }
  detected_denom <- as.numeric(
    Matrix::crossprod(nh, as.numeric(md$ITGA11_detected))
  )
  positive_sum <- as.numeric(
    Matrix::crossprod(
      nh,
      ifelse(md$ITGA11_detected, md$ITGA11_log1p, 0)
    )
  )
  tumor_indicator <- as.numeric(md$condition %in% c("T", "PDAC"))
  tumor_denom <- as.numeric(Matrix::crossprod(nh, tumor_indicator))
  if ("matrix_state_flag" %in% names(md)) {
    matrix_indicator <- as.numeric(md$matrix_state_flag)
  } else {
    matrix_indicator <- as.numeric(
      !is.na(md$local_audit_label) &
        md$local_audit_label == "COL11A1-CTHRC1 matrix CAF"
    )
  }
  matrix_tumor_num <- as.numeric(
    Matrix::crossprod(nh, matrix_indicator * tumor_indicator)
  )
  ann <- data.table(
    Nhood = seq_len(ncol(nh)),
    nhood_size = as.integer(nh_size),
    HWM4_UCell_mean = weighted_mean(md$HWM4_UCell),
    MP2_UCell_mean = weighted_mean(md$MP2_UCell),
    ITGA11_detection_fraction = weighted_mean(md$ITGA11_detected),
    ITGA11_mean_log1p_all = weighted_mean(md$ITGA11_log1p),
    ITGA11_mean_log1p_detected = fifelse(
      detected_denom > 0,
      positive_sum / detected_denom,
      NA_real_
    ),
    tumor_cell_fraction = weighted_mean(tumor_indicator),
    matrix_CAF_fraction_among_tumor = fifelse(
      tumor_denom > 0,
      matrix_tumor_num / tumor_denom,
      NA_real_
    )
  )
  out <- merge(da, ann, by = "Nhood", all.x = TRUE, sort = FALSE)
  out[, DA_class_FDR10 := fcase(
    SpatialFDR < 0.10 & logFC > 0, "tumor_enriched",
    SpatialFDR < 0.10 & logFC < 0, "normal_enriched",
    default = "not_significant"
  )]
  out[, DA_class_FDR05 := fcase(
    SpatialFDR < 0.05 & logFC > 0, "tumor_enriched",
    SpatialFDR < 0.05 & logFC < 0, "normal_enriched",
    default = "not_significant"
  )]
  out
}

summarize_da <- function(da_annotated, cohort, analysis) {
  data.table(
    cohort = cohort,
    analysis = analysis,
    neighborhoods = nrow(da_annotated),
    tumor_enriched_FDR10 = sum(
      da_annotated$DA_class_FDR10 == "tumor_enriched"
    ),
    normal_enriched_FDR10 = sum(
      da_annotated$DA_class_FDR10 == "normal_enriched"
    ),
    tumor_enriched_FDR05 = sum(
      da_annotated$DA_class_FDR05 == "tumor_enriched"
    ),
    normal_enriched_FDR05 = sum(
      da_annotated$DA_class_FDR05 == "normal_enriched"
    ),
    median_logFC = median(da_annotated$logFC, na.rm = TRUE),
    min_SpatialFDR = min(da_annotated$SpatialFDR, na.rm = TRUE)
  )
}

score_da_feature_relation <- function(da_annotated, cohort, analysis) {
  features <- c(
    "HWM4_UCell_mean",
    "MP2_UCell_mean",
    "ITGA11_detection_fraction",
    "ITGA11_mean_log1p_all",
    "ITGA11_mean_log1p_detected",
    "matrix_CAF_fraction_among_tumor"
  )
  rbindlist(lapply(features, function(feature) {
    ok <- is.finite(da_annotated$logFC) &
      is.finite(da_annotated[[feature]])
    test <- if (sum(ok) >= 5) {
      suppressWarnings(cor.test(
        da_annotated$logFC[ok],
        da_annotated[[feature]][ok],
        method = "spearman",
        exact = FALSE
      ))
    } else {
      NULL
    }
    data.table(
      cohort = cohort,
      analysis = analysis,
      feature = feature,
      neighborhoods = sum(ok),
      spearman_rho = if (is.null(test)) NA_real_ else unname(test$estimate),
      nominal_p = if (is.null(test)) NA_real_ else test$p.value
    )
  }))
}
