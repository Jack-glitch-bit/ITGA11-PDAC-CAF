suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(CellChat)
  library(future)
})

plan(sequential)
options(future.globals.maxSize = 12000 * 1024^2)

v2_seed <- 20260729L
set.seed(v2_seed)

downsample_by_group_v2 <- function(
    metadata,
    group_col,
    cap_per_group = 500L,
    seed = v2_seed) {
  md <- as.data.table(metadata)
  stopifnot("cell_id" %in% names(md), group_col %in% names(md))
  set.seed(seed)
  selected <- md[
    ,
    .SD[sample.int(.N, min(.N, cap_per_group))],
    by = group_col
  ]
  selected$cell_id
}

expand_receptor_subunits <- function(receptor, complex_table) {
  receptor <- as.character(receptor)
  if (receptor %in% rownames(complex_table)) {
    z <- unlist(complex_table[receptor, , drop = FALSE], use.names = FALSE)
    z <- as.character(z[!is.na(z) & nzchar(z)])
    unique(z)
  } else {
    receptor
  }
}

classify_frozen_interaction <- function(
    ligand,
    receptor,
    complex_table) {
  subunits <- expand_receptor_subunits(receptor, complex_table)
  if (
    ligand %in% c("TGFB1", "TGFB2", "TGFB3") &&
      all(c("TGFBR1", "TGFBR2") %in% subunits)
  ) {
    return("primary_canonical_TGFB")
  }
  if ("ITGA11" %in% subunits) {
    return("direct_ITGA11_receptor_context")
  }
  "extended_frozen_candidate"
}

extract_target_lr_v2 <- function(
    cellchat,
    targets,
    cohort,
    sample_name,
    analysis) {
  prob <- cellchat@net$prob
  pval <- cellchat@net$pval
  stopifnot(identical(dim(prob), dim(pval)))
  source_names <- dimnames(prob)[[1]]
  target_names <- dimnames(prob)[[2]]
  lr_names <- dimnames(prob)[[3]]
  targets <- intersect(targets, target_names)
  stopifnot(length(targets) > 0)

  lr_meta <- as.data.table(cellchat@LR$LRsig, keep.rownames = "lr_row")
  if (!"interaction_name" %in% names(lr_meta)) {
    lr_meta[, interaction_name := lr_row]
  }
  keep_cols <- intersect(
    c("interaction_name", "ligand", "receptor", "pathway_name", "annotation"),
    names(lr_meta)
  )
  lr_meta <- lr_meta[
    match(lr_names, interaction_name),
    ..keep_cols
  ]
  stopifnot(identical(lr_meta$interaction_name, lr_names))

  out <- rbindlist(lapply(targets, function(target) {
    ti <- match(target, target_names)
    rbindlist(lapply(seq_along(source_names), function(si) {
      data.table(
        cohort = cohort,
        analysis = analysis,
        sample_name = sample_name,
        source = source_names[si],
        target = target,
        interaction_name = lr_names,
        prob = as.numeric(prob[si, ti, ]),
        pval = as.numeric(pval[si, ti, ])
      )
    }))
  }))
  out <- merge(
    out,
    lr_meta,
    by = "interaction_name",
    all.x = TRUE,
    sort = FALSE
  )
  out[, significant_p05 := is.finite(pval) & pval < 0.05 & prob > 0]
  out[, prob_percentile_within_target := {
    if (.N == 1L) 1 else frank(prob, ties.method = "average") / .N
  }, by = .(sample_name, target)]
  setcolorder(
    out,
    c(
      "cohort", "analysis", "sample_name", "source", "target",
      "interaction_name", "ligand", "receptor", "pathway_name",
      "annotation", "prob", "pval", "significant_p05",
      "prob_percentile_within_target"
    )
  )
  out
}

run_cellchat_patient_v2 <- function(
    expression,
    metadata,
    targets,
    cohort,
    sample_name,
    analysis,
    type = "triMean",
    trim = 0.10,
    population_size = FALSE,
    nboot = 100L,
    seed = v2_seed,
    lr_use = NULL,
    min_cells = 20L,
    database = CellChatDB.human) {
  md <- as.data.frame(metadata)
  stopifnot(
    identical(colnames(expression), rownames(md)),
    "celltype" %in% names(md),
    all(targets %in% md$celltype)
  )
  if (!"samples" %in% names(md)) {
    md$samples <- sample_name
  }
  group_counts <- table(md$celltype)
  stopifnot(all(group_counts >= min_cells))

  cc <- createCellChat(
    object = expression,
    meta = md,
    group.by = "celltype"
  )
  cc@DB <- database
  cc <- subsetData(cc)
  cc <- identifyOverExpressedGenes(cc, min.cells = min_cells)
  cc <- identifyOverExpressedInteractions(cc)

  if (!is.null(lr_use)) {
    lr_use <- cc@LR$LRsig[
      cc@LR$LRsig$interaction_name %in% lr_use,
      ,
      drop = FALSE
    ]
    stopifnot(nrow(lr_use) > 0, "annotation" %in% colnames(lr_use))
  }

  cc <- computeCommunProb(
    cc,
    type = type,
    trim = trim,
    LR.use = lr_use,
    raw.use = TRUE,
    population.size = population_size,
    distance.use = FALSE,
    nboot = nboot,
    seed.use = seed
  )
  cc <- filterCommunication(cc, min.cells = max(0L, min_cells - 1L))
  cc <- computeCommunProbPathway(cc)
  cc <- aggregateNet(cc)

  list(
    object = cc,
    lr = extract_target_lr_v2(
      cc,
      targets = targets,
      cohort = cohort,
      sample_name = sample_name,
      analysis = analysis
    ),
    group_counts = data.table(
      cohort = cohort,
      analysis = analysis,
      sample_name = sample_name,
      celltype = names(group_counts),
      cells_used = as.integer(group_counts)
    )
  )
}

exact_binom_ci <- function(k, n, conf.level = 0.95) {
  if (n <= 0) {
    return(c(NA_real_, NA_real_))
  }
  unname(binom.test(k, n, conf.level = conf.level)$conf.int)
}
