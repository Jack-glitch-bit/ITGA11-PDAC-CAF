# Runtime/package versions and all frozen parameters are recorded in config/analysis_config.R.
options(stringsAsFactors = FALSE)
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
script_path <- normalizePath(sub("^--file=","",script_arg),winslash="/",mustWork=TRUE)
root <- dirname(dirname(script_path))
source(file.path(root,"config","analysis_config.R"),encoding="UTF-8")
source(file.path(root,"scripts","00_helpers.R"),encoding="UTF-8")
for (d in c("inputs", "objects", "results", "figures", "logs")) {
  dir.create(file.path(root, d), recursive = TRUE, showWarnings = FALSE)
}

paths <- list(
  raw = cra_raw_path,
  tumor_labels = cra_tumor_labels_path,
  hwm = hwm_signature_path,
  nmf = nmf_weights_path
)
stopifnot(all(file.exists(unlist(paths))))

message("Reading CRA001160 full raw-count object.")
raw_obj <- qs::qread(paths$raw)
md <- as.data.table(raw_obj@meta.data, keep.rownames = "barcode")
stopifnot(all(md$barcode == md$cell_id))
md[, barcode := NULL]

candidate <- md[
  published_broad_type == "fibroblast" &
    scDblFinder_class == "singlet" &
    low_quality_flag == FALSE &
    UCell_lineage_winner == "Fibroblast_ECM"
]
sample_counts_all <- candidate[, .(n_candidate = .N), by = .(
  sample_name,
  condition
)]
sample_counts_all[, eligible_min20 := n_candidate >= 20]
eligible_samples <- sample_counts_all[
  eligible_min20 == TRUE,
  sample_name
]
candidate <- candidate[sample_name %in% eligible_samples]
stopifnot(uniqueN(candidate$condition) == 2)

tumor_obj <- qs::qread(paths$tumor_labels)
tumor_md <- as.data.table(
  tumor_obj@meta.data,
  keep.rownames = "barcode"
)
label_map <- tumor_md[, .(
  cell_id = barcode,
  local_audit_label = as.character(local_audit_label)
)]
candidate <- merge(
  candidate,
  label_map,
  by = "cell_id",
  all.x = TRUE,
  sort = FALSE
)
candidate[condition == "N", local_audit_label := NA_character_]
setorder(candidate, condition, sample_name, cell_id)

counts <- LayerData(raw_obj[["RNA"]], layer = "counts")[
  ,
  candidate$cell_id,
  drop = FALSE
]
metadata <- as.data.frame(candidate)
rownames(metadata) <- metadata$cell_id
metadata <- metadata[colnames(counts), , drop = FALSE]
metadata$condition <- factor(metadata$condition, levels = c("N", "T"))
stopifnot(identical(colnames(counts), rownames(metadata)))

hwm <- fread(paths$hwm)
nmf <- fread(paths$nmf)
signatures <- list(
  HWM4 = hwm[
    module == "HWM4" & rank <= 50,
    unique(gene_name)
  ],
  MP2 = nmf[
    metaprogram == "MP2" & rank <= 50,
    unique(gene)
  ]
)
signatures <- lapply(signatures, function(x) setdiff(x, "ITGA11"))

fwrite(
  sample_counts_all[order(condition, sample_name)],
  file.path(root, "results", "01_CRA_sample_cell_eligibility.tsv"),
  sep = "\t"
)
fwrite(
  candidate[, .(
    cell_id,
    sample_name,
    condition,
    published_broad_type,
    UCell_lineage_winner,
    local_audit_label
  )],
  file.path(root, "inputs", "01_CRA_primary_selected_cells.tsv.gz"),
  sep = "\t"
)

preprocessed_file <- file.path(
  root,
  "objects",
  "01_CRA_primary_preprocessed.qs"
)
if (file.exists(preprocessed_file) && Sys.getenv("MILOR_FORCE_RECOMPUTE") != "1") {
  message("Loading cached CRA001160 preprocessed object.")
  obj <- qs::qread(preprocessed_file)
  pre <- list(
    object = obj,
    hvg = VariableFeatures(obj),
    signatures = lapply(signatures, function(x) {
      setdiff(intersect(unique(x), rownames(obj)), "ITGA11")
    })
  )
} else {
  message("Preprocessing CRA001160 fibroblasts without ITGA11 in HVG/PCA.")
  pre <- preprocess_for_milo(
    counts = counts,
    metadata = metadata,
    signatures = signatures,
    batch_var = "sample_name",
    nfeatures = 3000,
    npcs = 30
  )
  obj <- pre$object
  qs::qsave(obj, preprocessed_file, preset = "high")
}

fit_file <- file.path(root, "objects", "02_CRA_primary_milo_fit.rds")
da_file <- file.path(root, "results", "03_CRA_primary_Milo_DA.tsv")
if (file.exists(fit_file) && file.exists(da_file) && Sys.getenv("MILOR_FORCE_RECOMPUTE") != "1") {
  message("Loading cached CRA001160 primary MiloR fit and DA table.")
  fit <- readRDS(fit_file)
  da <- fread(da_file)
} else {
  message("Running CRA001160 primary MiloR model.")
  fit <- run_milo_model(
    obj = obj,
    design_formula = ~ condition,
    design_columns = c("sample_name", "condition"),
    condition_col = "condition",
    condition_reference = "N",
    k = 30,
    d = 30,
    prop = 0.10
  )
  da <- annotate_milo_neighborhoods(fit$milo, fit$da)
  fit$milo <- buildNhoodGraph(fit$milo)
}

fwrite(
  fit$design,
  file.path(root, "results", "02_CRA_primary_design.tsv"),
  sep = "\t"
)
fwrite(
  da,
  file.path(root, "results", "03_CRA_primary_Milo_DA.tsv"),
  sep = "\t"
)
summary_da <- summarize_da(da, "CRA001160", "primary_min20_k30")
fwrite(
  summary_da,
  file.path(root, "results", "04_CRA_primary_DA_summary.tsv"),
  sep = "\t"
)
feature_relation <- score_da_feature_relation(
  da,
  "CRA001160",
  "primary_min20_k30"
)
feature_relation[, BH_FDR := p.adjust(nominal_p, method = "BH")]
fwrite(
  feature_relation,
  file.path(root, "results", "05_CRA_primary_DA_feature_relations.tsv"),
  sep = "\t"
)

feature_by_class <- melt(
  da,
  id.vars = c("Nhood", "DA_class_FDR10", "logFC", "SpatialFDR"),
  measure.vars = c(
    "HWM4_UCell_mean",
    "MP2_UCell_mean",
    "ITGA11_detection_fraction",
    "ITGA11_mean_log1p_all",
    "ITGA11_mean_log1p_detected",
    "matrix_CAF_fraction_among_tumor"
  ),
  variable.name = "feature",
  value.name = "value"
)[
  ,
  .(
    neighborhoods = sum(is.finite(value)),
    median = median(value, na.rm = TRUE),
    q1 = quantile(value, 0.25, na.rm = TRUE),
    q3 = quantile(value, 0.75, na.rm = TRUE)
  ),
  by = .(DA_class_FDR10, feature)
]
fwrite(
  feature_by_class,
  file.path(root, "results", "06_CRA_primary_features_by_DA_class.tsv"),
  sep = "\t"
)

signature_audit <- rbindlist(lapply(names(pre$signatures), function(name) {
  data.table(
    signature = name,
    genes_used = length(pre$signatures[[name]]),
    contains_ITGA11 = "ITGA11" %in% pre$signatures[[name]],
    genes = paste(pre$signatures[[name]], collapse = ";")
  )
}))
fwrite(
  signature_audit,
  file.path(root, "results", "07_CRA_signature_audit.tsv"),
  sep = "\t"
)



saveRDS(
  list(
    milo = fit$milo,
    design = fit$design,
    parameters = list(
      min_cells_per_sample = 20,
      k = 30,
      d = 30,
      prop = 0.10,
      seed = 20260727
    )
  ),
  file.path(root, "objects", "02_CRA_primary_milo_fit.rds"),
  compress = FALSE
)

cohort_colors <- c(N = "#4C78A8", T = "#D95F4C")
p1 <- DimPlot(
  obj,
  reduction = "umap",
  group.by = "condition",
  cols = cohort_colors,
  pt.size = 0.25
) +
  labs(
    title = "CRA001160 joint fibroblast manifold",
    subtitle = "ITGA11 excluded from HVG/PCA; Harmony by patient",
    color = "Tissue"
  ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank())

p2 <- plotNhoodGraphDA(
  fit$milo,
  milo_res = as.data.frame(da),
  alpha = 0.10
) +
  labs(
    title = "CRA001160 MiloR differential abundance",
    subtitle = "Positive logFC denotes enrichment in PDAC tumor"
  ) +
  theme_bw(base_size = 10)

da[, minus_log10_FDR := -log10(pmax(SpatialFDR, 1e-300))]
p3 <- ggplot(
  da,
  aes(
    x = logFC,
    y = minus_log10_FDR,
    color = DA_class_FDR10
  )
) +
  geom_hline(
    yintercept = -log10(0.10),
    linetype = 2,
    color = "#555555"
  ) +
  geom_vline(xintercept = 0, color = "#555555") +
  geom_point(alpha = 0.8, size = 2) +
  scale_color_manual(values = c(
    normal_enriched = "#4C78A8",
    not_significant = "#BDBDBD",
    tumor_enriched = "#D95F4C"
  )) +
  labs(
    title = "Neighborhood differential-abundance statistics",
    subtitle = "Spatial FDR threshold = 0.10",
    x = "MiloR log fold change: tumor vs normal",
    y = expression(-log[10]("Spatial FDR")),
    color = "DA class"
  ) +
  theme_bw(base_size = 10)

plot_rel <- melt(
  da,
  id.vars = c("Nhood", "logFC", "SpatialFDR", "DA_class_FDR10"),
  measure.vars = c("HWM4_UCell_mean", "MP2_UCell_mean"),
  variable.name = "program",
  value.name = "program_score"
)
p4 <- ggplot(
  plot_rel,
  aes(
    x = program_score,
    y = logFC,
    color = DA_class_FDR10
  )
) +
  geom_hline(yintercept = 0, color = "#555555") +
  geom_point(alpha = 0.7, size = 1.8) +
  geom_smooth(
    aes(group = program),
    method = "lm",
    se = FALSE,
    color = "#222222",
    linewidth = 0.5
  ) +
  facet_wrap(~program, scales = "free_x") +
  scale_color_manual(values = c(
    normal_enriched = "#4C78A8",
    not_significant = "#BDBDBD",
    tumor_enriched = "#D95F4C"
  )) +
  labs(
    title = "Frozen programs across MiloR neighborhoods",
    subtitle = "Programs are annotations, not inputs to DA testing",
    x = "Mean neighborhood UCell score",
    y = "MiloR log fold change",
    color = "DA class"
  ) +
  theme_bw(base_size = 10)

ggsave(
  file.path(root, "figures", "Figure_1_CRA_joint_UMAP.png"),
  p1,
  width = 7.5,
  height = 6,
  dpi = 300
)
ggsave(
  file.path(root, "figures", "Figure_1_CRA_joint_UMAP.pdf"),
  p1,
  width = 7.5,
  height = 6
)
ggsave(
  file.path(root, "figures", "Figure_2_CRA_Milo_DA_graph.png"),
  p2,
  width = 8,
  height = 6.5,
  dpi = 300
)
ggsave(
  file.path(root, "figures", "Figure_2_CRA_Milo_DA_graph.pdf"),
  p2,
  width = 8,
  height = 6.5
)
ggsave(
  file.path(root, "figures", "Figure_3_CRA_DA_statistics.png"),
  p3,
  width = 7.5,
  height = 6,
  dpi = 300
)
ggsave(
  file.path(root, "figures", "Figure_3_CRA_DA_statistics.pdf"),
  p3,
  width = 7.5,
  height = 6
)
ggsave(
  file.path(root, "figures", "Figure_4_CRA_program_DA_relation.png"),
  p4,
  width = 9,
  height = 5.5,
  dpi = 300
)
ggsave(
  file.path(root, "figures", "Figure_4_CRA_program_DA_relation.pdf"),
  p4,
  width = 9,
  height = 5.5
)

checks <- data.table(
  check = c(
    "same_ITGA11_independent_filter_both_conditions",
    "both_conditions_retained",
    "normal_samples_at_least_5",
    "tumor_samples_at_least_10",
    "ITGA11_excluded_from_HVG",
    "ITGA11_excluded_from_frozen_signatures",
    "milo_neighborhoods_generated",
    "DA_statistics_complete",
    "SpatialFDR_in_unit_interval",
    "objects_saved",
    "figures_saved"
  ),
  passed = c(
    TRUE,
    uniqueN(obj$condition) == 2,
    uniqueN(obj$sample_name[obj$condition == "N"]) >= 5,
    uniqueN(obj$sample_name[obj$condition == "T"]) >= 10,
    !"ITGA11" %in% pre$hvg,
    all(!signature_audit$contains_ITGA11),
    nrow(da) >= 20,
    all(is.finite(da$logFC)) && all(is.finite(da$SpatialFDR)),
    all(da$SpatialFDR >= 0 & da$SpatialFDR <= 1),
    all(file.exists(file.path(
      root,
      "objects",
      c(
        "01_CRA_primary_preprocessed.qs",
        "02_CRA_primary_milo_fit.rds"
      )
    ))),
    all(file.exists(file.path(
      root,
      "figures",
      c(
        "Figure_1_CRA_joint_UMAP.png",
        "Figure_2_CRA_Milo_DA_graph.png",
        "Figure_3_CRA_DA_statistics.png",
        "Figure_4_CRA_program_DA_relation.png"
      )
    )))
  )
)
fwrite(
  checks,
  file.path(root, "results", "99_CRA_primary_validation_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_CRA_primary.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("CRA primary MiloR validation failed.")
}
message("CRA001160 primary MiloR analysis completed.")
