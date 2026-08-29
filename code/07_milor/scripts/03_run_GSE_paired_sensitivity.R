# Runtime/package versions and all frozen parameters are recorded in config/analysis_config.R.
options(stringsAsFactors = FALSE)
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
script_path <- normalizePath(sub("^--file=","",script_arg),winslash="/",mustWork=TRUE)
root <- dirname(dirname(script_path))
source(file.path(root,"config","analysis_config.R"),encoding="UTF-8")
source(file.path(root,"scripts","00_helpers.R"),encoding="UTF-8")

paths <- list(
  caf = gse_caf_path,
  hwm = hwm_signature_path,
  nmf = nmf_weights_path
)
stopifnot(all(file.exists(unlist(paths))))

hwm <- fread(paths$hwm)
nmf <- fread(paths$nmf)
signatures <- list(
  HWM4 = hwm[module == "HWM4" & rank <= 50, unique(gene_name)],
  MP2 = nmf[metaprogram == "MP2" & rank <= 50, unique(gene)]
)
signatures <- lapply(signatures, function(x) setdiff(x, "ITGA11"))

caf <- qs::qread(paths$caf)
full_md <- as.data.table(caf@meta.data, keep.rownames = "cell_id")
sample_counts <- full_md[, .(
  cells = .N,
  ECM_CAF_cells = sum(
    as.character(CAF_subtype_res0.2) == "ECM-CAF (cCAF)"
  )
), by = .(pair_id, sample_name, group)]
adj_counts <- sample_counts[group == "ADJ", .(
  pair_id,
  ADJ_cells = cells
)]
strict_pairs <- adj_counts[ADJ_cells >= 50, pair_id]
sample_counts[, strict_pair := pair_id %in% strict_pairs]
fwrite(
  sample_counts[order(pair_id, group)],
  file.path(root, "results", "10_GSE_pair_sample_counts.tsv"),
  sep = "\t"
)

prepare_gse_object <- function(pair_ids, tag) {
  cache <- file.path(root, "objects", paste0("GSE_", tag, "_preprocessed.qs"))
  if (file.exists(cache) && Sys.getenv("MILOR_FORCE_RECOMPUTE") != "1") {
    message("Loading cached GSE212966 object: ", tag)
    return(qs::qread(cache))
  }
  keep_md <- copy(full_md[pair_id %in% pair_ids])
  keep_md[, `:=`(
    group = factor(group, levels = c("ADJ", "PDAC")),
    condition = factor(group, levels = c("ADJ", "PDAC")),
    pair_id = factor(pair_id),
    matrix_state_flag = as.character(CAF_subtype_res0.2) ==
      "ECM-CAF (cCAF)",
    local_audit_label = NA_character_
  )]
  setorder(keep_md, pair_id, group, cell_id)
  counts <- LayerData(caf[["RNA"]], layer = "counts")[
    ,
    keep_md$cell_id,
    drop = FALSE
  ]
  metadata <- as.data.frame(keep_md)
  rownames(metadata) <- metadata$cell_id
  metadata <- metadata[colnames(counts), , drop = FALSE]
  pre <- preprocess_for_milo(
    counts = counts,
    metadata = metadata,
    signatures = signatures,
    batch_var = "sample_name",
    nfeatures = 3000,
    npcs = 30
  )
  qs::qsave(pre$object, cache, preset = "high")
  pre$object
}

run_gse_model <- function(obj, tag) {
  da_file <- file.path(root, "results", paste0("GSE_", tag, "_DA.tsv"))
  if (file.exists(da_file) && Sys.getenv("MILOR_FORCE_RECOMPUTE") != "1") {
    message("Loading cached GSE212966 DA result: ", tag)
    da <- fread(da_file)
  } else {
    message("Running GSE212966 paired MiloR model: ", tag)
    fit <- run_milo_model(
      obj = obj,
      design_formula = ~ pair_id + group,
      design_columns = c("sample_name", "pair_id", "group"),
      condition_col = "group",
      condition_reference = "ADJ",
      k = 30,
      d = 30,
      prop = 0.10
    )
    da <- annotate_milo_neighborhoods(fit$milo, fit$da)
    fwrite(da, da_file, sep = "\t")
    rm(fit)
    gc()
  }
  summary <- summarize_da(da, "GSE212966", tag)
  summary[, `:=`(
    pairs = uniqueN(obj$pair_id),
    samples = uniqueN(obj$sample_name),
    cells_ADJ = sum(obj$group == "ADJ"),
    cells_PDAC = sum(obj$group == "PDAC"),
    k = 30,
    d = 30,
    prop = 0.10
  )]
  relation <- score_da_feature_relation(da, "GSE212966", tag)
  relation[, BH_FDR := p.adjust(nominal_p, method = "BH")]
  list(da = da, summary = summary, relation = relation)
}

all_pairs <- sort(unique(full_md$pair_id))
obj_all <- prepare_gse_object(all_pairs, "all6_pairs")
res_all <- run_gse_model(obj_all, "all6_pairs")

obj_strict <- prepare_gse_object(strict_pairs, "strict4_pairs")
res_strict <- run_gse_model(obj_strict, "strict4_pairs")

gse_summary <- rbindlist(list(res_all$summary, res_strict$summary))
gse_relation <- rbindlist(list(res_all$relation, res_strict$relation))
fwrite(
  gse_summary,
  file.path(root, "results", "11_GSE_paired_DA_summary.tsv"),
  sep = "\t"
)
fwrite(
  gse_relation,
  file.path(root, "results", "12_GSE_paired_feature_relations.tsv"),
  sep = "\t"
)

plot_da <- rbindlist(list(
  copy(res_all$da)[, analysis := "All 6 pairs"],
  copy(res_strict$da)[, analysis := "Strict 4 pairs"]
))
plot_da[, `:=`(
  minus_log10_FDR = -log10(pmax(SpatialFDR, 1e-300)),
  DA_class = factor(
    DA_class_FDR10,
    levels = c("normal_enriched", "not_significant", "tumor_enriched")
  )
)]
p_da <- ggplot(
  plot_da,
  aes(x = logFC, y = minus_log10_FDR, color = DA_class)
) +
  geom_hline(
    yintercept = -log10(0.10),
    linetype = 2,
    color = "#555555"
  ) +
  geom_vline(xintercept = 0, color = "#555555") +
  geom_point(alpha = 0.75, size = 1.8) +
  facet_wrap(~ analysis, scales = "free") +
  scale_color_manual(values = c(
    normal_enriched = "#4C78A8",
    not_significant = "#BDBDBD",
    tumor_enriched = "#D95F4C"
  )) +
  labs(
    title = "GSE212966 paired MiloR sensitivity",
    subtitle = "Positive logFC denotes PDAC enrichment; model adjusts pair ID",
    x = "MiloR log fold change: PDAC vs adjacent",
    y = expression(-log[10]("Spatial FDR")),
    color = "DA class"
  ) +
  theme_bw(base_size = 10)
ggsave(
  file.path(root, "figures", "Figure_5_GSE_paired_DA_statistics.png"),
  p_da,
  width = 10,
  height = 5.8,
  dpi = 300
)
ggsave(
  file.path(root, "figures", "Figure_5_GSE_paired_DA_statistics.pdf"),
  p_da,
  width = 10,
  height = 5.8
)

checks <- data.table(
  check = c(
    "all_six_pairs_in_broad_model",
    "strict_pairs_are_1_2_4_5",
    "paired_design_has_both_tissues_each_pair",
    "two_models_generated_neighborhoods",
    "all_DA_statistics_complete",
    "SpatialFDR_in_unit_interval",
    "ITGA11_excluded_from_HVG",
    "figure_saved"
  ),
  passed = c(
    uniqueN(obj_all$pair_id) == 6,
    identical(
      sort(as.integer(as.character(strict_pairs))),
      c(1L, 2L, 4L, 5L)
    ),
    all(
      full_md[
        pair_id %in% all_pairs,
        uniqueN(group),
        by = pair_id
      ]$V1 == 2
    ),
    all(gse_summary$neighborhoods >= 20),
    all(is.finite(plot_da$logFC)) && all(is.finite(plot_da$SpatialFDR)),
    all(plot_da$SpatialFDR >= 0 & plot_da$SpatialFDR <= 1),
    !"ITGA11" %in% VariableFeatures(obj_all) &&
      !"ITGA11" %in% VariableFeatures(obj_strict),
    file.exists(file.path(
      root,
      "figures",
      "Figure_5_GSE_paired_DA_statistics.png"
    ))
  )
)
fwrite(
  checks,
  file.path(root, "results", "97_GSE_paired_validation_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_GSE_paired.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("GSE212966 paired sensitivity validation failed.")
}
message("GSE212966 paired MiloR sensitivity completed.")
