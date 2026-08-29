# Runtime/package versions and all frozen parameters are recorded in config/analysis_config.R.
options(stringsAsFactors = FALSE)
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
script_path <- normalizePath(sub("^--file=","",script_arg),winslash="/",mustWork=TRUE)
root <- dirname(dirname(script_path))
source(file.path(root,"config","analysis_config.R"),encoding="UTF-8")
source(file.path(root,"scripts","00_helpers.R"),encoding="UTF-8")

primary_summary <- fread(file.path(
  root,
  "results",
  "04_CRA_primary_DA_summary.tsv"
))
primary_cells <- fread(file.path(
  root,
  "inputs",
  "01_CRA_primary_selected_cells.tsv.gz"
))
primary_summary[, `:=`(
  min_cells_per_sample = 20,
  cap_per_sample = NA_real_,
  k = 30,
  d = 30,
  prop = 0.10,
  samples_normal = uniqueN(primary_cells$sample_name[
    primary_cells$condition == "N"
  ]),
  samples_tumor = uniqueN(primary_cells$sample_name[
    primary_cells$condition == "T"
  ]),
  cells_normal = sum(primary_cells$condition == "N"),
  cells_tumor = sum(primary_cells$condition == "T")
)]
cra_sensitivity <- fread(file.path(
  root,
  "results",
  "08_CRA_sensitivity_DA_summary.tsv"
))
gse_summary <- fread(file.path(
  root,
  "results",
  "11_GSE_paired_DA_summary.tsv"
))

all_summary <- rbindlist(
  list(primary_summary, cra_sensitivity, gse_summary),
  fill = TRUE,
  use.names = TRUE
)
all_summary[, `:=`(
  tumor_enriched_pct_FDR10 = 100 * tumor_enriched_FDR10 / neighborhoods,
  normal_enriched_pct_FDR10 = 100 * normal_enriched_FDR10 / neighborhoods,
  not_significant_FDR10 = neighborhoods -
    tumor_enriched_FDR10 -
    normal_enriched_FDR10,
  not_significant_pct_FDR10 = 100 * (
    neighborhoods -
      tumor_enriched_FDR10 -
      normal_enriched_FDR10
  ) / neighborhoods
)]
all_summary[, display_label := fcase(
  cohort == "CRA001160" & analysis == "primary_min20_k30",
  "CRA primary",
  cohort == "CRA001160",
  paste0("CRA ", analysis),
  cohort == "GSE212966" & analysis == "all6_pairs",
  "GSE 6 paired patients",
  cohort == "GSE212966" & analysis == "strict4_pairs",
  "GSE strict 4 pairs"
)]
fwrite(
  all_summary,
  file.path(root, "results", "13_all_models_DA_summary.tsv"),
  sep = "\t"
)

primary_relation <- fread(file.path(
  root,
  "results",
  "05_CRA_primary_DA_feature_relations.tsv"
))
cra_relation <- fread(file.path(
  root,
  "results",
  "09_CRA_sensitivity_feature_relations.tsv"
))
gse_relation <- fread(file.path(
  root,
  "results",
  "12_GSE_paired_feature_relations.tsv"
))
all_relation <- rbindlist(
  list(primary_relation, cra_relation, gse_relation),
  fill = TRUE,
  use.names = TRUE
)
all_relation[, inference_note :=
  "Descriptive Spearman correlation across overlapping neighborhoods; do not treat P values as independent patient-level inference."]
fwrite(
  all_relation,
  file.path(root, "results", "14_all_models_feature_relations.tsv"),
  sep = "\t"
)

da_sources <- data.table(
  cohort = c(
    rep("CRA001160", 6),
    rep("GSE212966", 2)
  ),
  analysis = c(
    "primary_min20_k30",
    "k20_prop10_min20",
    "k50_prop10_min20",
    "k30_prop05_min20",
    "k30_prop10_min20_cap300",
    "k30_prop10_min10",
    "all6_pairs",
    "strict4_pairs"
  ),
  file = c(
    "03_CRA_primary_Milo_DA.tsv",
    "CRA_sensitivity_k20_prop10_min20_DA.tsv",
    "CRA_sensitivity_k50_prop10_min20_DA.tsv",
    "CRA_sensitivity_k30_prop05_min20_DA.tsv",
    "CRA_sensitivity_k30_prop10_min20_cap300_DA.tsv",
    "CRA_sensitivity_k30_prop10_min10_DA.tsv",
    "GSE_all6_pairs_DA.tsv",
    "GSE_strict4_pairs_DA.tsv"
  )
)
features <- c(
  "HWM4_UCell_mean",
  "MP2_UCell_mean",
  "ITGA11_detection_fraction",
  "ITGA11_mean_log1p_all",
  "ITGA11_mean_log1p_detected",
  "matrix_CAF_fraction_among_tumor"
)
feature_class_summary <- rbindlist(lapply(seq_len(nrow(da_sources)), function(i) {
  x <- fread(file.path(root, "results", da_sources$file[i]))
  long <- melt(
    x,
    id.vars = "DA_class_FDR10",
    measure.vars = features,
    variable.name = "feature",
    value.name = "value"
  )
  long[
    is.finite(value),
    .(
      neighborhoods = .N,
      median = median(value),
      q1 = quantile(value, 0.25),
      q3 = quantile(value, 0.75)
    ),
    by = .(DA_class_FDR10, feature)
  ][, `:=`(
    cohort = da_sources$cohort[i],
    analysis = da_sources$analysis[i]
  )]
}))
setcolorder(
  feature_class_summary,
  c(
    "cohort",
    "analysis",
    "DA_class_FDR10",
    "feature",
    "neighborhoods",
    "median",
    "q1",
    "q3"
  )
)
fwrite(
  feature_class_summary,
  file.path(root, "results", "15_feature_medians_by_DA_class.tsv"),
  sep = "\t"
)

key_features <- c(
  "HWM4_UCell_mean",
  "MP2_UCell_mean",
  "ITGA11_detection_fraction",
  "ITGA11_mean_log1p_detected"
)
robustness <- all_relation[
  feature %in% key_features,
  .(
    models = .N,
    positive_models = sum(spearman_rho > 0),
    negative_models = sum(spearman_rho < 0),
    median_rho = median(spearman_rho),
    min_rho = min(spearman_rho),
    max_rho = max(spearman_rho)
  ),
  by = feature
]
robustness[, interpretation := fcase(
  feature == "HWM4_UCell_mean",
  "Stable positive localization of the frozen HWM4 matrix network.",
  feature == "MP2_UCell_mean",
  "Stable positive localization of frozen MP2, weaker than HWM4.",
  feature == "ITGA11_detection_fraction",
  "Stable positive localization of ITGA11-expressing-cell prevalence.",
  feature == "ITGA11_mean_log1p_detected",
  "Not cross-cohort stable: near zero in CRA but positive in GSE."
)]
fwrite(
  robustness,
  file.path(root, "results", "16_key_robustness_summary.tsv"),
  sep = "\t"
)

plot_summary <- melt(
  all_summary,
  id.vars = c("display_label", "cohort", "analysis"),
  measure.vars = c(
    "tumor_enriched_pct_FDR10",
    "not_significant_pct_FDR10",
    "normal_enriched_pct_FDR10"
  ),
  variable.name = "DA_class",
  value.name = "percent"
)
plot_summary[, DA_class := factor(
  DA_class,
  levels = c(
    "normal_enriched_pct_FDR10",
    "not_significant_pct_FDR10",
    "tumor_enriched_pct_FDR10"
  ),
  labels = c(
    "Normal/adjacent enriched",
    "Not significant",
    "Tumor enriched"
  )
)]
plot_summary[, display_label := factor(
  display_label,
  levels = rev(all_summary$display_label)
)]
p_a <- ggplot(
  plot_summary,
  aes(x = display_label, y = percent, fill = DA_class)
) +
  geom_col(width = 0.75) +
  coord_flip() +
  scale_fill_manual(values = c(
    "Normal/adjacent enriched" = "#4C78A8",
    "Not significant" = "#BDBDBD",
    "Tumor enriched" = "#D95F4C"
  )) +
  labs(
    title = "Differential-abundance calls across MiloR models",
    x = NULL,
    y = "Neighborhoods (%)",
    fill = "Spatial FDR < 0.10"
  ) +
  theme_bw(base_size = 9) +
  theme(panel.grid.major.y = element_blank())

relation_plot <- copy(all_relation[feature %in% key_features])
relation_plot[, feature_label := factor(
  feature,
  levels = key_features,
  labels = c(
    "HWM4",
    "MP2",
    "ITGA11 detection",
    "ITGA11 dose among detected"
  )
)]
relation_plot <- merge(
  relation_plot,
  all_summary[, .(cohort, analysis, display_label)],
  by = c("cohort", "analysis"),
  all.x = TRUE
)
relation_plot[, display_label := factor(
  display_label,
  levels = all_summary$display_label
)]
p_b <- ggplot(
  relation_plot,
  aes(x = display_label, y = spearman_rho, color = cohort)
) +
  geom_hline(yintercept = 0, color = "#555555") +
  geom_point(size = 2.2) +
  facet_wrap(~ feature_label, ncol = 1) +
  scale_color_manual(values = c(
    CRA001160 = "#8E5EA2",
    GSE212966 = "#2A9D8F"
  )) +
  coord_cartesian(ylim = c(-0.25, 0.9)) +
  labs(
    title = "Post-hoc neighborhood localization",
    subtitle = "Descriptive rho; neighborhoods overlap",
    x = NULL,
    y = "Spearman rho",
    color = "Cohort"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 50, hjust = 1),
    panel.grid.minor = element_blank()
  )

combined <- p_a + p_b + plot_layout(widths = c(1.05, 1.25))
ggsave(
  file.path(root, "figures", "Figure_6_MiloR_robustness_summary.png"),
  combined,
  width = 14,
  height = 8.5,
  dpi = 300
)
ggsave(
  file.path(root, "figures", "Figure_6_MiloR_robustness_summary.pdf"),
  combined,
  width = 14,
  height = 8.5
)

source_qa <- list(
  fread(file.path(root, "results", "99_CRA_primary_validation_checks.tsv")),
  fread(file.path(root, "results", "98_CRA_sensitivity_validation_checks.tsv")),
  fread(file.path(root, "results", "97_GSE_paired_validation_checks.tsv"))
)
checks <- data.table(
  check = c(
    "eight_models_summarized",
    "all_formal_DA_statistics_finite",
    "all_HWM4_directions_positive",
    "all_MP2_directions_positive",
    "all_ITGA11_detection_directions_positive",
    "ITGA11_detected_dose_not_misclassified_as_stable",
    "all_source_QA_passed",
    "final_figure_saved"
  ),
  passed = c(
    nrow(all_summary) == 8,
    all(is.finite(all_summary$median_logFC)) &&
      all(is.finite(all_summary$min_SpatialFDR)),
    all(all_relation[
      feature == "HWM4_UCell_mean",
      spearman_rho > 0
    ]),
    all(all_relation[
      feature == "MP2_UCell_mean",
      spearman_rho > 0
    ]),
    all(all_relation[
      feature == "ITGA11_detection_fraction",
      spearman_rho > 0
    ]),
    robustness[
      feature == "ITGA11_mean_log1p_detected",
      min_rho < 0.05 & max_rho > 0.50
    ],
    all(vapply(source_qa, function(x) all(x$passed), logical(1))),
    file.exists(file.path(
      root,
      "figures",
      "Figure_6_MiloR_robustness_summary.png"
    ))
  )
)
fwrite(
  checks,
  file.path(root, "results", "96_final_validation_checks.tsv"),
  sep = "\t"
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("Final MiloR validation failed.")
}
message("MiloR finalization completed.")
