options(stringsAsFactors = FALSE)

root <- normalizePath(
  file.path(getwd(), "cellchat_targeted_patient_v2_20260728"),
  winslash = "/",
  mustWork = TRUE
)
source(file.path(root, "scripts", "00_helpers_v2.R"))
suppressPackageStartupMessages({
  library(ggplot2)
})

audit <- qread(file.path(root, "objects", "01_frozen_input_audit_v2.qs"))
interaction_meta <- unique(audit$frozen_interactions[, .(
  interaction_name,
  ligand,
  receptor,
  pathway_name,
  annotation,
  receptor_subunits,
  evidence_tier
)])
eligibility <- copy(audit$eligibility)

complete_edges <- function(observed, cohort_name, targets) {
  elig <- eligibility[cohort == cohort_name]
  universe <- elig[, .(
    target = rep(targets, each = nrow(interaction_meta)),
    interaction_name = rep(
      interaction_meta$interaction_name,
      times = length(targets)
    )
  ), by = .(cohort, sample_name, source)]
  universe <- merge(
    universe,
    interaction_meta,
    by = "interaction_name",
    all.x = TRUE,
    sort = FALSE
  )
  obs <- observed[
    cohort == cohort_name,
    .(
      cohort,
      sample_name,
      source,
      target,
      interaction_name,
      prob,
      pval,
      significant_p05
    )
  ]
  out <- merge(
    universe,
    obs,
    by = c(
      "cohort", "sample_name", "source", "target", "interaction_name"
    ),
    all.x = TRUE,
    sort = FALSE
  )
  out[is.na(prob), `:=`(
    prob = 0,
    pval = 1,
    significant_p05 = FALSE
  )]
  out[, prob_percentile_complete_universe := {
    if (.N == 1L) 1 else frank(prob, ties.method = "average") / .N
  }, by = .(sample_name, target)]
  out
}

message("Completing patient-level edge universes.")
gse_obs <- fread(
  file.path(root, "results", "04_GSE_primary_three_CAF_receivers_by_patient.tsv.gz")
)
cra_obs <- fread(
  file.path(root, "results", "15_CRA_validation_Matrix_CAF_by_patient.tsv.gz")
)
gse_filled <- complete_edges(
  gse_obs,
  "GSE212966",
  audit$gse_targets
)
cra_filled <- complete_edges(
  cra_obs,
  "CRA001160",
  audit$cra_receiver
)

compute_expression_support <- function(
    expression,
    selected,
    interactions,
    targets,
    cohort_name) {
  selected <- copy(selected)
  genes_present <- rownames(expression)
  ligand_genes <- sort(unique(interactions$ligand))
  receptor_map <- unique(interactions[, .(
    receptor,
    receptor_subunits
  )])
  receptor_map[, subunit_list := strsplit(receptor_subunits, ";", fixed = TRUE)]
  receptor_genes <- sort(unique(unlist(receptor_map$subunit_list)))

  ligand_out <- list()
  receptor_out <- list()
  subunit_out <- list()
  li <- 1L
  ri <- 1L
  si <- 1L

  for (sample_id in sort(unique(selected$sample_name))) {
    sample_md <- selected[sample_name == sample_id]
    for (source_name in sort(unique(sample_md$celltype))) {
      cells <- sample_md[celltype == source_name, cell_id]
      present <- intersect(ligand_genes, genes_present)
      pct <- setNames(rep(0, length(ligand_genes)), ligand_genes)
      if (length(present) > 0 && length(cells) > 0) {
        pct[present] <- 100 * Matrix::rowMeans(
          expression[present, cells, drop = FALSE] > 0
        )
      }
      ligand_out[[li]] <- data.table(
        cohort = cohort_name,
        sample_name = sample_id,
        source = source_name,
        ligand = ligand_genes,
        ligand_pct_detected = as.numeric(pct),
        sender_cells = length(cells)
      )
      li <- li + 1L
    }

    for (target_name in intersect(targets, unique(sample_md$celltype))) {
      cells <- sample_md[celltype == target_name, cell_id]
      present_receptor_genes <- intersect(receptor_genes, genes_present)
      gene_pct <- setNames(
        rep(0, length(receptor_genes)),
        receptor_genes
      )
      if (length(present_receptor_genes) > 0 && length(cells) > 0) {
        gene_pct[present_receptor_genes] <- 100 * Matrix::rowMeans(
          expression[present_receptor_genes, cells, drop = FALSE] > 0
        )
      }
      subunit_out[[si]] <- data.table(
        cohort = cohort_name,
        sample_name = sample_id,
        target = target_name,
        receptor_subunit = receptor_genes,
        receptor_subunit_pct_detected = as.numeric(gene_pct),
        receiver_cells = length(cells)
      )
      si <- si + 1L

      receptor_out[[ri]] <- rbindlist(lapply(
        seq_len(nrow(receptor_map)),
        function(j) {
          receptor_name <- receptor_map$receptor[j]
          subunits <- receptor_map$subunit_list[[j]]
          subunits_present <- intersect(subunits, genes_present)
          codetect <- 0
          if (
            length(subunits_present) == length(subunits) &&
              length(cells) > 0
          ) {
            detected <- expression[subunits, cells, drop = FALSE] > 0
            codetect <- 100 * mean(
              Matrix::colSums(detected) == length(subunits)
            )
          }
          data.table(
            cohort = cohort_name,
            sample_name = sample_id,
            target = target_name,
            receptor = receptor_name,
            receptor_min_subunit_pct_detected =
              min(gene_pct[subunits]),
            receptor_complex_codetected_pct = codetect,
            receiver_cells = length(cells)
          )
        }
      ))
      ri <- ri + 1L
    }
  }

  list(
    ligand = rbindlist(ligand_out),
    receptor = rbindlist(receptor_out),
    subunit = rbindlist(subunit_out)
  )
}

gse_support_cache <- file.path(
  root,
  "objects",
  "06a_GSE_expression_support.qs"
)
if (file.exists(gse_support_cache)) {
  message("Loading cached GSE expression support.")
  gse_support <- qread(gse_support_cache)
} else {
  message("Computing GSE expression support on the exact CellChat cells.")
  gse <- qread(audit$paths$gse)
  DefaultAssay(gse) <- "RNA"
  gse_expression <- LayerData(gse[["RNA"]], layer = "data")
  gse_selected <- fread(
    file.path(root, "inputs", "07_GSE_primary_downsampled_cells.tsv.gz")
  )
  gse_support <- compute_expression_support(
    gse_expression,
    gse_selected,
    interaction_meta,
    audit$gse_targets,
    "GSE212966"
  )
  qsave(gse_support, gse_support_cache, preset = "high")
  rm(gse, gse_expression)
  gc()
}

cra_support_cache <- file.path(
  root,
  "objects",
  "06b_CRA_expression_support.qs"
)
if (file.exists(cra_support_cache)) {
  message("Loading cached CRA expression support.")
  cra_support <- qread(cra_support_cache)
} else {
  message("Computing CRA expression support on the exact CellChat cells.")
  cra <- qread(audit$paths$cra_raw)
  cra_counts <- LayerData(cra[["RNA"]], layer = "counts")
  cra_selected <- fread(
    file.path(root, "inputs", "08_CRA_validation_downsampled_cells.tsv.gz")
  )
  cra_support <- compute_expression_support(
    cra_counts,
    cra_selected,
    interaction_meta,
    audit$cra_receiver,
    "CRA001160"
  )
  qsave(cra_support, cra_support_cache, preset = "high")
  rm(cra, cra_counts)
  gc()
}

ligand_support <- rbindlist(list(
  gse_support$ligand,
  cra_support$ligand
))
receptor_support <- rbindlist(list(
  gse_support$receptor,
  cra_support$receptor
))
subunit_support <- rbindlist(list(
  gse_support$subunit,
  cra_support$subunit
))
fwrite(
  ligand_support,
  file.path(root, "results", "18_sender_ligand_detection_by_patient.tsv.gz"),
  sep = "\t"
)
fwrite(
  receptor_support,
  file.path(root, "results", "19_receiver_complex_detection_by_patient.tsv.gz"),
  sep = "\t"
)
fwrite(
  subunit_support,
  file.path(root, "results", "20_receiver_subunit_detection_by_patient.tsv.gz"),
  sep = "\t"
)

attach_support <- function(x) {
  x <- merge(
    x,
    ligand_support,
    by = c("cohort", "sample_name", "source", "ligand"),
    all.x = TRUE,
    sort = FALSE
  )
  merge(
    x,
    receptor_support,
    by = c("cohort", "sample_name", "target", "receptor"),
    all.x = TRUE,
    sort = FALSE
  )
}
gse_filled <- attach_support(gse_filled)
cra_filled <- attach_support(cra_filled)

summarize_edges <- function(x) {
  s <- x[, .(
    n_samples_evaluable = uniqueN(sample_name),
    n_samples_significant_p05 = sum(significant_p05),
    fraction_samples_significant_p05 = mean(significant_p05),
    median_prob_all_evaluable = median(prob),
    median_prob_percentile = median(prob_percentile_complete_universe),
    median_ligand_pct_detected = median(ligand_pct_detected),
    median_receptor_min_subunit_pct =
      median(receptor_min_subunit_pct_detected),
    median_receptor_complex_codetected_pct =
      median(receptor_complex_codetected_pct)
  ), by = .(
    cohort,
    source,
    target,
    interaction_name,
    ligand,
    receptor,
    pathway_name,
    evidence_tier
  )]
  ci <- do.call(rbind, lapply(seq_len(nrow(s)), function(i) {
    exact_binom_ci(
      s$n_samples_significant_p05[i],
      s$n_samples_evaluable[i]
    )
  }))
  s[, recurrence_ci_low := ci[, 1]]
  s[, recurrence_ci_high := ci[, 2]]
  s
}

gse_source_summary <- summarize_edges(gse_filled)
cra_source_summary <- summarize_edges(cra_filled)
fwrite(
  gse_filled,
  file.path(root, "results", "21_GSE_complete_patient_edge_table.tsv.gz"),
  sep = "\t"
)
fwrite(
  cra_filled,
  file.path(root, "results", "22_CRA_complete_patient_edge_table.tsv.gz"),
  sep = "\t"
)
fwrite(
  gse_source_summary,
  file.path(root, "results", "23_GSE_source_specific_patient_summary.tsv.gz"),
  sep = "\t"
)
fwrite(
  cra_source_summary,
  file.path(root, "results", "24_CRA_source_specific_patient_summary.tsv.gz"),
  sep = "\t"
)

aggregate_across_senders <- function(x) {
  x[, {
    best <- which.max(prob)
    .(
      prob = prob[best],
      significant_p05 = any(significant_p05),
      best_source = source[best],
      best_source_ligand_pct_detected = ligand_pct_detected[best],
      receptor_min_subunit_pct_detected =
        receptor_min_subunit_pct_detected[best],
      receptor_complex_codetected_pct =
        receptor_complex_codetected_pct[best]
    )
  }, by = .(
    cohort,
    sample_name,
    target,
    interaction_name,
    ligand,
    receptor,
    pathway_name,
    evidence_tier
  )][, prob_percentile_across_interactions := {
    if (.N == 1L) 1 else frank(prob, ties.method = "average") / .N
  }, by = .(cohort, sample_name, target)]
}

gse_any_sender <- aggregate_across_senders(gse_filled)
cra_any_sender <- aggregate_across_senders(cra_filled)
any_sender <- rbindlist(list(gse_any_sender, cra_any_sender))

any_sender_summary <- any_sender[, .(
  n_samples_evaluable = uniqueN(sample_name),
  n_samples_any_sender_significant = sum(significant_p05),
  fraction_samples_any_sender_significant = mean(significant_p05),
  median_max_prob = median(prob),
  median_probability_percentile = median(prob_percentile_across_interactions),
  median_best_sender_ligand_pct_detected =
    median(best_source_ligand_pct_detected),
  median_receptor_min_subunit_pct =
    median(receptor_min_subunit_pct_detected),
  median_receptor_complex_codetected_pct =
    median(receptor_complex_codetected_pct)
), by = .(
  cohort,
  target,
  interaction_name,
  ligand,
  receptor,
  pathway_name,
  evidence_tier
)]
ci_any <- do.call(rbind, lapply(seq_len(nrow(any_sender_summary)), function(i) {
  exact_binom_ci(
    any_sender_summary$n_samples_any_sender_significant[i],
    any_sender_summary$n_samples_evaluable[i]
  )
}))
any_sender_summary[, recurrence_ci_low := ci_any[, 1]]
any_sender_summary[, recurrence_ci_high := ci_any[, 2]]
fwrite(
  any_sender,
  file.path(root, "results", "25_any_sender_patient_interactions.tsv.gz"),
  sep = "\t"
)
fwrite(
  any_sender_summary,
  file.path(root, "results", "26_any_sender_cohort_summary.tsv"),
  sep = "\t"
)

# Same-patient receiver specificity: ECM-CAF versus iCAF/apCAF.
key_tiers <- c(
  "primary_canonical_TGFB",
  "direct_ITGA11_receptor_context"
)
specificity_base <- gse_any_sender[evidence_tier %in% key_tiers]
ecm <- specificity_base[target == audit$gse_targets[1]]
specificity_list <- lapply(audit$gse_targets[-1], function(control_target) {
  control <- specificity_base[target == control_target]
  paired <- merge(
    ecm,
    control,
    by = c(
      "cohort", "sample_name", "interaction_name", "ligand",
      "receptor", "pathway_name", "evidence_tier"
    ),
    suffixes = c("_ECM", "_control")
  )
  paired[, control_target := control_target]
  paired[, `:=`(
    prob_difference_ECM_minus_control = prob_ECM - prob_control,
    percentile_difference_ECM_minus_control =
      prob_percentile_across_interactions_ECM -
      prob_percentile_across_interactions_control
  )]
  paired
})
specificity_paired <- rbindlist(specificity_list)
safe_wilcox <- function(x) {
  if (length(x) < 2 || all(x == 0)) return(1)
  suppressWarnings(wilcox.test(x, mu = 0, exact = FALSE)$p.value)
}
specificity_summary <- specificity_paired[, .(
  n_patients = .N,
  n_ECM_higher_probability =
    sum(prob_difference_ECM_minus_control > 0),
  n_ECM_lower_probability =
    sum(prob_difference_ECM_minus_control < 0),
  median_probability_difference =
    median(prob_difference_ECM_minus_control),
  median_percentile_difference =
    median(percentile_difference_ECM_minus_control),
  wilcoxon_p = safe_wilcox(prob_difference_ECM_minus_control)
), by = .(
  control_target,
  interaction_name,
  ligand,
  receptor,
  pathway_name,
  evidence_tier
)]
specificity_summary[, wilcoxon_FDR := p.adjust(wilcoxon_p, method = "BH")]
fwrite(
  specificity_paired,
  file.path(root, "results", "27_GSE_receiver_specificity_paired.tsv.gz"),
  sep = "\t"
)
fwrite(
  specificity_summary,
  file.path(root, "results", "28_GSE_receiver_specificity_summary.tsv"),
  sep = "\t"
)

# Cross-cohort comparison uses source-agnostic recurrence only.
gse_cross <- any_sender_summary[
  cohort == "GSE212966" & target == audit$gse_targets[1]
]
cra_cross <- any_sender_summary[
  cohort == "CRA001160" & target == audit$cra_receiver
]
cross_cohort <- merge(
  gse_cross,
  cra_cross,
  by = c(
    "interaction_name", "ligand", "receptor",
    "pathway_name", "evidence_tier"
  ),
  all = TRUE,
  suffixes = c("_GSE", "_CRA")
)
fwrite(
  cross_cohort,
  file.path(root, "results", "31_cross_cohort_interaction_comparison.tsv"),
  sep = "\t"
)

# Publication-oriented figures.
key_any <- any_sender[evidence_tier %in% key_tiers]
key_any[, interaction_label := paste0(ligand, " → ", receptor)]
interaction_order <- unique(
  interaction_meta[
    evidence_tier %in% key_tiers,
    .(interaction_name, ligand, receptor, evidence_tier)
  ][order(evidence_tier, ligand, receptor), interaction_name]
)
key_any[, interaction_label := factor(
  interaction_label,
  levels = rev(unique(paste0(
    interaction_meta[
      match(interaction_order, interaction_name),
      ligand
    ],
    " → ",
    interaction_meta[
      match(interaction_order, interaction_name),
      receptor
    ]
  )))
)]

p1_data <- key_any[
  cohort == "GSE212966" & target == audit$gse_targets[1]
]
p1 <- ggplot(
  p1_data,
  aes(
    x = sample_name,
    y = interaction_label,
    fill = prob_percentile_across_interactions
  )
) +
  geom_tile(color = "white", linewidth = 0.2) +
  geom_point(
    data = p1_data[significant_p05 == TRUE],
    shape = 21,
    size = 1.5,
    stroke = 0.3,
    fill = "black",
    color = "black"
  ) +
  scale_fill_gradient(
    low = "#F7FBFF",
    high = "#08519C",
    limits = c(0, 1),
    name = "Within-patient\npercentile"
  ) +
  labs(
    x = "GSE212966 patient",
    y = NULL,
    title = "Frozen candidate interactions into ECM-CAF",
    subtitle = "Black dot: CellChat empirical p < 0.05; best sender per patient"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_text(size = 6)
  )
ggsave(
  file.path(root, "figures", "01_GSE_key_interaction_patient_heatmap.png"),
  p1,
  width = 8.5,
  height = 8.8,
  dpi = 300
)

p2_data <- any_sender_summary[
  evidence_tier %in% key_tiers &
    (
      (cohort == "GSE212966" & target == audit$gse_targets[1]) |
        (cohort == "CRA001160" & target == audit$cra_receiver)
    )
]
p2_data[, interaction_label := paste0(ligand, " → ", receptor)]
p2_data[, tier_label := fcase(
  evidence_tier == "direct_ITGA11_receptor_context",
  "Collagen → ITGA11–ITGB1 receptor context",
  evidence_tier == "primary_canonical_TGFB",
  "TGF-β receptor context",
  default = evidence_tier
)]
p2 <- ggplot(
  p2_data,
  aes(
    x = fraction_samples_any_sender_significant,
    y = reorder(interaction_label, fraction_samples_any_sender_significant),
    color = cohort,
    size = median_probability_percentile
  )
) +
  geom_point(alpha = 0.85) +
  facet_wrap(~ tier_label, scales = "free_y", ncol = 1) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_color_manual(values = c(
    GSE212966 = "#1F78B4",
    CRA001160 = "#E31A1C"
  )) +
  labs(
    x = "Fraction of patients with any-sender CellChat p < 0.05",
    y = NULL,
    color = "Cohort",
    size = "Median within-\npatient percentile",
    title = "Patient recurrence of frozen candidate interactions"
  ) +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 6))
ggsave(
  file.path(root, "figures", "02_cross_cohort_candidate_recurrence.png"),
  p2,
  width = 9,
  height = 10,
  dpi = 300
)

specificity_summary[, interaction_label := paste0(ligand, " → ", receptor)]
specificity_summary[, tier_label := fcase(
  evidence_tier == "direct_ITGA11_receptor_context",
  "Collagen → ITGA11–ITGB1 receptor context",
  evidence_tier == "primary_canonical_TGFB",
  "TGF-β receptor context",
  default = evidence_tier
)]
p3 <- ggplot(
  specificity_summary,
  aes(
    x = n_ECM_higher_probability / n_patients,
    y = reorder(interaction_label, median_percentile_difference),
    color = median_percentile_difference,
    shape = control_target
  )
) +
  geom_vline(xintercept = 0.5, linetype = 2, color = "grey60") +
  geom_point(size = 2) +
  facet_wrap(~ tier_label, scales = "free_y", ncol = 1) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
  scale_color_gradient2(
    low = "#2166AC",
    mid = "grey80",
    high = "#B2182B",
    midpoint = 0
  ) +
  labs(
    x = "Fraction of patients with higher probability into ECM-CAF",
    y = NULL,
    color = "Median percentile\ndifference",
    shape = "Comparator",
    title = "Same-patient ECM-CAF receiver preference"
  ) +
  theme_bw(base_size = 9) +
  theme(
    axis.text.y = element_text(size = 6),
    plot.margin = margin(6, 8, 6, 30)
  )
ggsave(
  file.path(root, "figures", "03_GSE_receiver_specificity.png"),
  p3,
  width = 11,
  height = 10,
  dpi = 300
)

focus_subunits <- c(
  "ITGA11", "ITGB1", "TGFBR1", "TGFBR2"
)
p4_data <- subunit_support[
  receptor_subunit %in% focus_subunits &
    (
      (cohort == "GSE212966" & target == audit$gse_targets[1]) |
        (cohort == "CRA001160" & target == audit$cra_receiver)
    )
]
p4_data[, patient_label := paste(cohort, sample_name, sep = ":")]
p4 <- ggplot(
  p4_data,
  aes(
    x = patient_label,
    y = receptor_subunit,
    fill = receptor_subunit_pct_detected
  )
) +
  geom_tile(color = "white", linewidth = 0.2) +
  facet_grid(. ~ cohort, scales = "free_x", space = "free_x") +
  scale_fill_gradient(low = "#FFF5F0", high = "#99000D") +
  labs(
    x = "Patient",
    y = NULL,
    fill = "% detected",
    title = "Receiver-side receptor transcript detection"
  ) +
  theme_bw(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
ggsave(
  file.path(root, "figures", "04_receiver_receptor_subunit_detection.png"),
  p4,
  width = 10,
  height = 4.5,
  dpi = 300
)

top_sender <- gse_source_summary[
  target == audit$gse_targets[1] &
    evidence_tier %in% key_tiers
][order(
  -n_samples_significant_p05,
  -median_prob_percentile,
  -median_prob_all_evaluable
)][1:min(.N, 35)]
top_sender[, edge_label := paste0(
  source,
  ": ",
  ligand,
  " → ",
  receptor
)]
p5 <- ggplot(
  top_sender,
  aes(
    x = n_samples_significant_p05,
    y = reorder(edge_label, n_samples_significant_p05),
    color = evidence_tier,
    size = median_prob_percentile
  )
) +
  geom_point(alpha = 0.85) +
  scale_x_continuous(breaks = 0:6, limits = c(0, 6)) +
  labs(
    x = "Patients with CellChat p < 0.05 (of 6)",
    y = NULL,
    color = "Evidence tier",
    size = "Median within-\npatient percentile",
    title = "Most recurrent sender-specific edges into ECM-CAF"
  ) +
  theme_bw(base_size = 9) +
  theme(axis.text.y = element_text(size = 6))
ggsave(
  file.path(root, "figures", "05_GSE_top_sender_specific_edges.png"),
  p5,
  width = 10,
  height = 9,
  dpi = 300
)

checks <- data.table(
  check = c(
    "GSE_complete_universe_size",
    "CRA_complete_universe_nonempty",
    "GSE_six_patients_in_summary",
    "CRA_all_eligible_patients_in_summary",
    "all_GSE_missing_edges_zero_filled",
    "all_CRA_missing_edges_zero_filled",
    "expression_support_complete",
    "receiver_specificity_has_all_six_patients",
    "cross_cohort_table_has_both_cohorts",
    "five_figures_saved"
  ),
  passed = c(
    nrow(gse_filled) ==
      nrow(eligibility[cohort == "GSE212966"]) *
        length(audit$gse_targets) *
        nrow(interaction_meta),
    nrow(cra_filled) > 0,
    uniqueN(gse_filled$sample_name) == 6,
    uniqueN(cra_filled$sample_name) ==
      uniqueN(audit$cra_metadata$sample_name),
    !anyNA(gse_filled$prob),
    !anyNA(cra_filled$prob),
    all(!is.na(gse_filled$ligand_pct_detected)) &&
      all(!is.na(cra_filled$ligand_pct_detected)) &&
      all(!is.na(gse_filled$receptor_complex_codetected_pct)) &&
      all(!is.na(cra_filled$receptor_complex_codetected_pct)),
    all(specificity_summary$n_patients == 6),
    nrow(cross_cohort) == nrow(interaction_meta),
    all(file.exists(file.path(
      root,
      "figures",
      c(
        "01_GSE_key_interaction_patient_heatmap.png",
        "02_cross_cohort_candidate_recurrence.png",
        "03_GSE_receiver_specificity.png",
        "04_receiver_receptor_subunit_detection.png",
        "05_GSE_top_sender_specific_edges.png"
      )
    )))
  )
)
fwrite(
  checks,
  file.path(root, "qa", "06_finalization_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_06_finalize.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("CellChat v2 finalization checks failed.")
}
message("Patient-level CellChat v2 finalization completed.")
