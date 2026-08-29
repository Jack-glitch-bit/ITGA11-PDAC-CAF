options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
})

root <- normalizePath(
  file.path(getwd(), "cellchat_targeted_patient_v2_20260728"),
  winslash = "/",
  mustWork = TRUE
)

any_summary <- fread(
  file.path(root, "results", "26_any_sender_cohort_summary.tsv")
)
source_gse <- fread(
  file.path(root, "results", "23_GSE_source_specific_patient_summary.tsv.gz")
)
source_cra <- fread(
  file.path(root, "results", "24_CRA_source_specific_patient_summary.tsv.gz")
)
specificity <- fread(
  file.path(root, "results", "28_GSE_receiver_specificity_summary.tsv")
)
subunits <- fread(
  file.path(root, "results", "20_receiver_subunit_detection_by_patient.tsv.gz")
)
patient_any <- fread(
  file.path(root, "results", "25_any_sender_patient_interactions.tsv.gz")
)
gse_filled <- fread(
  file.path(root, "results", "21_GSE_complete_patient_edge_table.tsv.gz")
)
cra_filled <- fread(
  file.path(root, "results", "22_CRA_complete_patient_edge_table.tsv.gz")
)

key_tiers <- c(
  "primary_canonical_TGFB",
  "direct_ITGA11_receptor_context"
)
key_summary <- any_summary[
  evidence_tier %in% key_tiers &
    (
      (cohort == "GSE212966" & target == "ECM-CAF (cCAF)") |
        (cohort == "CRA001160" & target == "Matrix CAF")
    )
][order(
  evidence_tier,
  interaction_name,
  cohort
)]
fwrite(
  key_summary,
  file.path(root, "results", "32_key_candidate_cross_cohort_summary.tsv"),
  sep = "\t"
)

tier_summary <- key_summary[, .(
  n_interactions = .N,
  median_recurrence_fraction =
    median(fraction_samples_any_sender_significant),
  min_recurrence_fraction =
    min(fraction_samples_any_sender_significant),
  max_recurrence_fraction =
    max(fraction_samples_any_sender_significant),
  n_recurrent_at_least_half =
    sum(fraction_samples_any_sender_significant >= 0.5),
  median_probability_percentile =
    median(median_probability_percentile),
  median_receptor_codetection_pct =
    median(median_receptor_complex_codetected_pct)
), by = .(cohort, target, evidence_tier)]
fwrite(
  tier_summary,
  file.path(root, "results", "33_key_tier_level_summary.tsv"),
  sep = "\t"
)

gse_key_sources <- source_gse[
  target == "ECM-CAF (cCAF)" &
    evidence_tier %in% key_tiers
][order(
  evidence_tier,
  -n_samples_significant_p05,
  -median_prob_percentile
)]
fwrite(
  gse_key_sources,
  file.path(root, "results", "34_GSE_key_sender_specific_summary.tsv.gz"),
  sep = "\t"
)

top_source_each_interaction <- gse_key_sources[
  ,
  .SD[1],
  by = interaction_name
]
fwrite(
  top_source_each_interaction,
  file.path(root, "results", "35_GSE_top_sender_per_key_interaction.tsv"),
  sep = "\t"
)

cra_key_sources <- source_cra[
  target == "Matrix CAF" &
    evidence_tier %in% key_tiers
][order(
  interaction_name,
  -n_samples_significant_p05,
  -median_prob_percentile
)]
cra_top_source_each_interaction <- cra_key_sources[
  ,
  .SD[1],
  by = interaction_name
]
fwrite(
  cra_top_source_each_interaction,
  file.path(root, "results", "39_CRA_top_sender_per_key_interaction.tsv"),
  sep = "\t"
)

specificity_key <- specificity[
  evidence_tier %in% key_tiers
][order(
  control_target,
  evidence_tier,
  -n_ECM_higher_probability,
  -median_percentile_difference
)]
fwrite(
  specificity_key,
  file.path(root, "results", "36_GSE_key_receiver_specificity.tsv"),
  sep = "\t"
)

focus_subunits <- c(
  "ITGA11", "ITGB1", "TGFBR1", "TGFBR2",
  "ACVR1B", "ACVR2A", "ACVR2B"
)
subunit_summary <- subunits[
  receptor_subunit %in% focus_subunits &
    (
      (cohort == "GSE212966" & target == "ECM-CAF (cCAF)") |
        (cohort == "CRA001160" & target == "Matrix CAF")
    ),
  .(
    n_patients = uniqueN(sample_name),
    median_pct_detected = median(receptor_subunit_pct_detected),
    min_pct_detected = min(receptor_subunit_pct_detected),
    max_pct_detected = max(receptor_subunit_pct_detected),
    n_patients_detected_ge10pct =
      sum(receptor_subunit_pct_detected >= 10)
  ),
  by = .(cohort, target, receptor_subunit)
][order(cohort, receptor_subunit)]
fwrite(
  subunit_summary,
  file.path(root, "results", "37_receiver_subunit_summary.tsv"),
  sep = "\t"
)

# Check whether significant CellChat calls have basic transcript support.
support_checks <- rbindlist(list(
  gse_filled[, dataset := "GSE212966"],
  cra_filled[, dataset := "CRA001160"]
), use.names = TRUE, fill = TRUE)[
  significant_p05 == TRUE,
  .(
    n_significant_edges = .N,
    n_zero_ligand_detection = sum(ligand_pct_detected <= 0),
    n_zero_min_receptor_subunit_detection =
      sum(receptor_min_subunit_pct_detected <= 0),
    n_zero_receptor_complex_codetection =
      sum(receptor_complex_codetected_pct <= 0)
  ),
  by = .(dataset, evidence_tier)
]
fwrite(
  support_checks,
  file.path(root, "qa", "07_significant_edge_expression_support.tsv"),
  sep = "\t"
)

# Verify any-sender aggregation against complete edge tables.
independent_any <- rbindlist(list(
  gse_filled,
  cra_filled
))[, .(
  independent_max_prob = max(prob),
  independent_any_significant = any(significant_p05)
), by = .(cohort, sample_name, target, interaction_name)]
compare_any <- merge(
  patient_any[, .(
    cohort,
    sample_name,
    target,
    interaction_name,
    prob,
    significant_p05
  )],
  independent_any,
  by = c("cohort", "sample_name", "target", "interaction_name")
)
compare_any[, probability_difference :=
  abs(prob - independent_max_prob)]
compare_any[, significance_match :=
  significant_p05 == independent_any_significant]

checks <- data.table(
  check = c(
    "key_interaction_count_matches_between_cohorts",
    "six_GSE_patients",
    "ten_CRA_patients",
    "any_sender_probabilities_recompute_exactly",
    "any_sender_significance_recomputes_exactly",
    "no_significant_edge_with_zero_ligand_detection",
    "no_significant_edge_with_zero_receptor_subunit_detection",
    "all_key_receiver_specificity_pairs_have_six_patients",
    "all_expected_receptor_subunits_present"
  ),
  passed = c(
    key_summary[, uniqueN(interaction_name), by = cohort][
      , uniqueN(V1)
    ] == 1,
    patient_any[cohort == "GSE212966", uniqueN(sample_name)] == 6,
    patient_any[cohort == "CRA001160", uniqueN(sample_name)] == 10,
    all(compare_any$probability_difference < 1e-12),
    all(compare_any$significance_match),
    all(support_checks$n_zero_ligand_detection == 0),
    all(support_checks$n_zero_min_receptor_subunit_detection == 0),
    all(specificity_key$n_patients == 6),
    all(focus_subunits %in% subunit_summary$receptor_subunit)
  )
)
fwrite(
  checks,
  file.path(root, "qa", "08_independent_recomputation_checks.tsv"),
  sep = "\t"
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("Independent CellChat v2 QA failed.")
}
message("Independent CellChat v2 QA completed.")
