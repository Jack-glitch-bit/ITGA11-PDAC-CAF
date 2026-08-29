# Environment: Windows 11 x64; R 4.4.3 (ucrt).
# Packages: qs 0.26.3; data.table 1.16.0.
suppressPackageStartupMessages({
  library(qs)
  library(data.table)
})

module_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(module_dir, "config", "analysis_config.R"), encoding = "UTF-8")
results_dir <- file.path(module_dir, "results")
objects_dir <- file.path(module_dir, "objects")
logs_dir <- file.path(module_dir, "logs")

cached <- qread(file.path(
  objects_dir,
  "02_liana_four_method_consensus_by_sample.qs"
))
liana_by_sample <- cached$results
methods_used <- cached$methods
label_map <- as.data.table(cached$label_map)

result_dt <- rbindlist(
  lapply(names(liana_by_sample), function(sample_id) {
    x <- as.data.table(liana_by_sample[[sample_id]])
    x[, sample_name := sample_id]
    x
  }),
  use.names = TRUE,
  fill = TRUE
)
if ("ligand.complex" %in% colnames(result_dt)) {
  setnames(result_dt, "ligand.complex", "ligand_complex")
}
if ("receptor.complex" %in% colnames(result_dt)) {
  setnames(result_dt, "receptor.complex", "receptor_complex")
}

receiver_label <- label_map[
  analysis_celltype == receiver_type,
  liana_celltype
]
stopifnot(length(receiver_label) == 1L)

receiver_dt <- result_dt[target == receiver_label]
receiver_dt <- merge(
  receiver_dt,
  label_map[, .(
    source = liana_celltype,
    source_celltype = analysis_celltype
  )],
  by = "source",
  all.x = TRUE
)

fwrite(
  result_dt,
  file.path(results_dir, "08_liana_all_interactions_by_sample.tsv.gz"),
  sep = "\t"
)
fwrite(
  receiver_dt,
  file.path(results_dir, "09_liana_to_ecm_caf_by_sample.tsv.gz"),
  sep = "\t"
)

receiver_summary <- receiver_dt[, .(
  n_samples_present = uniqueN(sample_name),
  median_magnitude_rank = median(magnitude_rank, na.rm = TRUE),
  max_magnitude_rank = max(magnitude_rank, na.rm = TRUE),
  n_samples_magnitude_rank_lt_0_05 = sum(magnitude_rank < 0.05, na.rm = TRUE),
  median_specificity_rank = median(specificity_rank, na.rm = TRUE),
  n_samples_specificity_rank_lt_0_05 = sum(specificity_rank < 0.05, na.rm = TRUE)
), by = .(
  source,
  source_celltype,
  target,
  ligand_complex,
  receptor_complex
)]
setorder(
  receiver_summary,
  -n_samples_present,
  median_magnitude_rank,
  median_specificity_rank
)

is_focus_receptor <- vapply(
  receiver_summary$receptor_complex,
  function(x) any(vapply(
    focus_receptors,
    function(r) grepl(r, x, fixed = TRUE),
    logical(1)
  )),
  logical(1)
)
focused_summary <- receiver_summary[
  ligand_complex %in% focus_ligands & is_focus_receptor
]
setorder(
  focused_summary,
  ligand_complex,
  median_magnitude_rank,
  -n_samples_present
)

fwrite(
  receiver_summary,
  file.path(results_dir, "10_liana_to_ecm_caf_patient_consensus.tsv"),
  sep = "\t"
)
fwrite(
  focused_summary,
  file.path(results_dir, "11_liana_focused_tgfb_to_ecm_caf.tsv"),
  sep = "\t"
)

checks <- data.table(
  check = c(
    "six_pdac_samples",
    "receiver_present_all_samples",
    "four_methods_used",
    "all_result_scores_finite",
    "receiver_results_nonempty",
    "focused_results_nonempty"
  ),
  passed = c(
    length(liana_by_sample) == required_pdac_samples,
    all(vapply(
      liana_by_sample,
      function(x) receiver_label %in% x$target,
      logical(1)
    )),
    identical(methods_used, liana_methods),
    all(is.finite(receiver_dt$magnitude_rank)) &&
      all(is.finite(receiver_dt$specificity_rank)),
    nrow(receiver_dt) > 0L,
    nrow(focused_summary) > 0L
  )
)
fwrite(checks, file.path(results_dir, "99_liana_validation_checks.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(logs_dir, "sessionInfo_liana_summary.txt"))

if (!all(checks$passed)) {
  stop("One or more LIANA validation checks failed.")
}

cat("LIANA summary completed.\n")
cat("Receiver interactions:", nrow(receiver_dt), "\n")
cat("Focused interactions:", nrow(focused_summary), "\n")
print(focused_summary)
