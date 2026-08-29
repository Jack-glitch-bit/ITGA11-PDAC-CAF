#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 03_validate_outputs.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
result_dir <- file.path(module_root, "results")
figure_dir <- file.path(module_root, "figures")

coverage <- fread(file.path(result_dir, "01_patient_state_coverage.tsv"))
coverage_summary <- fread(file.path(result_dir, "01_state_coverage_summary.tsv"))
effects <- fread(file.path(result_dir, "02_within_patient_state_effects.tsv"))
meta <- fread(file.path(result_dir, "03_state_meta_summary.tsv"))
two_part <- fread(file.path(result_dir, "04_UCell_two_part_state_summary.tsv"))
lopo <- fread(file.path(result_dir, "05_primary_program_leave_one_patient_out.tsv"))

expected_states <- c(
  "COL11A1-CTHRC1 matrix CAF",
  "C7-APOD fibroblast",
  "C3-IGF1 fibroblast"
)
expected_programs <- c("MP2", "MP3")
expected_scores <- c("UCell", "NMF_absolute", "NMF_fraction")
figure_stems <- c(
  "01_patient_state_coverage",
  "02_primary_UCell_within_state_MP2_MP3",
  "03_score_method_comparison_MP2_MP3",
  "04_two_part_within_state_MP2_MP3"
)

checks <- data.table(
  check = c(
    "three_states_present",
    "coverage_nonempty",
    "coverage_primary20_expected",
    "coverage_strict30_expected",
    "effects_rows_complete",
    "effect_keys_unique",
    "meta_rows_complete",
    "two_part_rows_complete",
    "primary_UCell_MP2_MP3_rows_present",
    "lopo_nonempty",
    "all_primary_rhos_finite",
    "all_meta_CI_ordered",
    "all_png_figures_exist",
    "all_pdf_figures_exist"
  ),
  pass = c(
    setequal(coverage_summary$local_audit_label, expected_states),
    nrow(coverage) > 0,
    identical(
      coverage_summary[match(expected_states, local_audit_label), primary20_patient_n],
      c(10L, 17L, 10L)
    ),
    identical(
      coverage_summary[match(expected_states, local_audit_label), strict30_patient_n],
      c(7L, 12L, 8L)
    ),
    nrow(effects) == nrow(coverage) * length(expected_programs) * length(expected_scores),
    uniqueN(effects, by = c("score_type", "program", "local_audit_label", "sample_name")) == nrow(effects),
    nrow(meta) == 2 * 3 * length(expected_programs) * length(expected_states),
    nrow(two_part) == 2 * length(expected_programs) * length(expected_states),
    nrow(meta[
      threshold == "primary20" &
        score_type == "UCell" &
        program %in% c("MP2", "MP3")
    ]) == 6,
    nrow(lopo) > 0,
    all(is.finite(effects[eligible_primary20 == TRUE & score_type == "UCell" & program %in% c("MP2", "MP3"), rho_all_cells])),
    all(
      meta[is.finite(random_effects_rho),
        random_effects_CI_low <= random_effects_rho &
          random_effects_rho <= random_effects_CI_high
      ]
    ),
    all(file.exists(file.path(figure_dir, paste0(figure_stems, ".png")))),
    all(file.exists(file.path(figure_dir, paste0(figure_stems, ".pdf"))))
  ),
  detail = c(
    paste(sort(unique(coverage_summary$state_short)), collapse = "; "),
    nrow(coverage),
    paste(coverage_summary[match(expected_states, local_audit_label), primary20_patient_n], collapse = ","),
    paste(coverage_summary[match(expected_states, local_audit_label), strict30_patient_n], collapse = ","),
    nrow(effects),
    uniqueN(effects, by = c("score_type", "program", "local_audit_label", "sample_name")),
    nrow(meta),
    nrow(two_part),
    nrow(meta[
      threshold == "primary20" &
        score_type == "UCell" &
        program %in% c("MP2", "MP3")
    ]),
    nrow(lopo),
    all(is.finite(effects[eligible_primary20 == TRUE & score_type == "UCell" & program %in% c("MP2", "MP3"), rho_all_cells])),
    all(
      meta[is.finite(random_effects_rho),
        random_effects_CI_low <= random_effects_rho &
          random_effects_rho <= random_effects_CI_high
      ]
    ),
    sum(file.exists(file.path(figure_dir, paste0(figure_stems, ".png")))),
    sum(file.exists(file.path(figure_dir, paste0(figure_stems, ".pdf"))))
  )
)
fwrite(checks, file.path(result_dir, "99_output_validation.tsv"), sep = "\t")
if (!all(checks$pass)) {
  print(checks[pass == FALSE])
  stop("Output validation failed")
}
cat("All", nrow(checks), "within-state validation checks passed.\n")
