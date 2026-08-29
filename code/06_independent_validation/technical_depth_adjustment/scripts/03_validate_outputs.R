#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript 03_validate_outputs.R <module_root>")
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
result_dir <- file.path(module_root, "results"); figure_dir <- file.path(module_root, "figures")
required <- c("00_analysis_definition.tsv", "01_technical_variable_audit.tsv", "01_patient_state_technical_coverage.tsv",
  "01_state_technical_coverage_summary.tsv", "02_patient_state_adjusted_effects.tsv", "03_adjusted_meta_summary.tsv")
stopifnot(all(file.exists(file.path(result_dir, required))))
definition <- fread(file.path(result_dir, "00_analysis_definition.tsv"))
coverage <- fread(file.path(result_dir, "01_patient_state_technical_coverage.tsv"))
effects <- fread(file.path(result_dir, "02_patient_state_adjusted_effects.tsv"))
meta <- fread(file.path(result_dir, "03_adjusted_meta_summary.tsv"))
expected_states <- c("COL11A1/CTHRC1", "C7/APOD", "C3/IGF1")
figures <- c("01_technical_adjustment_coverage", "02_count_adjusted_MP2")
checks <- data.table(check = c("three_states_only", "single_prespecified_model", "effect_keys_unique",
  "primary_meta_rows_three", "finite_primary_effects", "frozen_MP2_excludes_ITGA11", "figures_exist"),
  pass = c(setequal(unique(coverage$state_short), expected_states),
    setequal(unique(effects$model), "count_linear") && setequal(unique(effects$score_type), "UCell"),
    uniqueN(effects, by = c("local_audit_label", "sample_name")) == nrow(effects),
    nrow(meta[threshold == "primary20_3_3"]) == 3,
    all(is.finite(meta[threshold == "primary20_3_3", random_effects_beta])),
    all(definition$frozen_MP2_excludes_ITGA11),
    all(file.exists(file.path(figure_dir, c(paste0(figures, ".png"), paste0(figures, ".pdf"))))))
)
fwrite(checks, file.path(result_dir, "99_output_validation.tsv"), sep = "\t")
if (!all(checks$pass)) stop("Technical-depth adjustment validation failed")
