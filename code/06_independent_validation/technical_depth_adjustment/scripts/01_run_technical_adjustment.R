#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({ library(qs); library(SeuratObject); library(data.table); library(metafor) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript 01_run_technical_adjustment.R <module_root>")
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
parent_root <- normalizePath(file.path(module_root, ".."), winslash = "/", mustWork = TRUE)
input_path <- file.path(parent_root, "objects", "CRA001160_clean_stromal_with_frozen_MP_scores.qs")
projection_path <- file.path(parent_root, "objects", "CRA001160_frozen_MP_projection_matrices.qs")
result_dir <- file.path(module_root, "results")
log_dir <- file.path(module_root, "logs")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

obj <- qread(input_path)
projection <- qread(projection_path)
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
states <- c("COL11A1-CTHRC1 matrix CAF", "C7-APOD fibroblast", "C3-IGF1 fibroblast")
state_short <- c("COL11A1-CTHRC1 matrix CAF" = "COL11A1/CTHRC1",
  "C7-APOD fibroblast" = "C7/APOD", "C3-IGF1 fibroblast" = "C3/IGF1")
core <- md[analysis_compartment == "fibroblast_core" & local_audit_label %in% states]
required <- c("sample_name", "local_audit_label", "ITGA11_detected", "nCount_RNA", "MP2_UCell")
stopifnot(all(required %in% names(core)), !("ITGA11" %in% projection$frozen_UCell_features$MP2))
core[, ITGA11_detected := as.logical(ITGA11_detected)]
core[, log_count := log1p(as.numeric(nCount_RNA))]

variable_audit <- rbindlist(lapply(c("nCount_RNA", "MP2_UCell"), function(v) {
  z <- as.numeric(core[[v]])
  data.table(variable = v, missing_n = sum(is.na(z)), finite_n = sum(is.finite(z)), unique_n = uniqueN(z),
    min = min(z, na.rm = TRUE), median = median(z, na.rm = TRUE), max = max(z, na.rm = TRUE))
}))
fwrite(variable_audit, file.path(result_dir, "01_technical_variable_audit.tsv"), sep = "\t")
coverage <- core[, .(n_cells = .N, n_detected = sum(ITGA11_detected),
  n_undetected = sum(!ITGA11_detected), detection_fraction = mean(ITGA11_detected)),
  by = .(local_audit_label, sample_name)]
coverage[, state_short := unname(state_short[as.character(local_audit_label)])]
coverage[, eligible_primary20_3_3 := n_cells >= 20 & n_detected >= 3 & n_undetected >= 3]
coverage[, eligible_strict30_5_5 := n_cells >= 30 & n_detected >= 5 & n_undetected >= 5]
fwrite(coverage, file.path(result_dir, "01_patient_state_technical_coverage.tsv"), sep = "\t")
coverage_summary <- coverage[, .(patient_state_n = .N,
  primary20_3_3_patient_n = sum(eligible_primary20_3_3),
  strict30_5_5_patient_n = sum(eligible_strict30_5_5)), by = .(local_audit_label, state_short)]
fwrite(coverage_summary, file.path(result_dir, "01_state_technical_coverage_summary.tsv"), sep = "\t")

zscore <- function(x) { s <- sd(x); if (!is.finite(s) || s == 0) return(rep(NA_real_, length(x))); as.numeric((x - mean(x)) / s) }
fit_one <- function(d) {
  dd <- data.frame(y = as.integer(d$ITGA11_detected), score_z = zscore(d$MP2_UCell), log_count_z = zscore(d$log_count))
  dd <- dd[complete.cases(dd), , drop = FALSE]
  if (nrow(dd) < 20 || length(unique(dd$y)) < 2) return(data.table(n_model = nrow(dd), beta = NA_real_,
    se = NA_real_, p = NA_real_, ci_low = NA_real_, ci_high = NA_real_, odds_ratio = NA_real_,
    odds_ratio_CI_low = NA_real_, odds_ratio_CI_high = NA_real_, converged = FALSE, stable = FALSE))
  fit <- suppressWarnings(glm(y ~ score_z + log_count_z, data = dd, family = binomial()))
  sm <- summary(fit)$coefficients
  beta <- unname(sm["score_z", "Estimate"]); se <- unname(sm["score_z", "Std. Error"]); p <- unname(sm["score_z", "Pr(>|z|)"])
  ci <- beta + c(-1, 1) * qnorm(0.975) * se
  data.table(n_model = nrow(dd), beta = beta, se = se, p = p, ci_low = ci[1], ci_high = ci[2],
    odds_ratio = exp(beta), odds_ratio_CI_low = exp(ci[1]), odds_ratio_CI_high = exp(ci[2]),
    converged = isTRUE(fit$converged), stable = isTRUE(fit$converged) && all(is.finite(c(beta, se, p))))
}
effects <- rbindlist(lapply(seq_len(nrow(coverage)), function(i) {
  key <- coverage[i]
  d <- core[local_audit_label == key$local_audit_label & sample_name == key$sample_name]
  cbind(data.table(score_type = "UCell", model = "count_linear", local_audit_label = as.character(key$local_audit_label),
    state_short = as.character(key$state_short), sample_name = as.character(key$sample_name), n_cells = key$n_cells,
    n_detected = key$n_detected, n_undetected = key$n_undetected, eligible_primary20_3_3 = key$eligible_primary20_3_3,
    eligible_strict30_5_5 = key$eligible_strict30_5_5), fit_one(d))
}))
fwrite(effects, file.path(result_dir, "02_patient_state_adjusted_effects.tsv"), sep = "\t")

meta_fit <- function(z) {
  z <- z[stable == TRUE & is.finite(beta) & is.finite(se) & se > 0]
  if (nrow(z) < 3) return(data.table(patient_n = nrow(z), random_effects_beta = NA_real_,
    random_effects_CI_low = NA_real_, random_effects_CI_high = NA_real_, random_effects_p = NA_real_, random_effects_I2_percent = NA_real_))
  fit <- suppressWarnings(metafor::rma.uni(yi = z$beta, sei = z$se, method = "REML"))
  data.table(patient_n = fit$k, random_effects_beta = as.numeric(fit$b), random_effects_CI_low = fit$ci.lb,
    random_effects_CI_high = fit$ci.ub, random_effects_p = fit$pval, random_effects_I2_percent = fit$I2)
}
meta_summary <- rbindlist(lapply(c(primary20_3_3 = "eligible_primary20_3_3", strict30_5_5 = "eligible_strict30_5_5"), function(flag) {
  effects[get(flag) == TRUE, meta_fit(.SD), by = .(score_type, model, local_audit_label, state_short)][,
    threshold := if (flag == "eligible_primary20_3_3") "primary20_3_3" else "strict30_5_5"]
}))
meta_summary[, primary_Holm_p := NA_real_]
idx <- meta_summary$threshold == "primary20_3_3" & is.finite(meta_summary$random_effects_p)
meta_summary$primary_Holm_p[idx] <- p.adjust(meta_summary$random_effects_p[idx], method = "holm")
fwrite(meta_summary, file.path(result_dir, "03_adjusted_meta_summary.tsv"), sep = "\t")
analysis_definition <- fread(file.path(module_root, "config", "analysis_design.tsv"))
analysis_definition[, frozen_MP2_excludes_ITGA11 := !("ITGA11" %in% projection$frozen_UCell_features$MP2)]
fwrite(analysis_definition, file.path(result_dir, "00_analysis_definition.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo.txt"), useBytes = TRUE)
