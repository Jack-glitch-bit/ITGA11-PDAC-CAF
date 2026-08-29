#!/usr/bin/env Rscript

# Environment and all frozen parameters are recorded in config/analysis_config.R.
options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(qs)
  library(data.table)
  library(metafor)
  library(boot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 02_patient_level_validation.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
source(file.path(module_root,"config","analysis_config.R"),encoding="UTF-8")
set.seed(projection_seed)
result_dir <- file.path(module_root, "results")
object_path <- file.path(module_root, "objects", "CRA001160_frozen_MP_projection_matrices.qs")
log_dir <- file.path(module_root, "logs")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_con <- file(file.path(log_dir, "02_patient_validation.log"), open = "wt", encoding = "UTF-8")
sink(log_con, type = "output")
sink(log_con, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

cat("Patient-level validation started:", format(Sys.time()), "\n")
stopifnot(file.exists(object_path))
x <- qread(object_path)
dt <- as.data.table(x$cell_metadata)
programs <- "MP2"

stopifnot(all(c("sample_name", "analysis_compartment", "ITGA11_log1p", "ITGA11_detected") %in% names(dt)))
core <- dt[analysis_compartment == "fibroblast_core"]
sample_counts <- core[, .(
  n_fibroblast_core = .N,
  n_ITGA11_detected = sum(ITGA11_detected),
  ITGA11_detection_fraction = mean(ITGA11_detected),
  median_ITGA11_log1p = median(ITGA11_log1p)
), by = sample_name][order(sample_name)]
sample_counts[, main_inference_eligible := n_fibroblast_core >= minimum_fibroblast_core_per_patient]
fwrite(sample_counts, file.path(result_dir, "03_fibroblast_core_sample_counts.tsv"), sep = "\t")

main_samples <- sample_counts[main_inference_eligible == TRUE, sample_name]
main <- core[sample_name %in% main_samples]

safe_spearman <- function(a, b) {
  keep <- is.finite(a) & is.finite(b)
  if (sum(keep) < 4L || uniqueN(a[keep]) < 2L || uniqueN(b[keep]) < 2L) return(NA_real_)
  suppressWarnings(cor(a[keep], b[keep], method = "spearman"))
}

logistic_effect <- function(detected, score) {
  keep <- is.finite(score) & !is.na(detected)
  detected <- as.logical(detected[keep])
  score <- score[keep]
  if (length(score) < 30L || length(unique(detected)) < 2L || sd(score) == 0) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, converged = FALSE))
  }
  fit <- suppressWarnings(glm(detected ~ as.numeric(scale(score)), family = binomial()))
  sm <- summary(fit)$coefficients
  out <- list(
    beta = unname(sm[2, "Estimate"]),
    se = unname(sm[2, "Std. Error"]),
    p = unname(sm[2, "Pr(>|z|)"]),
    converged = isTRUE(fit$converged)
  )
  if (!all(is.finite(c(out$beta, out$se, out$p)))) {
    out <- list(beta = NA_real_, se = NA_real_, p = NA_real_, converged = FALSE)
  }
  out
}

score_types <- c("UCell", "NMF_absolute", "NMF_fraction")
within_patient <- rbindlist(lapply(score_types, function(score_type) {
  rbindlist(lapply(programs, function(mp) {
    score_col <- paste0(mp, "_", score_type)
    main[, {
      rho_all <- safe_spearman(ITGA11_log1p, get(score_col))
      detected_keep <- ITGA11_detected & is.finite(ITGA11_log1p) & is.finite(get(score_col))
      rho_nonzero <- if (sum(detected_keep) >= 15L) {
        safe_spearman(ITGA11_log1p[detected_keep], get(score_col)[detected_keep])
      } else {
        NA_real_
      }
      lg <- logistic_effect(ITGA11_detected, get(score_col))
      .(
        n_cells = .N,
        n_ITGA11_detected = sum(ITGA11_detected),
        ITGA11_detection_fraction = mean(ITGA11_detected),
        rho_all_cells = rho_all,
        rho_detected_cells = rho_nonzero,
        detection_logit_beta_per_1SD = lg$beta,
        detection_logit_se = lg$se,
        detection_logit_p = lg$p,
        detection_logit_converged = lg$converged
      )
    }, by = sample_name][, `:=`(program = mp, score_type = score_type)]
  }))
}))
setcolorder(within_patient, c("score_type", "program", "sample_name", setdiff(names(within_patient), c("score_type", "program", "sample_name"))))
fwrite(within_patient, file.path(result_dir, "04_ITGA11_program_within_patient.tsv"), sep = "\t")

bootstrap_median_ci <- function(z, R = bootstrap_repetitions) {
  z <- z[is.finite(z)]
  if (length(z) < 3L) return(c(low = NA_real_, high = NA_real_))
  b <- boot::boot(z, statistic = function(d, i) median(d[i]), R = R)
  ci <- suppressWarnings(boot::boot.ci(b, type = "perc"))
  if (is.null(ci$percent)) return(c(low = NA_real_, high = NA_real_))
  c(low = ci$percent[4], high = ci$percent[5])
}

expected_direction <- c(MP2 = 1)
hypothesis_tier <- c(MP2 = "primary")

meta_spearman <- function(rho, n) {
  keep <- is.finite(rho) & is.finite(n) & n > 3
  rho <- pmin(pmax(rho[keep], -0.999999), 0.999999)
  n <- n[keep]
  if (length(rho) < 2L) {
    return(list(k = length(rho), rho = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_, I2 = NA_real_))
  }
  fit <- metafor::rma.uni(yi = atanh(rho), vi = 1 / (n - 3), method = "REML")
  list(
    k = fit$k,
    rho = tanh(as.numeric(fit$b)),
    low = tanh(fit$ci.lb),
    high = tanh(fit$ci.ub),
    p = fit$pval,
    I2 = fit$I2
  )
}

meta_summary <- rbindlist(lapply(score_types, function(score_type) {
  score_type_value <- score_type
  rbindlist(lapply(programs, function(mp) {
    z <- within_patient[score_type == score_type_value & program == mp]
    rho <- z$rho_all_cells
    ci <- bootstrap_median_ci(rho)
    exp_dir <- expected_direction[[mp]]
    consistent <- if (exp_dir == 0) NA_integer_ else sum(sign(rho[is.finite(rho)]) == exp_dir)
    k_rho <- sum(is.finite(rho))
    sign_p <- if (exp_dir == 0 || k_rho == 0L) NA_real_ else {
      binom.test(consistent, k_rho, p = 0.5, alternative = "greater")$p.value
    }
    re <- meta_spearman(rho, z$n_cells)
    data.table(
      score_type = score_type,
      program = mp,
      hypothesis_tier = hypothesis_tier[[mp]],
      expected_direction = exp_dir,
      patient_n = k_rho,
      equal_patient_median_rho = median(rho, na.rm = TRUE),
      median_bootstrap_CI_low = ci[["low"]],
      median_bootstrap_CI_high = ci[["high"]],
      direction_consistent_patient_n = consistent,
      direction_sign_test_p = sign_p,
      random_effects_rho = re$rho,
      random_effects_CI_low = re$low,
      random_effects_CI_high = re$high,
      random_effects_p_two_sided = re$p,
      random_effects_I2_percent = re$I2
    )
  }))
}))
meta_summary[, primary_Holm_p := NA_real_]
primary_rows <- which(meta_summary$score_type == "UCell" & meta_summary$hypothesis_tier == "primary")
meta_summary$primary_Holm_p[primary_rows] <- p.adjust(
  meta_summary$random_effects_p_two_sided[primary_rows], method = "holm"
)
fwrite(meta_summary, file.path(result_dir, "04_ITGA11_program_meta_summary.tsv"), sep = "\t")

two_part_summary <- rbindlist(lapply(programs, function(mp) {
  z <- within_patient[score_type == "UCell" & program == mp]
  detected_meta <- meta_spearman(z$rho_detected_cells, z$n_ITGA11_detected)
  keep <- is.finite(z$detection_logit_beta_per_1SD) &
    is.finite(z$detection_logit_se) & z$detection_logit_se > 0
  if (sum(keep) >= 2L) {
    lg_fit <- metafor::rma.uni(
      yi = z$detection_logit_beta_per_1SD[keep],
      sei = z$detection_logit_se[keep],
      method = "REML"
    )
    lg <- list(
      k = lg_fit$k,
      beta = as.numeric(lg_fit$b),
      low = lg_fit$ci.lb,
      high = lg_fit$ci.ub,
      p = lg_fit$pval,
      I2 = lg_fit$I2
    )
  } else {
    lg <- list(k = sum(keep), beta = NA_real_, low = NA_real_, high = NA_real_, p = NA_real_, I2 = NA_real_)
  }
  data.table(
    program = mp,
    detection_logit_patient_n = lg$k,
    detection_logit_meta_beta_per_1SD = lg$beta,
    detection_logit_CI_low = lg$low,
    detection_logit_CI_high = lg$high,
    detection_logit_p = lg$p,
    detection_logit_I2_percent = lg$I2,
    detected_only_patient_n = detected_meta$k,
    detected_only_random_effects_rho = detected_meta$rho,
    detected_only_CI_low = detected_meta$low,
    detected_only_CI_high = detected_meta$high,
    detected_only_p = detected_meta$p,
    detected_only_I2_percent = detected_meta$I2
  )
}))
fwrite(two_part_summary, file.path(result_dir, "04_ITGA11_program_two_part_sensitivity.tsv"), sep = "\t")

leave_one_patient_out <- rbindlist(lapply(score_types, function(score_type_value) {
  rbindlist(lapply(programs, function(mp) {
    z0 <- within_patient[score_type == score_type_value & program == mp]
    rbindlist(lapply(z0$sample_name, function(drop_sample) {
      z <- z0[sample_name != drop_sample]
      re <- meta_spearman(z$rho_all_cells, z$n_cells)
      data.table(
        score_type = score_type_value,
        program = mp,
        excluded_sample = drop_sample,
        patient_n = sum(is.finite(z$rho_all_cells)),
        equal_patient_median_rho = median(z$rho_all_cells, na.rm = TRUE),
        random_effects_rho = re$rho,
        random_effects_CI_low = re$low,
        random_effects_CI_high = re$high,
        random_effects_p_two_sided = re$p
      )
    }))
  }))
}))
fwrite(leave_one_patient_out, file.path(result_dir, "04_ITGA11_program_leave_one_patient_out.tsv"), sep = "\t")

state_patient <- main[, c(
  list(
    n_cells = .N,
    ITGA11_detection_fraction = mean(ITGA11_detected),
    median_ITGA11_log1p = median(ITGA11_log1p)
  ),
  lapply(.SD, median, na.rm = TRUE)
), by = .(sample_name, local_audit_label), .SDcols = paste0(programs, "_UCell")]
fwrite(state_patient, file.path(result_dir, "05_patient_state_program_medians.tsv"), sep = "\t")

state_summary <- state_patient[, c(
  list(
    patient_n = uniqueN(sample_name),
    median_cell_n = as.numeric(median(n_cells)),
    median_ITGA11_detection_fraction = median(ITGA11_detection_fraction),
    median_ITGA11_log1p = median(median_ITGA11_log1p)
  ),
  lapply(.SD, median, na.rm = TRUE)
), by = local_audit_label, .SDcols = paste0(programs, "_UCell")]
fwrite(state_summary, file.path(result_dir, "05_state_program_summary.tsv"), sep = "\t")

validation_design <- data.table(
  item = c(
    "primary_analysis_compartment",
    "primary_patient_threshold",
    "primary_score",
    "weighted_confirmation",
    "compositional_sensitivity",
    "primary_frozen_hypothesis",
    "zero_inflation_strategy",
    "patient_inference",
    "multiple_testing",
    "causal_scope"
  ),
  value = c(
    "fibroblast_core",
    "at least 30 fibroblast-core cells per tumor sample",
    "UCell",
    "fixed-basis RcppML NMF absolute coefficient",
    "NMF fraction",
    "MP2 positive",
    "all-cell continuous Spearman primary; detection logistic and detected-only Spearman sensitivity",
    "within-patient effects summarized across patients; cells are not treated as independent biological replicates",
    "single prespecified MP2 hypothesis",
    "independent reproduction of a frozen association pattern; no causal claim"
  )
)
fwrite(validation_design, file.path(result_dir, "00_validation_design.tsv"), sep = "\t")

session <- capture.output(sessionInfo())
writeLines(session, file.path(log_dir, "sessionInfo_patient_validation.txt"), useBytes = TRUE)
cat("Patient-level validation completed:", format(Sys.time()), "\n")
cat("Core cells:", nrow(core), "\n")
cat("Eligible samples:", length(main_samples), "\n")
cat("Eligible sample IDs:", paste(main_samples, collapse = ", "), "\n")
