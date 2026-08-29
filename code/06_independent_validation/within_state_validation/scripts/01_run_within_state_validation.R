#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20260726)

suppressPackageStartupMessages({
  library(qs)
  library(data.table)
  library(metafor)
  library(boot)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 01_run_within_state_validation.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
parent_root <- normalizePath(file.path(module_root, ".."), winslash = "/", mustWork = TRUE)
input_path <- file.path(parent_root, "objects", "CRA001160_frozen_MP_projection_matrices.qs")
result_dir <- file.path(module_root, "results")
log_dir <- file.path(module_root, "logs")
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_con <- file(file.path(log_dir, "01_within_state_validation.log"), open = "wt", encoding = "UTF-8")
sink(log_con, type = "output")
sink(log_con, type = "message")
on.exit({
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}, add = TRUE)

cat("Within-state validation started:", format(Sys.time()), "\n")
cat("Input:", input_path, "\n")
stopifnot(file.exists(input_path))
x <- qread(input_path)
dt <- as.data.table(x$cell_metadata)
core <- dt[analysis_compartment == "fibroblast_core"]

programs <- c("MP2", "MP3")
score_types <- c("UCell", "NMF_absolute", "NMF_fraction")
states <- c(
  "COL11A1-CTHRC1 matrix CAF",
  "C7-APOD fibroblast",
  "C3-IGF1 fibroblast"
)
primary_states <- states
state_short <- c(
  "COL11A1-CTHRC1 matrix CAF" = "COL11A1/CTHRC1",
  "C7-APOD fibroblast" = "C7/APOD",
  "C3-IGF1 fibroblast" = "C3/IGF1"
)
core <- core[local_audit_label %in% states]
expected_direction <- c(MP2 = 1, MP3 = -1)
hypothesis_tier <- c(
  MP2 = "primary",
  MP3 = "primary"
)

stopifnot(all(states %in% unique(as.character(core$local_audit_label))))
stopifnot(all(unlist(lapply(score_types, function(s) paste0(programs, "_", s))) %in% names(core)))
stopifnot(all(c("sample_name", "ITGA11_log1p", "ITGA11_detected") %in% names(core)))

coverage <- core[, .(
  n_cells = .N,
  n_ITGA11_detected = sum(ITGA11_detected),
  n_ITGA11_undetected = sum(!ITGA11_detected),
  ITGA11_detection_fraction = mean(ITGA11_detected),
  nonzero_ITGA11_unique_n = uniqueN(ITGA11_log1p[ITGA11_detected])
), by = .(local_audit_label, sample_name)]
coverage[, state_short := unname(state_short[as.character(local_audit_label)])]
coverage[, eligible_primary20 := n_cells >= 20 &
  n_ITGA11_detected >= 1 & n_ITGA11_undetected >= 1]
coverage[, eligible_strict30 := n_cells >= 30 &
  n_ITGA11_detected >= 3 & n_ITGA11_undetected >= 3]
coverage[, eligible_detected_only := n_ITGA11_detected >= 15 &
  nonzero_ITGA11_unique_n >= 2]
setorder(coverage, local_audit_label, -n_cells)
fwrite(coverage, file.path(result_dir, "01_patient_state_coverage.tsv"), sep = "\t")

coverage_summary <- coverage[, .(
  state_cell_n = sum(n_cells),
  patient_with_state_n = .N,
  primary20_patient_n = sum(eligible_primary20),
  strict30_patient_n = sum(eligible_strict30),
  detected_only_patient_n = sum(eligible_detected_only),
  median_cells = as.numeric(median(n_cells)),
  min_cells = min(n_cells),
  max_cells = max(n_cells),
  median_detection_fraction = median(ITGA11_detection_fraction)
), by = .(local_audit_label, state_short)]
fwrite(coverage_summary, file.path(result_dir, "01_state_coverage_summary.tsv"), sep = "\t")

safe_spearman <- function(a, b) {
  keep <- is.finite(a) & is.finite(b)
  if (sum(keep) < 4L || uniqueN(a[keep]) < 2L || uniqueN(b[keep]) < 2L) return(NA_real_)
  suppressWarnings(cor(a[keep], b[keep], method = "spearman"))
}

logistic_effect <- function(detected, score) {
  keep <- is.finite(score) & !is.na(detected)
  detected <- as.logical(detected[keep])
  score <- score[keep]
  if (length(score) < 20L || length(unique(detected)) < 2L || sd(score) == 0) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, converged = FALSE))
  }
  fit <- suppressWarnings(glm(detected ~ as.numeric(scale(score)), family = binomial()))
  sm <- summary(fit)$coefficients
  if (nrow(sm) < 2L) {
    return(list(beta = NA_real_, se = NA_real_, p = NA_real_, converged = FALSE))
  }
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

within_effects <- rbindlist(lapply(score_types, function(score_type_value) {
  rbindlist(lapply(programs, function(mp) {
    score_col <- paste0(mp, "_", score_type_value)
    core[, {
      detected_keep <- ITGA11_detected & is.finite(ITGA11_log1p) & is.finite(get(score_col))
      lg <- logistic_effect(ITGA11_detected, get(score_col))
      .(
        n_cells = .N,
        n_ITGA11_detected = sum(ITGA11_detected),
        n_ITGA11_undetected = sum(!ITGA11_detected),
        ITGA11_detection_fraction = mean(ITGA11_detected),
        nonzero_ITGA11_unique_n = uniqueN(ITGA11_log1p[ITGA11_detected]),
        rho_all_cells = safe_spearman(ITGA11_log1p, get(score_col)),
        rho_detected_only = if (sum(detected_keep) >= 4L) {
          safe_spearman(ITGA11_log1p[detected_keep], get(score_col)[detected_keep])
        } else {
          NA_real_
        },
        detection_logit_beta_per_1SD = lg$beta,
        detection_logit_se = lg$se,
        detection_logit_p = lg$p,
        detection_logit_converged = lg$converged
      )
    }, by = .(local_audit_label, sample_name)][
      , `:=`(program = mp, score_type = score_type_value)
    ]
  }))
}))
within_effects[, state_short := unname(state_short[as.character(local_audit_label)])]
within_effects[, eligible_primary20 := n_cells >= 20 &
  n_ITGA11_detected >= 1 & n_ITGA11_undetected >= 1]
within_effects[, eligible_strict30 := n_cells >= 30 &
  n_ITGA11_detected >= 3 & n_ITGA11_undetected >= 3]
within_effects[, eligible_detected_only := n_ITGA11_detected >= 15 &
  nonzero_ITGA11_unique_n >= 2]
setcolorder(
  within_effects,
  c(
    "score_type", "program", "local_audit_label", "state_short", "sample_name",
    setdiff(names(within_effects), c(
      "score_type", "program", "local_audit_label", "state_short", "sample_name"
    ))
  )
)
fwrite(within_effects, file.path(result_dir, "02_within_patient_state_effects.tsv"), sep = "\t")

bootstrap_median_ci <- function(z, R = 5000L) {
  z <- z[is.finite(z)]
  if (length(z) < 4L) return(c(low = NA_real_, high = NA_real_))
  b <- boot::boot(z, statistic = function(d, i) median(d[i]), R = R)
  ci <- suppressWarnings(boot::boot.ci(b, type = "perc"))
  if (is.null(ci$percent)) return(c(low = NA_real_, high = NA_real_))
  c(low = ci$percent[4], high = ci$percent[5])
}

meta_spearman <- function(rho, n) {
  keep <- is.finite(rho) & is.finite(n) & n > 3
  rho <- pmin(pmax(rho[keep], -0.999999), 0.999999)
  n <- n[keep]
  if (length(rho) < 3L) {
    return(list(k = length(rho), rho = NA_real_, low = NA_real_, high = NA_real_,
                p = NA_real_, I2 = NA_real_, method = NA_character_))
  }
  fit <- tryCatch(
    metafor::rma.uni(yi = atanh(rho), vi = 1 / (n - 3), method = "REML"),
    error = function(e) NULL
  )
  method <- "REML"
  if (is.null(fit)) {
    fit <- tryCatch(
      metafor::rma.uni(yi = atanh(rho), vi = 1 / (n - 3), method = "DL"),
      error = function(e) NULL
    )
    method <- "DL_fallback"
  }
  if (is.null(fit)) {
    return(list(k = length(rho), rho = NA_real_, low = NA_real_, high = NA_real_,
                p = NA_real_, I2 = NA_real_, method = "failed"))
  }
  list(
    k = fit$k,
    rho = tanh(as.numeric(fit$b)),
    low = tanh(fit$ci.lb),
    high = tanh(fit$ci.ub),
    p = fit$pval,
    I2 = fit$I2,
    method = method
  )
}

summarize_rho <- function(z, threshold_name, mp) {
  eligible_col <- if (threshold_name == "primary20") "eligible_primary20" else "eligible_strict30"
  z <- z[get(eligible_col) == TRUE & is.finite(rho_all_cells)]
  rho <- z$rho_all_cells
  n <- z$n_cells
  ci <- bootstrap_median_ci(rho)
  exp_dir <- expected_direction[[mp]]
  consistent <- if (!is.finite(exp_dir) || exp_dir == 0) {
    NA_integer_
  } else {
    sum(sign(rho) == exp_dir)
  }
  sign_p <- if (!is.finite(exp_dir) || exp_dir == 0 || length(rho) == 0L) {
    NA_real_
  } else {
    binom.test(consistent, length(rho), p = 0.5, alternative = "greater")$p.value
  }
  re <- meta_spearman(rho, n)
  data.table(
    threshold = threshold_name,
    patient_n = length(rho),
    equal_patient_median_rho = if (length(rho)) median(rho) else NA_real_,
    median_bootstrap_CI_low = ci[["low"]],
    median_bootstrap_CI_high = ci[["high"]],
    direction_consistent_patient_n = consistent,
    direction_sign_test_p = sign_p,
    random_effects_rho = re$rho,
    random_effects_CI_low = re$low,
    random_effects_CI_high = re$high,
    random_effects_p_two_sided = re$p,
    random_effects_I2_percent = re$I2,
    meta_method = re$method
  )
}

meta_summary <- rbindlist(lapply(c("primary20", "strict30"), function(threshold_name) {
  within_effects[, summarize_rho(.SD, threshold_name, .BY$program),
    by = .(score_type, program, local_audit_label, state_short)]
}))
meta_summary[, hypothesis_tier := hypothesis_tier[program]]
meta_summary[, expected_direction := expected_direction[program]]
meta_summary[, primary_state := local_audit_label %in% primary_states]
meta_summary[, primary_Holm_p := NA_real_]
for (threshold_value in c("primary20", "strict30")) {
  idx <- which(
    meta_summary$threshold == threshold_value &
      meta_summary$score_type == "UCell" &
      meta_summary$hypothesis_tier == "primary" &
      meta_summary$primary_state &
      is.finite(meta_summary$random_effects_p_two_sided)
  )
  meta_summary$primary_Holm_p[idx] <- p.adjust(
    meta_summary$random_effects_p_two_sided[idx], method = "holm"
  )
}
meta_summary[, all5_within_state_score_Holm_p := ave(
  random_effects_p_two_sided,
  threshold, score_type, local_audit_label,
  FUN = function(p) p.adjust(p, method = "holm")
)]
setorder(meta_summary, threshold, score_type, program, local_audit_label)
fwrite(meta_summary, file.path(result_dir, "03_state_meta_summary.tsv"), sep = "\t")

meta_logit <- function(beta, se) {
  keep <- is.finite(beta) & is.finite(se) & se > 0
  beta <- beta[keep]
  se <- se[keep]
  if (length(beta) < 3L) {
    return(list(k = length(beta), effect = NA_real_, low = NA_real_, high = NA_real_,
                p = NA_real_, I2 = NA_real_, method = NA_character_))
  }
  fit <- tryCatch(
    metafor::rma.uni(yi = beta, sei = se, method = "REML"),
    error = function(e) NULL
  )
  method <- "REML"
  if (is.null(fit)) {
    fit <- tryCatch(
      metafor::rma.uni(yi = beta, sei = se, method = "DL"),
      error = function(e) NULL
    )
    method <- "DL_fallback"
  }
  if (is.null(fit)) {
    return(list(k = length(beta), effect = NA_real_, low = NA_real_, high = NA_real_,
                p = NA_real_, I2 = NA_real_, method = "failed"))
  }
  list(
    k = fit$k,
    effect = as.numeric(fit$b),
    low = fit$ci.lb,
    high = fit$ci.ub,
    p = fit$pval,
    I2 = fit$I2,
    method = method
  )
}

two_part_summary <- rbindlist(lapply(c("primary20", "strict30"), function(threshold_name) {
  eligible_col <- if (threshold_name == "primary20") "eligible_primary20" else "eligible_strict30"
  within_effects[score_type == "UCell", {
    zd <- .SD[get(eligible_col) == TRUE]
    lg <- meta_logit(zd$detection_logit_beta_per_1SD, zd$detection_logit_se)
    zp <- .SD[eligible_detected_only == TRUE & is.finite(rho_detected_only)]
    pos <- meta_spearman(zp$rho_detected_only, zp$n_ITGA11_detected)
    .(
      threshold = threshold_name,
      detection_patient_n = lg$k,
      detection_logit_beta_per_1SD = lg$effect,
      detection_logit_CI_low = lg$low,
      detection_logit_CI_high = lg$high,
      detection_logit_p = lg$p,
      detection_logit_I2_percent = lg$I2,
      detection_meta_method = lg$method,
      detected_only_patient_n = pos$k,
      detected_only_random_effects_rho = pos$rho,
      detected_only_CI_low = pos$low,
      detected_only_CI_high = pos$high,
      detected_only_p = pos$p,
      detected_only_I2_percent = pos$I2,
      detected_only_meta_method = pos$method
    )
  }, by = .(program, local_audit_label, state_short)]
}))
setorder(two_part_summary, threshold, program, local_audit_label)
fwrite(two_part_summary, file.path(result_dir, "04_UCell_two_part_state_summary.tsv"), sep = "\t")

leave_one_patient_out <- rbindlist(lapply(c("primary20", "strict30"), function(threshold_name) {
  eligible_col <- if (threshold_name == "primary20") "eligible_primary20" else "eligible_strict30"
  rbindlist(lapply(score_types, function(score_type_value) {
    rbindlist(lapply(c("MP2", "MP3"), function(mp) {
      rbindlist(lapply(states, function(state_value) {
        z0 <- within_effects[
          score_type == score_type_value &
            program == mp &
            local_audit_label == state_value &
            get(eligible_col) == TRUE &
            is.finite(rho_all_cells)
        ]
        if (nrow(z0) < 4L) return(data.table())
        rbindlist(lapply(z0$sample_name, function(drop_sample) {
          z <- z0[sample_name != drop_sample]
          re <- meta_spearman(z$rho_all_cells, z$n_cells)
          data.table(
            threshold = threshold_name,
            score_type = score_type_value,
            program = mp,
            local_audit_label = state_value,
            state_short = unname(state_short[[state_value]]),
            excluded_sample = drop_sample,
            patient_n = nrow(z),
            equal_patient_median_rho = median(z$rho_all_cells),
            random_effects_rho = re$rho,
            random_effects_CI_low = re$low,
            random_effects_CI_high = re$high,
            random_effects_p_two_sided = re$p,
            meta_method = re$method
          )
        }))
      }))
    }))
  }))
}))
fwrite(leave_one_patient_out, file.path(result_dir, "05_primary_program_leave_one_patient_out.tsv"), sep = "\t")

analysis_definition <- data.table(
  item = c(
    "question",
    "primary_unit",
    "primary_threshold",
    "strict_threshold",
    "primary_score",
    "weighted_confirmation",
    "compositional_sensitivity",
    "primary_hypotheses",
    "analysis_states",
    "two_part_strategy",
    "technical_depth_adjustment",
    "causal_scope"
  ),
  value = c(
    "Does the ITGA11-program association persist within locally curated fibroblast states?",
    "tumor sample/patient within fibroblast state",
    "at least 20 cells with both ITGA11-detected and undetected cells",
    "at least 30 cells and at least 3 detected plus 3 undetected cells",
    "UCell",
    "fixed-basis NMF absolute coefficient",
    "NMF fraction",
    "MP2 positive; MP3 negative",
    paste(primary_states, collapse = "; "),
    "all-cell continuous Spearman primary; detection logistic and detected-only Spearman sensitivity",
    "not performed in this module; planned as the next separate analysis",
    "association after state stratification; no causal inference"
  )
)
fwrite(analysis_definition, file.path(result_dir, "00_analysis_definition.tsv"), sep = "\t")

writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo.txt"), useBytes = TRUE)
cat("Within-state validation completed:", format(Sys.time()), "\n")
cat("Fibroblast-core cells:", nrow(core), "\n")
print(coverage_summary)
