# Runtime/package versions and all frozen parameters are recorded in config/analysis_config.R.
suppressPackageStartupMessages({
  library(qs)
  library(Seurat)
  library(Matrix)
  library(data.table)
  library(decoupleR)
  library(ggplot2)
})

options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg) != 1L) {
  stop("Run this file with Rscript.")
}
script_file <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
module_dir <- normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = TRUE)
input_dir <- file.path(module_dir, "inputs")
object_dir <- file.path(module_dir, "objects")
result_dir <- file.path(module_dir, "results")
figure_dir <- file.path(module_dir, "figures")
log_dir <- file.path(module_dir, "logs")
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
source(file.path(module_dir,"config","analysis_config.R"),encoding="UTF-8")
set.seed(analysis_seed)

required_files <- c(
  gse_file, cra_file, hwm4_signature_file, mp_gene_file,
  progeny_file, collectri_file
)
if (any(!file.exists(required_files))) {
  stop("Missing required inputs: ", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

message("[1/8] Loading frozen objects, signatures, and prior-knowledge networks")
gse <- qread(gse_file)
cra <- qread(cra_file)

hwm4_genes <- fread(hwm4_signature_file)[module == "HWM4", unique(gene_name)]
mp2_genes <- fread(mp_gene_file)[metaprogram == "MP2", unique(gene)]
if (length(hwm4_genes) != 50L) {
  stop("Expected 50 frozen HWM4 UCell genes; observed ", length(hwm4_genes))
}
if (length(mp2_genes) < 20L) {
  stop("Unexpectedly small frozen MP2 program: ", length(mp2_genes))
}
if ("ITGA11" %in% hwm4_genes || "ITGA11" %in% mp2_genes) {
  stop("ITGA11 must be excluded from frozen HWM4 and MP2 scoring genes.")
}

progeny <- fread(progeny_file)
collectri <- fread(collectri_file)
setnames(progeny, intersect("weight", names(progeny)), "mor")
progeny <- unique(progeny[, .(source, target, mor = as.numeric(mor))])
collectri <- unique(collectri[, .(source, target, mor = as.numeric(mor))])

if (!all(c("source", "target", "mor") %in% names(progeny)) ||
    !all(c("source", "target", "mor") %in% names(collectri))) {
  stop("Invalid network schema.")
}

get_rna_data <- function(obj) {
  mat <- GetAssayData(obj, assay = "RNA", layer = "data")
  if (!inherits(mat, "Matrix")) {
    mat <- as(mat, "dgCMatrix")
  }
  mat
}

prepare_metadata <- function(obj, cohort) {
  md <- as.data.table(obj[[]], keep.rownames = "cell_id")
  required <- c("cell_id", "sample_name", "nCount_RNA", "nFeature_RNA", "HWM4_UCell")
  if (!all(required %in% names(md))) {
    stop(cohort, " metadata lacks: ", paste(setdiff(required, names(md)), collapse = ", "))
  }
  if (cohort == "GSE212966") {
    required2 <- c("ITGA11_network_log1p", "MP2_frozen_UCell")
    if (!all(required2 %in% names(md))) {
      stop(cohort, " metadata lacks: ", paste(setdiff(required2, names(md)), collapse = ", "))
    }
    md[, `:=`(
      ITGA11 = as.numeric(ITGA11_network_log1p),
      HWM4 = as.numeric(HWM4_UCell),
      MP2 = as.numeric(MP2_frozen_UCell)
    )]
  } else {
    required2 <- c("ITGA11_log1p", "MP2_UCell")
    if (!all(required2 %in% names(md))) {
      stop(cohort, " metadata lacks: ", paste(setdiff(required2, names(md)), collapse = ", "))
    }
    md[, `:=`(
      ITGA11 = as.numeric(ITGA11_log1p),
      HWM4 = as.numeric(HWM4_UCell),
      MP2 = as.numeric(MP2_UCell)
    )]
  }
  md[, cohort := cohort]
  md[, .(
    cohort, cell_id, sample_name,
    nCount_RNA = as.numeric(nCount_RNA),
    nFeature_RNA = as.numeric(nFeature_RNA),
    ITGA11, HWM4, MP2
  )]
}

gse_md <- prepare_metadata(gse, "GSE212966")
cra_md <- prepare_metadata(cra, "CRA001160")
gse_expr <- get_rna_data(gse)
cra_expr <- get_rna_data(cra)
rm(gse, cra)
invisible(gc())

if (!identical(colnames(gse_expr), gse_md$cell_id)) {
  gse_md <- gse_md[match(colnames(gse_expr), cell_id)]
}
if (!identical(colnames(cra_expr), cra_md$cell_id)) {
  cra_md <- cra_md[match(colnames(cra_expr), cell_id)]
}
stopifnot(
  identical(colnames(gse_expr), gse_md$cell_id),
  identical(colnames(cra_expr), cra_md$cell_id)
)

sample_qc <- rbindlist(list(
  gse_md[, .(
    n_cells = .N,
    ITGA11_detected_fraction = mean(ITGA11 > 0),
    median_ITGA11 = median(ITGA11)
  ), by = .(cohort, sample_name)],
  cra_md[, .(
    n_cells = .N,
    ITGA11_detected_fraction = mean(ITGA11 > 0),
    median_ITGA11 = median(ITGA11)
  ), by = .(cohort, sample_name)]
))
sample_qc[, eligible_for_patient_association := n_cells >= minimum_cells_per_patient]
fwrite(sample_qc, file.path(result_dir, "01_sample_QC.tsv"), sep = "\t")

exclusion_sets <- list(
  ITGA11 = "ITGA11",
  HWM4 = unique(c("ITGA11", hwm4_genes)),
  MP2 = unique(c("ITGA11", mp2_genes))
)

exclusion_manifest <- rbindlist(lapply(names(exclusion_sets), function(outcome) {
  data.table(outcome = outcome, excluded_gene = exclusion_sets[[outcome]])
}))
fwrite(exclusion_manifest, file.path(result_dir, "02_outcome_specific_excluded_genes.tsv"), sep = "\t")

run_activity <- function(expr, network, method, excluded, minsize, label) {
  net <- copy(network)
  net <- net[!target %in% excluded & target %in% rownames(expr)]
  counts <- net[, .(n_targets = uniqueN(target)), by = source]
  keep <- counts[n_targets >= minsize, source]
  net <- net[source %in% keep]
  counts <- counts[source %in% keep][order(source)]
  genes <- unique(net$target)
  dense <- as.matrix(expr[genes, , drop = FALSE])
  result <- if (method == "mlm") {
    decoupleR::run_mlm(
      mat = dense,
      network = net,
      .source = source,
      .target = target,
      .mor = mor,
      minsize = minsize
    )
  } else if (method == "ulm") {
    decoupleR::run_ulm(
      mat = dense,
      network = net,
      .source = source,
      .target = target,
      .mor = mor,
      minsize = minsize
    )
  } else {
    stop("Unsupported method: ", method)
  }
  activity <- dcast(
    as.data.table(result),
    source ~ condition,
    value.var = "score"
  )
  rn <- activity$source
  activity[, source := NULL]
  activity <- as.matrix(activity)
  rownames(activity) <- rn
  activity <- activity[, colnames(expr), drop = FALSE]
  if (any(!is.finite(activity))) {
    stop("Non-finite activity values in ", label)
  }
  rm(dense, result)
  invisible(gc())
  list(
    activity = activity,
    target_counts = counts,
    n_edges = nrow(net),
    n_targets = uniqueN(net$target),
    n_ITGA11_edges = sum(net$target == "ITGA11"),
    n_excluded_edges_remaining = sum(net$target %in% excluded),
    label = label,
    method = method
  )
}

message("[2/8] Inferring outcome-specific PROGENy and CollecTRI activities")
cohorts <- list(
  GSE212966 = list(expr = gse_expr, metadata = gse_md),
  CRA001160 = list(expr = cra_expr, metadata = cra_md)
)
activity_store <- list()
network_qc <- list()
target_count_qc <- list()

for (cohort in names(cohorts)) {
  activity_store[[cohort]] <- list()
  expr <- cohorts[[cohort]]$expr
  for (outcome in names(exclusion_sets)) {
    excluded <- exclusion_sets[[outcome]]
    message("  ", cohort, " / ", outcome, " / PROGENy MLM")
    p <- run_activity(
      expr, progeny, method = "mlm", excluded = excluded,
      minsize = network_minsize, label = paste(cohort, outcome, "PROGENy MLM")
    )
    message("  ", cohort, " / ", outcome, " / CollecTRI ULM")
    ctri <- run_activity(
      expr, collectri, method = "ulm", excluded = excluded,
      minsize = network_minsize, label = paste(cohort, outcome, "CollecTRI ULM")
    )
    activity_store[[cohort]][[outcome]] <- list(PROGENy = p, CollecTRI = ctri)
    network_qc[[length(network_qc) + 1L]] <- rbindlist(list(
      data.table(
        cohort, outcome, network = "PROGENy", method = "mlm",
        n_regulators = nrow(p$activity), n_cells = ncol(p$activity),
        n_edges = p$n_edges, n_unique_targets = p$n_targets,
        ITGA11_edges_remaining = p$n_ITGA11_edges,
        excluded_edges_remaining = p$n_excluded_edges_remaining,
        all_scores_finite = all(is.finite(p$activity))
      ),
      data.table(
        cohort, outcome, network = "CollecTRI", method = "ulm",
        n_regulators = nrow(ctri$activity), n_cells = ncol(ctri$activity),
        n_edges = ctri$n_edges, n_unique_targets = ctri$n_targets,
        ITGA11_edges_remaining = ctri$n_ITGA11_edges,
        excluded_edges_remaining = ctri$n_excluded_edges_remaining,
        all_scores_finite = all(is.finite(ctri$activity))
      )
    ))
    target_count_qc[[length(target_count_qc) + 1L]] <- rbindlist(list(
      copy(p$target_counts)[, `:=`(cohort = cohort, outcome = outcome, network = "PROGENy", method = "mlm")],
      copy(ctri$target_counts)[, `:=`(cohort = cohort, outcome = outcome, network = "CollecTRI", method = "ulm")]
    ), fill = TRUE)
  }
}

network_qc <- rbindlist(network_qc)
target_count_qc <- rbindlist(target_count_qc)
setcolorder(target_count_qc, c("cohort", "outcome", "network", "method", "source", "n_targets"))
fwrite(network_qc, file.path(result_dir, "03_activity_network_QC.tsv"), sep = "\t")
fwrite(target_count_qc, file.path(result_dir, "04_regulator_effective_target_counts.tsv"), sep = "\t")

qsave(
  list(
    activities = activity_store,
    metadata = list(GSE212966 = gse_md, CRA001160 = cra_md),
    exclusion_sets = exclusion_sets,
    signatures = list(HWM4 = hwm4_genes, MP2 = mp2_genes),
    networks = list(PROGENy = progeny, CollecTRI = collectri),
    definitions = list(
      PROGENy = "decoupleR MLM on log-normalized RNA data; human top500 footprint network",
      CollecTRI = "decoupleR ULM on log-normalized RNA data; human CollecTRI network",
      leakage_control = "For each outcome, ITGA11 and the genes used to score that outcome were removed from footprint targets before activity inference."
    )
  ),
  file.path(object_dir, "01_cross_cohort_outcome_specific_activities.qs"),
  preset = "high"
)

rm(gse_expr, cra_expr)
invisible(gc())

rank_residuals <- function(x, covariates) {
  rx <- rank(x, ties.method = "average", na.last = "keep")
  z <- cbind(
    1,
    apply(covariates, 2, function(v) rank(v, ties.method = "average", na.last = "keep"))
  )
  keep <- is.finite(rx) & apply(z, 1, function(v) all(is.finite(v)))
  out <- rep(NA_real_, length(rx))
  if (sum(keep) < ncol(z) + 3L || sd(rx[keep]) == 0) {
    return(out)
  }
  fit <- lm.fit(x = z[keep, , drop = FALSE], y = rx[keep])
  out[keep] <- fit$residuals
  out
}

partial_rank_cor <- function(x, y, ncount, nfeature) {
  covariates <- cbind(log1p(ncount), log1p(nfeature))
  xr <- rank_residuals(x, covariates)
  yr <- rank_residuals(y, covariates)
  keep <- is.finite(xr) & is.finite(yr)
  if (sum(keep) < 10L || sd(xr[keep]) == 0 || sd(yr[keep]) == 0) {
    return(NA_real_)
  }
  cor(xr[keep], yr[keep], method = "pearson")
}

sign_test_two_sided <- function(n_pos, n_total) {
  if (n_total <= 0L) return(NA_real_)
  binom.test(n_pos, n_total, p = 0.5, alternative = "two.sided")$p.value
}

loo_range <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 3L) return(c(NA_real_, NA_real_))
  vals <- vapply(seq_along(x), function(i) median(x[-i]), numeric(1))
  range(vals)
}

message("[3/8] Computing within-patient raw and depth/complexity-adjusted associations")
patient_rows <- list()
for (cohort in names(activity_store)) {
  md <- cohorts[[cohort]]$metadata

  eligible_samples <- sample_qc[
    sample_qc$cohort == cohort & sample_qc$eligible_for_patient_association == TRUE,
    sample_name
  ]
  for (outcome in names(activity_store[[cohort]])) {
    y_all <- md[[outcome]]
    for (network in names(activity_store[[cohort]][[outcome]])) {
      entry <- activity_store[[cohort]][[outcome]][[network]]
      act <- entry$activity
      common_cells <- intersect(colnames(act), md$cell_id)
      md2 <- md[match(common_cells, cell_id)]
      y <- md2[[outcome]]
      for (sample in eligible_samples) {
        idx <- which(md2$sample_name == sample)
        if (length(idx) < 20L) next
        for (source in rownames(act)) {
          x <- act[source, idx]
          patient_rows[[length(patient_rows) + 1L]] <- data.table(
            cohort = cohort,
            outcome = outcome,
            network = network,
            method = entry$method,
            source = source,
            sample_name = sample,
            n_cells = length(idx),
            rho_raw = suppressWarnings(cor(x, y[idx], method = "spearman")),
            rho_partial = partial_rank_cor(
              x, y[idx],
              md2$nCount_RNA[idx],
              md2$nFeature_RNA[idx]
            )
          )
        }
      }
    }
  }
}
patient_assoc <- rbindlist(patient_rows, fill = TRUE)
fwrite(
  patient_assoc,
  file.path(result_dir, "05_patient_specific_activity_associations.tsv.gz"),
  sep = "\t"
)

message("[4/8] Summarizing effects at the patient level")
summary_assoc <- patient_assoc[, {
  vals <- rho_partial[is.finite(rho_partial)]
  raw_vals <- rho_raw[is.finite(rho_raw)]
  lr <- loo_range(vals)
  n_pos <- sum(vals > 0)
  n_neg <- sum(vals < 0)
  list(
    n_patients = length(vals),
    median_rho_partial = median(vals),
    q1_rho_partial = quantile(vals, 0.25),
    q3_rho_partial = quantile(vals, 0.75),
    n_positive = n_pos,
    n_negative = n_neg,
    sign_test_p = sign_test_two_sided(n_pos, length(vals)),
    wilcoxon_signed_rank_p = if (length(vals) >= 3L) {
      suppressWarnings(wilcox.test(vals, mu = 0, exact = FALSE)$p.value)
    } else NA_real_,
    loo_median_min = lr[1],
    loo_median_max = lr[2],
    median_rho_raw = median(raw_vals)
  )
}, by = .(cohort, outcome, network, method, source)]
summary_assoc[, BH_within_cohort_network_outcome := p.adjust(
  wilcoxon_signed_rank_p, method = "BH"
), by = .(cohort, network, outcome)]
summary_assoc <- merge(
  summary_assoc,
  target_count_qc[, .(cohort, outcome, network, method, source, n_targets)],
  by = c("cohort", "outcome", "network", "method", "source"),
  all.x = TRUE
)
fwrite(summary_assoc, file.path(result_dir, "06_patient_level_association_summary.tsv"), sep = "\t")

wide_summary <- dcast(
  summary_assoc,
  cohort + network + source ~ outcome,
  value.var = c(
    "median_rho_partial", "n_positive", "n_negative",
    "sign_test_p", "BH_within_cohort_network_outcome", "n_targets"
  )
)
fwrite(wide_summary, file.path(result_dir, "07_cross_outcome_regulator_summary.tsv"), sep = "\t")

message("[5/8] Freezing prior candidates and evaluating HWM4 compatibility")
candidate_registry <- data.table(
  network = c(
    "PROGENy", "PROGENy", "PROGENy",
    "CollecTRI", "CollecTRI", "CollecTRI", "CollecTRI"
  ),
  source = c(
    "TGFb", "PI3K", "MAPK",
    "SMAD3", "KLF5", "SMAD2", "SP1"
  ),
  candidate_role = c(
    "prior_positive_pathway", "prior_positive_pathway", "prior_opposing_state_control",
    "prior_positive_TF", "prior_positive_TF",
    "literature_anchored_TF", "literature_anchored_TF"
  ),
  validation_priority = c(
    "primary", "secondary", "contrast",
    "primary", "secondary", "primary_literature", "primary_literature"
  )
)

candidate_grid <- candidate_registry[, .(
  cohort = c("GSE212966", "CRA001160")
), by = .(network, source, candidate_role, validation_priority)]
candidate_summary <- merge(
  candidate_grid,
  summary_assoc,
  by = c("cohort", "network", "source"),
  all.x = TRUE,
  allow.cartesian = TRUE
)
setorder(candidate_summary, network, source, cohort, outcome)
fwrite(candidate_summary, file.path(result_dir, "08_frozen_candidate_associations_long.tsv"), sep = "\t")

candidate_wide <- dcast(
  candidate_summary,
  network + source + candidate_role + validation_priority + cohort ~ outcome,
  value.var = c("median_rho_partial", "n_positive", "n_negative", "n_patients", "n_targets")
)
candidate_wide[, all_three_positive := (
  median_rho_partial_ITGA11 > 0 &
    median_rho_partial_HWM4 > 0 &
    median_rho_partial_MP2 > 0
)]
candidate_wide[, all_three_negative := (
  median_rho_partial_ITGA11 < 0 &
    median_rho_partial_HWM4 < 0 &
    median_rho_partial_MP2 < 0
)]
candidate_wide[, majority_direction_all_three := fifelse(
  all_three_positive,
  n_positive_ITGA11 >= ceiling(n_patients_ITGA11 * 0.7) &
    n_positive_HWM4 >= ceiling(n_patients_HWM4 * 0.7) &
    n_positive_MP2 >= ceiling(n_patients_MP2 * 0.7),
  fifelse(
    all_three_negative,
    n_negative_ITGA11 >= ceiling(n_patients_ITGA11 * 0.7) &
      n_negative_HWM4 >= ceiling(n_patients_HWM4 * 0.7) &
      n_negative_MP2 >= ceiling(n_patients_MP2 * 0.7),
    FALSE
  )
)]
fwrite(candidate_wide, file.path(result_dir, "09_frozen_candidate_cross_cohort_summary.tsv"), sep = "\t")

discovery_screen <- wide_summary[cohort == "GSE212966"]
discovery_screen[, mean_state_rho := rowMeans(cbind(
  median_rho_partial_ITGA11,
  median_rho_partial_HWM4,
  median_rho_partial_MP2
), na.rm = TRUE)]
discovery_screen[, min_state_rho := pmin(
  median_rho_partial_ITGA11,
  median_rho_partial_HWM4,
  median_rho_partial_MP2,
  na.rm = TRUE
)]
discovery_screen[, positive_state_concordance := (
  n_positive_ITGA11 >= 5 &
    n_positive_HWM4 >= 5 &
    n_positive_MP2 >= 5
)]
discovery_screen <- merge(
  discovery_screen,
  candidate_registry,
  by = c("network", "source"),
  all.x = TRUE
)
discovery_screen[, prior_candidate := !is.na(candidate_role)]
setorder(discovery_screen, -positive_state_concordance, -mean_state_rho)
fwrite(discovery_screen, file.path(result_dir, "10_GSE_HWM4_aligned_regulator_screen.tsv"), sep = "\t")

message("[6/8] Comparing discovery and validation directions")
replication <- dcast(
  candidate_summary,
  network + source + candidate_role + validation_priority + outcome ~ cohort,
  value.var = c("median_rho_partial", "n_positive", "n_negative", "n_patients")
)
replication[, discovery_direction := sign(median_rho_partial_GSE212966)]
replication[, validation_direction := sign(median_rho_partial_CRA001160)]
replication[, same_direction := discovery_direction == validation_direction]
replication[, CRA_majority_in_discovery_direction := fifelse(
  discovery_direction > 0,
  n_positive_CRA001160 >= ceiling(0.7 * n_patients_CRA001160),
  n_negative_CRA001160 >= ceiling(0.7 * n_patients_CRA001160)
)]
replication[, positive_in_both_cohorts := (
  median_rho_partial_GSE212966 > 0 & median_rho_partial_CRA001160 > 0
)]
replication[, directionally_replicated := same_direction & CRA_majority_in_discovery_direction]
fwrite(replication, file.path(result_dir, "11_frozen_candidate_replication_by_outcome.tsv"), sep = "\t")

candidate_verdict <- replication[, .(
  n_outcomes_same_direction = sum(same_direction, na.rm = TRUE),
  n_outcomes_directionally_replicated = sum(directionally_replicated, na.rm = TRUE),
  n_outcomes_positive_in_both = sum(positive_in_both_cohorts, na.rm = TRUE),
  full_positive_state_replicated = all(positive_in_both_cohorts & directionally_replicated),
  ITGA11_positive_replicated = (
    positive_in_both_cohorts[outcome == "ITGA11"][1] &
      directionally_replicated[outcome == "ITGA11"][1]
  ),
  HWM4_positive_replicated = (
    positive_in_both_cohorts[outcome == "HWM4"][1] &
      directionally_replicated[outcome == "HWM4"][1]
  ),
  MP2_positive_replicated = (
    positive_in_both_cohorts[outcome == "MP2"][1] &
      directionally_replicated[outcome == "MP2"][1]
  )
), by = .(network, source, candidate_role, validation_priority)]
candidate_verdict[, evidence_class := fifelse(
  candidate_role == "prior_opposing_state_control",
  fifelse(
    n_outcomes_directionally_replicated >= 2,
    "opposing_pattern_partial_support",
    "opposing_pattern_not_consistently_replicated"
  ),
  fifelse(
    full_positive_state_replicated,
    "cross_cohort_full_positive_state_support",
    fifelse(
      ITGA11_positive_replicated,
      "cross_cohort_ITGA11_positive_partial_state_support",
      "not_replicated_for_positive_ITGA11_relation"
    )
  )
)]
fwrite(candidate_verdict, file.path(result_dir, "12_frozen_candidate_evidence_verdict.tsv"), sep = "\t")

qsave(
  list(
    patient_associations = patient_assoc,
    summaries = summary_assoc,
    candidate_registry = candidate_registry,
    candidate_replication = replication,
    candidate_verdict = candidate_verdict,
    discovery_screen = discovery_screen
  ),
  file.path(object_dir, "02_cross_cohort_upstream_associations.qs"),
  preset = "high"
)

message("[7/8] Creating publication-oriented figures")
plot_candidates <- candidate_summary[
  source %in% candidate_registry[validation_priority %in% c(
    "primary", "secondary", "primary_literature", "contrast"
  ), source]
]
plot_candidates[, cohort_label := fifelse(
  cohort == "GSE212966", "GSE212966 discovery", "CRA001160 validation"
)]
plot_candidates[, outcome := factor(outcome, levels = c("ITGA11", "HWM4", "MP2"))]
plot_candidates[, source := factor(
  source,
  levels = rev(c("TGFb", "PI3K", "MAPK", "SMAD3", "SMAD2", "SP1", "KLF5"))
)]
plot_candidates[, direction_label := sprintf(
  "%.2f (%d/%d +)",
  median_rho_partial, n_positive, n_patients
)]

p1 <- ggplot(plot_candidates, aes(x = outcome, y = source, fill = median_rho_partial)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", median_rho_partial)), size = 3.2) +
  facet_wrap(~ cohort_label, ncol = 2) +
  scale_fill_gradient2(
    low = "#2C7BB6", mid = "white", high = "#D7191C",
    midpoint = 0, limits = c(-0.5, 0.5), oob = scales::squish
  ) +
  labs(
    title = "Frozen upstream candidates across discovery and validation cohorts",
    subtitle = "Median within-patient partial Spearman rho; outcome-specific footprint genes were removed",
    x = NULL, y = NULL, fill = "Median rho"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold")
  )
ggsave(
  file.path(figure_dir, "Figure_1_candidate_cross_cohort_heatmap.png"),
  p1, width = 11, height = 6.5, dpi = 320, bg = "white"
)
fwrite(plot_candidates, file.path(result_dir, "13_Figure_1_source.tsv"), sep = "\t")

primary_sources <- c("TGFb", "SMAD3", "PI3K", "KLF5")
forest_data <- candidate_summary[
  source %in% primary_sources & outcome %in% c("ITGA11", "HWM4", "MP2")
]
forest_data[, cohort_label := fifelse(
  cohort == "GSE212966", "GSE212966", "CRA001160"
)]
forest_data[, endpoint := factor(outcome, levels = c("ITGA11", "HWM4", "MP2"))]
forest_data[, source := factor(source, levels = primary_sources)]

p2 <- ggplot(
  forest_data,
  aes(
    x = median_rho_partial, y = source,
    xmin = q1_rho_partial, xmax = q3_rho_partial,
    color = cohort_label, shape = cohort_label
  )
) +
  geom_vline(xintercept = 0, color = "grey60", linewidth = 0.5) +
  geom_errorbarh(height = 0.18, position = position_dodge(width = 0.45)) +
  geom_point(size = 2.6, position = position_dodge(width = 0.45)) +
  facet_wrap(~ endpoint, nrow = 1) +
  scale_color_manual(values = c("GSE212966" = "#1B6CA8", "CRA001160" = "#D95F02")) +
  labs(
    title = "Patient-level effect sizes for primary upstream candidates",
    subtitle = "Points are median patient-specific partial rho; bars are patient IQR",
    x = "Partial Spearman rho", y = NULL, color = "Cohort", shape = "Cohort"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )
ggsave(
  file.path(figure_dir, "Figure_2_primary_candidate_effects.png"),
  p2, width = 11, height = 5.8, dpi = 320, bg = "white"
)
fwrite(forest_data, file.path(result_dir, "14_Figure_2_source.tsv"), sep = "\t")

patient_plot <- patient_assoc[
  (network == "PROGENy" & source %in% c("TGFb", "PI3K")) |
    (network == "CollecTRI" & source %in% c("SMAD3", "KLF5"))
]
patient_plot <- merge(
  patient_plot,
  candidate_registry[, .(network, source, validation_priority)],
  by = c("network", "source"),
  all.x = TRUE
)
patient_plot[, outcome := factor(outcome, levels = c("ITGA11", "HWM4", "MP2"))]
p3 <- ggplot(
  patient_plot,
  aes(x = sample_name, y = rho_partial, color = cohort, group = cohort)
) +
  geom_hline(yintercept = 0, color = "grey65", linewidth = 0.45) +
  geom_point(size = 1.8, alpha = 0.9) +
  facet_grid(source ~ outcome, scales = "free_x", space = "free_x") +
  scale_color_manual(values = c("GSE212966" = "#1B6CA8", "CRA001160" = "#D95F02")) +
  labs(
    title = "Patient-specific direction consistency",
    subtitle = "Each point is one biological sample; no cell-level p-value is used",
    x = "Patient/sample", y = "Partial Spearman rho", color = "Cohort"
  ) +
  theme_minimal(base_size = 9) +
  theme(
    axis.text.x = element_text(angle = 60, hjust = 1, vjust = 1),
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    legend.position = "bottom"
  )
ggsave(
  file.path(figure_dir, "Figure_3_patient_specific_consistency.png"),
  p3, width = 14, height = 9.5, dpi = 320, bg = "white"
)
fwrite(patient_plot, file.path(result_dir, "15_Figure_3_source.tsv"), sep = "\t")

message("[8/8] Writing automated checks and session information")
checks <- data.table(
  check = c(
    "GSE cell count is 3616",
    "GSE has 6 eligible patients",
    "CRA has 10 eligible patients",
    "HWM4 signature contains 50 genes and excludes ITGA11",
    "MP2 signature excludes ITGA11",
    "All activity matrices are finite",
    "No ITGA11 target edge remains",
    "No outcome scoring-gene edge remains",
    "All three figures exist"
  ),
  passed = c(
    nrow(gse_md) == 3616L,
    sample_qc[cohort == "GSE212966" & eligible_for_patient_association == TRUE, .N] == 6L,
    sample_qc[cohort == "CRA001160" & eligible_for_patient_association == TRUE, .N] == 10L,
    length(hwm4_genes) == 50L && !"ITGA11" %in% hwm4_genes,
    !"ITGA11" %in% mp2_genes,
    all(network_qc$all_scores_finite),
    all(network_qc$ITGA11_edges_remaining == 0L),
    all(network_qc$excluded_edges_remaining == 0L),
    all(file.exists(file.path(figure_dir, c(
      "Figure_1_candidate_cross_cohort_heatmap.png",
      "Figure_2_primary_candidate_effects.png",
      "Figure_3_patient_specific_consistency.png"
    ))))
  )
)
fwrite(checks, file.path(result_dir, "99_validation_checks.tsv"), sep = "\t")
if (!all(checks$passed)) {
  stop("One or more validation checks failed.")
}

capture.output(sessionInfo(), file = file.path(result_dir, "99_sessionInfo.txt"))
package_versions <- data.table(
  package = c("R", "Seurat", "Matrix", "data.table", "decoupleR", "qs", "ggplot2"),
  version = c(
    as.character(getRversion()),
    as.character(packageVersion("Seurat")),
    as.character(packageVersion("Matrix")),
    as.character(packageVersion("data.table")),
    as.character(packageVersion("decoupleR")),
    as.character(packageVersion("qs")),
    as.character(packageVersion("ggplot2"))
  )
)
fwrite(package_versions, file.path(result_dir, "00_package_versions.tsv"), sep = "\t")

manifest_files <- list.files(module_dir, recursive = TRUE, full.names = TRUE)
manifest_files <- manifest_files[file.info(manifest_files)$isdir == FALSE]
manifest <- data.table(
  relative_path = substring(
    normalizePath(manifest_files, winslash = "/", mustWork = TRUE),
    nchar(normalizePath(module_dir, winslash = "/", mustWork = TRUE)) + 2L
  ),
  size_bytes = file.info(manifest_files)$size,
  modified_time = as.character(file.info(manifest_files)$mtime)
)
fwrite(manifest, file.path(result_dir, "98_file_manifest.tsv"), sep = "\t")

message("Completed successfully: ", module_dir)
