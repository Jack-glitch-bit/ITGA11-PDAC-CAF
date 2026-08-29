# Runtime/package versions and all frozen parameters are recorded in config/analysis_config.R.
options(stringsAsFactors = FALSE)
script_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
script_path <- normalizePath(sub("^--file=","",script_arg),winslash="/",mustWork=TRUE)
root <- dirname(dirname(script_path))
source(file.path(root,"config","analysis_config.R"),encoding="UTF-8")
source(file.path(root,"scripts","00_helpers.R"),encoding="UTF-8")

paths <- list(
  raw = cra_raw_path,
  tumor_labels = cra_tumor_labels_path,
  hwm = hwm_signature_path,
  nmf = nmf_weights_path
)
stopifnot(all(file.exists(unlist(paths))))

hwm <- fread(paths$hwm)
nmf <- fread(paths$nmf)
signatures <- list(
  HWM4 = hwm[module == "HWM4" & rank <= 50, unique(gene_name)],
  MP2 = nmf[metaprogram == "MP2" & rank <= 50, unique(gene)]
)
signatures <- lapply(signatures, function(x) setdiff(x, "ITGA11"))

prepare_variant_object <- function(min_cells, cap_per_sample = Inf, tag) {
  cache <- file.path(root, "objects", paste0("CRA_", tag, "_preprocessed.qs"))
  if (file.exists(cache) && Sys.getenv("MILOR_FORCE_RECOMPUTE") != "1") {
    message("Loading cached object: ", tag)
    return(qs::qread(cache))
  }
  raw_obj <- qs::qread(paths$raw)
  md <- as.data.table(raw_obj@meta.data, keep.rownames = "barcode")
  stopifnot(all(md$barcode == md$cell_id))
  md[, barcode := NULL]
  candidate <- md[
    published_broad_type == "fibroblast" &
      scDblFinder_class == "singlet" &
      low_quality_flag == FALSE &
      UCell_lineage_winner == "Fibroblast_ECM"
  ]
  eligible <- candidate[, .N, by = sample_name][N >= min_cells, sample_name]
  candidate <- candidate[sample_name %in% eligible]
  if (is.finite(cap_per_sample)) {
    set.seed(20260727)
    candidate <- candidate[
      ,
      .SD[sample.int(.N, min(.N, cap_per_sample))],
      by = sample_name
    ]
  }
  tumor_obj <- qs::qread(paths$tumor_labels)
  tumor_md <- as.data.table(tumor_obj@meta.data, keep.rownames = "barcode")
  label_map <- tumor_md[, .(
    cell_id = barcode,
    local_audit_label = as.character(local_audit_label)
  )]
  candidate <- merge(
    candidate,
    label_map,
    by = "cell_id",
    all.x = TRUE,
    sort = FALSE
  )
  candidate[condition == "N", local_audit_label := NA_character_]
  setorder(candidate, condition, sample_name, cell_id)
  counts <- LayerData(raw_obj[["RNA"]], layer = "counts")[
    ,
    candidate$cell_id,
    drop = FALSE
  ]
  metadata <- as.data.frame(candidate)
  rownames(metadata) <- metadata$cell_id
  metadata <- metadata[colnames(counts), , drop = FALSE]
  metadata$condition <- factor(metadata$condition, levels = c("N", "T"))
  pre <- preprocess_for_milo(
    counts = counts,
    metadata = metadata,
    signatures = signatures,
    batch_var = "sample_name",
    nfeatures = 3000,
    npcs = 30
  )
  qs::qsave(pre$object, cache, preset = "high")
  rm(raw_obj, tumor_obj)
  gc()
  pre$object
}

run_variant <- function(obj, tag, k, prop, min_cells, cap_per_sample = Inf) {
  da_file <- file.path(root, "results", paste0("CRA_sensitivity_", tag, "_DA.tsv"))
  if (file.exists(da_file) && Sys.getenv("MILOR_FORCE_RECOMPUTE") != "1") {
    message("Loading cached DA result: ", tag)
    da <- fread(da_file)
  } else {
    message("Running CRA001160 sensitivity: ", tag)
    fit <- run_milo_model(
      obj = obj,
      design_formula = ~ condition,
      design_columns = c("sample_name", "condition"),
      condition_col = "condition",
      condition_reference = "N",
      k = k,
      d = 30,
      prop = prop
    )
    da <- annotate_milo_neighborhoods(fit$milo, fit$da)
    fwrite(da, da_file, sep = "\t")
    rm(fit)
    gc()
  }
  summary <- summarize_da(da, "CRA001160", tag)
  summary[, `:=`(
    min_cells_per_sample = min_cells,
    cap_per_sample = ifelse(is.finite(cap_per_sample), cap_per_sample, NA_real_),
    k = k,
    d = 30,
    prop = prop,
    samples_normal = uniqueN(obj$sample_name[obj$condition == "N"]),
    samples_tumor = uniqueN(obj$sample_name[obj$condition == "T"]),
    cells_normal = sum(obj$condition == "N"),
    cells_tumor = sum(obj$condition == "T")
  )]
  relation <- score_da_feature_relation(da, "CRA001160", tag)
  relation[, BH_FDR := p.adjust(nominal_p, method = "BH")]
  list(summary = summary, relation = relation)
}

primary_obj <- qs::qread(file.path(
  root,
  "objects",
  "01_CRA_primary_preprocessed.qs"
))

variant_results <- list()
variant_results[["k20"]] <- run_variant(
  primary_obj, "k20_prop10_min20", 20, 0.10, 20
)
variant_results[["k50"]] <- run_variant(
  primary_obj, "k50_prop10_min20", 50, 0.10, 20
)
variant_results[["prop05"]] <- run_variant(
  primary_obj, "k30_prop05_min20", 30, 0.05, 20
)

balanced_obj <- prepare_variant_object(20, 300, "balanced_cap300_min20")
variant_results[["balanced"]] <- run_variant(
  balanced_obj, "k30_prop10_min20_cap300", 30, 0.10, 20, 300
)
rm(balanced_obj)
gc()

min10_obj <- prepare_variant_object(10, Inf, "min10")
variant_results[["min10"]] <- run_variant(
  min10_obj, "k30_prop10_min10", 30, 0.10, 10
)
rm(min10_obj, primary_obj)
gc()

all_summary <- rbindlist(lapply(variant_results, `[[`, "summary"))
all_relation <- rbindlist(lapply(variant_results, `[[`, "relation"))
fwrite(
  all_summary,
  file.path(root, "results", "08_CRA_sensitivity_DA_summary.tsv"),
  sep = "\t"
)
fwrite(
  all_relation,
  file.path(root, "results", "09_CRA_sensitivity_feature_relations.tsv"),
  sep = "\t"
)

checks <- data.table(
  check = c(
    "five_prespecified_sensitivities_completed",
    "all_models_have_both_conditions",
    "all_models_generated_neighborhoods",
    "all_DA_statistics_complete",
    "all_SpatialFDR_in_unit_interval",
    "all_ITGA11_relations_available"
  ),
  passed = c(
    nrow(all_summary) == 5,
    all(all_summary$samples_normal > 0 & all_summary$samples_tumor > 0),
    all(all_summary$neighborhoods >= 20),
    all(vapply(
      list.files(
        file.path(root, "results"),
        pattern = "^CRA_sensitivity_.*_DA.tsv$",
        full.names = TRUE
      ),
      function(f) {
        x <- fread(f)
        all(is.finite(x$logFC)) && all(is.finite(x$SpatialFDR))
      },
      logical(1)
    )),
    all(all_relation$BH_FDR >= 0 & all_relation$BH_FDR <= 1),
    all(all_relation[
      feature == "ITGA11_detection_fraction",
      is.finite(spearman_rho)
    ])
  )
)
fwrite(
  checks,
  file.path(root, "results", "98_CRA_sensitivity_validation_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_CRA_sensitivity.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("CRA001160 sensitivity validation failed.")
}
message("CRA001160 sensitivity analyses completed.")
