options(stringsAsFactors = FALSE)

root <- normalizePath(
  file.path(getwd(), "cellchat_targeted_patient_v2_20260728"),
  winslash = "/",
  mustWork = TRUE
)
source(file.path(root, "scripts", "00_helpers_v2.R"))

object_dir <- file.path(root, "objects", "GSE_primary_by_patient")
result_dir <- file.path(root, "results", "GSE_primary_by_patient")
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

audit <- qread(file.path(root, "objects", "01_frozen_input_audit_v2.qs"))
gse <- qread(audit$paths$gse)
md <- copy(as.data.table(audit$gse_metadata))
formal_types <- sort(audit$gse_types)
targets <- audit$gse_targets
samples <- sort(unique(md$sample_name))
stopifnot(length(samples) == 6, all(targets %in% formal_types))

DefaultAssay(gse) <- "RNA"
rna_data <- LayerData(gse[["RNA"]], layer = "data")
lr_use <- unique(audit$frozen_interactions$interaction_name)
stopifnot(length(lr_use) >= 100)

lr_list <- list()
group_list <- list()
selected_list <- list()
status_list <- list()

for (i in seq_along(samples)) {
  sample_id <- samples[i]
  message("GSE primary v2: ", sample_id, " (", i, "/6)")
  sample_md <- md[
    sample_name == sample_id &
      analysis_celltype %in% formal_types
  ]
  counts <- sample_md[, .N, by = analysis_celltype]
  stopifnot(
    nrow(counts) == length(formal_types),
    all(counts$N >= 20),
    all(targets %in% counts$analysis_celltype)
  )

  cells <- downsample_by_group_v2(
    metadata = sample_md,
    group_col = "analysis_celltype",
    cap_per_group = 500L,
    seed = audit$seed + i
  )
  use_md <- sample_md[match(cells, cell_id)]
  use_md[, celltype := factor(analysis_celltype, levels = formal_types)]
  use_md <- use_md[order(celltype, cell_id)]
  expression <- rna_data[, use_md$cell_id, drop = FALSE]
  meta <- data.frame(
    celltype = use_md$celltype,
    samples = sample_id,
    row.names = use_md$cell_id
  )
  stopifnot(identical(colnames(expression), rownames(meta)))

  object_file <- file.path(
    object_dir,
    paste0(sample_id, "_CellChat_primary_v2.rds")
  )
  lr_file <- file.path(
    result_dir,
    paste0(sample_id, "_three_CAF_receivers_primary_v2.tsv.gz")
  )
  group_file <- file.path(
    result_dir,
    paste0(sample_id, "_cells_used_primary_v2.tsv")
  )

  if (all(file.exists(c(object_file, lr_file, group_file)))) {
    message("Loading cached primary v2 result for ", sample_id)
    lr_result <- fread(lr_file)
    group_result <- fread(group_file)
    elapsed <- NA_real_
  } else {
    t0 <- Sys.time()
    fit <- run_cellchat_patient_v2(
      expression = expression,
      metadata = meta,
      targets = targets,
      cohort = "GSE212966",
      sample_name = sample_id,
      analysis = "primary_trimean_v2",
      type = "triMean",
      population_size = FALSE,
      nboot = 100L,
      seed = audit$seed + i,
      lr_use = lr_use,
      min_cells = 20L,
      database = audit$frozen_database
    )
    saveRDS(fit$object, object_file, compress = FALSE)
    lr_result <- fit$lr
    group_result <- fit$group_counts
    fwrite(lr_result, lr_file, sep = "\t")
    fwrite(group_result, group_file, sep = "\t")
    elapsed <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    rm(fit)
    gc()
    message(sample_id, " completed in ", round(elapsed, 2), " min")
  }

  lr_list[[sample_id]] <- lr_result
  group_list[[sample_id]] <- group_result
  selected_list[[sample_id]] <- use_md[, .(
    cohort = "GSE212966",
    sample_name,
    cell_id,
    celltype = as.character(celltype)
  )]
  status_list[[sample_id]] <- data.table(
    sample_name = sample_id,
    groups = uniqueN(use_md$celltype),
    cells_used = nrow(use_md),
    ECM_CAF_cells_used = sum(use_md$celltype == targets[1]),
    iCAF_cells_used = sum(use_md$celltype == targets[2]),
    apCAF_cells_used = sum(use_md$celltype == targets[3]),
    lr_rows = nrow(lr_result),
    significant_target_edges = sum(lr_result$significant_p05),
    elapsed_minutes = elapsed,
    cached = file.exists(object_file)
  )
}

all_lr <- rbindlist(lr_list, use.names = TRUE, fill = TRUE)
all_groups <- rbindlist(group_list, use.names = TRUE, fill = TRUE)
all_selected <- rbindlist(selected_list, use.names = TRUE, fill = TRUE)
status <- rbindlist(status_list, use.names = TRUE, fill = TRUE)

tier_map <- unique(audit$frozen_interactions[, .(
  interaction_name,
  receptor_subunits,
  evidence_tier
)])
all_lr <- merge(
  all_lr,
  tier_map,
  by = "interaction_name",
  all.x = TRUE,
  sort = FALSE
)

fwrite(
  all_lr,
  file.path(root, "results", "04_GSE_primary_three_CAF_receivers_by_patient.tsv.gz"),
  sep = "\t"
)
fwrite(
  all_groups,
  file.path(root, "results", "05_GSE_primary_cells_used.tsv"),
  sep = "\t"
)
fwrite(
  all_selected,
  file.path(root, "inputs", "07_GSE_primary_downsampled_cells.tsv.gz"),
  sep = "\t"
)
fwrite(
  status,
  file.path(root, "results", "06_GSE_primary_run_status.tsv"),
  sep = "\t"
)

checks <- data.table(
  check = c(
    "six_patient_objects_completed",
    "all_formal_groups_present",
    "all_three_CAF_targets_present",
    "all_values_finite",
    "all_pvalues_in_unit_interval",
    "all_frozen_tiers_represented",
    "all_per_patient_files_saved"
  ),
  passed = c(
    nrow(status) == 6 &&
      all(file.exists(file.path(
        object_dir,
        paste0(samples, "_CellChat_primary_v2.rds")
      ))),
    all(status$groups == length(formal_types)),
    all(
      status$ECM_CAF_cells_used >= 20 &
        status$iCAF_cells_used >= 20 &
        status$apCAF_cells_used >= 20
    ),
    all(is.finite(all_lr$prob)),
    all(is.finite(all_lr$pval)) &&
      all(all_lr$pval >= 0 & all_lr$pval <= 1),
    all(unique(audit$frozen_interactions$evidence_tier) %in%
      unique(na.omit(all_lr$evidence_tier))),
    all(file.exists(c(
      file.path(
        result_dir,
        paste0(samples, "_three_CAF_receivers_primary_v2.tsv.gz")
      ),
      file.path(
        result_dir,
        paste0(samples, "_cells_used_primary_v2.tsv")
      )
    )))
  )
)
fwrite(
  checks,
  file.path(root, "qa", "02_GSE_primary_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_02_GSE_primary.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("GSE primary v2 validation failed.")
}
message("GSE patient-wise primary CellChat v2 completed.")
