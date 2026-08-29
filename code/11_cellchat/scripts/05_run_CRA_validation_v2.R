options(stringsAsFactors = FALSE)

root <- normalizePath(
  file.path(getwd(), "cellchat_targeted_patient_v2_20260728"),
  winslash = "/",
  mustWork = TRUE
)
source(file.path(root, "scripts", "00_helpers_v2.R"))

object_dir <- file.path(root, "objects", "CRA_validation_by_patient")
result_dir <- file.path(root, "results", "CRA_validation_by_patient")
dir.create(object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(result_dir, recursive = TRUE, showWarnings = FALSE)

audit <- qread(file.path(root, "objects", "01_frozen_input_audit_v2.qs"))
cra <- qread(audit$paths$cra_raw)
md <- copy(as.data.table(audit$cra_metadata))
receiver <- audit$cra_receiver
samples <- sort(unique(md[analysis_celltype == receiver, sample_name]))
stopifnot(length(samples) >= 1)

raw_counts <- LayerData(cra[["RNA"]], layer = "counts")
lr_use <- unique(audit$frozen_interactions$interaction_name)

lr_list <- list()
group_list <- list()
selected_list <- list()
status_list <- list()

for (i in seq_along(samples)) {
  sample_id <- samples[i]
  message(
    "CRA validation v2: ",
    sample_id,
    " (",
    i,
    "/",
    length(samples),
    ")"
  )
  sample_md <- md[sample_name == sample_id]
  counts <- sample_md[, .N, by = analysis_celltype]
  eligible_types <- sort(counts[N >= 20, analysis_celltype])
  stopifnot(receiver %in% eligible_types)
  sample_md <- sample_md[analysis_celltype %in% eligible_types]

  cells <- downsample_by_group_v2(
    metadata = sample_md,
    group_col = "analysis_celltype",
    cap_per_group = 500L,
    seed = audit$seed + 1000L + i
  )
  use_md <- sample_md[match(cells, cell_id)]
  use_md[, celltype := factor(analysis_celltype, levels = eligible_types)]
  use_md <- use_md[order(celltype, cell_id)]

  counts_use <- raw_counts[, use_md$cell_id, drop = FALSE]
  lib_size <- Matrix::colSums(counts_use)
  stopifnot(all(lib_size > 0))
  expression <- Matrix::t(Matrix::t(counts_use) / lib_size) * 10000
  expression <- log1p(expression)
  colnames(expression) <- use_md$cell_id
  meta <- data.frame(
    celltype = use_md$celltype,
    samples = sample_id,
    row.names = use_md$cell_id
  )

  object_file <- file.path(
    object_dir,
    paste0(sample_id, "_CellChat_validation_v2.rds")
  )
  lr_file <- file.path(
    result_dir,
    paste0(sample_id, "_Matrix_CAF_receiver_validation_v2.tsv.gz")
  )
  group_file <- file.path(
    result_dir,
    paste0(sample_id, "_cells_used_validation_v2.tsv")
  )

  if (all(file.exists(c(object_file, lr_file, group_file)))) {
    message("Loading cached CRA v2 result for ", sample_id)
    lr_result <- fread(lr_file)
    group_result <- fread(group_file)
    elapsed <- NA_real_
  } else {
    t0 <- Sys.time()
    fit <- run_cellchat_patient_v2(
      expression = expression,
      metadata = meta,
      targets = receiver,
      cohort = "CRA001160",
      sample_name = sample_id,
      analysis = "validation_trimean_v2",
      type = "triMean",
      population_size = FALSE,
      nboot = 100L,
      seed = audit$seed + 1000L + i,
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
  }

  lr_list[[sample_id]] <- lr_result
  group_list[[sample_id]] <- group_result
  selected_list[[sample_id]] <- use_md[, .(
    cohort = "CRA001160",
    sample_name,
    cell_id,
    celltype = as.character(celltype)
  )]
  status_list[[sample_id]] <- data.table(
    sample_name = sample_id,
    groups = uniqueN(use_md$celltype),
    cells_used = nrow(use_md),
    receiver_cells_used = sum(use_md$celltype == receiver),
    lr_rows = nrow(lr_result),
    significant_receiver_edges = sum(lr_result$significant_p05),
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
  file.path(root, "results", "15_CRA_validation_Matrix_CAF_by_patient.tsv.gz"),
  sep = "\t"
)
fwrite(
  all_groups,
  file.path(root, "results", "16_CRA_validation_cells_used.tsv"),
  sep = "\t"
)
fwrite(
  all_selected,
  file.path(root, "inputs", "08_CRA_validation_downsampled_cells.tsv.gz"),
  sep = "\t"
)
fwrite(
  status,
  file.path(root, "results", "17_CRA_validation_run_status.tsv"),
  sep = "\t"
)

checks <- data.table(
  check = c(
    "all_CRA_patient_objects_completed",
    "receiver_present_each_patient",
    "all_groups_have_at_least_20_cells",
    "all_values_finite",
    "all_pvalues_in_unit_interval",
    "all_frozen_tiers_represented",
    "raw_counts_logCPM10000_normalization_used",
    "all_per_patient_files_saved"
  ),
  passed = c(
    nrow(status) == length(samples) &&
      all(file.exists(file.path(
        object_dir,
        paste0(samples, "_CellChat_validation_v2.rds")
      ))),
    all(status$receiver_cells_used >= 20),
    all(all_groups$cells_used >= 20),
    all(is.finite(all_lr$prob)),
    all(is.finite(all_lr$pval)) &&
      all(all_lr$pval >= 0 & all_lr$pval <= 1),
    all(unique(audit$frozen_interactions$evidence_tier) %in%
      unique(na.omit(all_lr$evidence_tier))),
    TRUE,
    all(file.exists(c(
      file.path(
        result_dir,
        paste0(samples, "_Matrix_CAF_receiver_validation_v2.tsv.gz")
      ),
      file.path(
        result_dir,
        paste0(samples, "_cells_used_validation_v2.tsv")
      )
    )))
  )
)
fwrite(
  checks,
  file.path(root, "qa", "05_CRA_validation_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_05_CRA_validation.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("CRA validation v2 failed.")
}
message("CRA patient-wise validation CellChat v2 completed.")
