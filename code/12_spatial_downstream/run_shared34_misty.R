suppressPackageStartupMessages({
  library(data.table)
  library(future)
  library(mistyR)
})

script_file <- normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)
code_dir <- dirname(script_file)
input_root <- Sys.getenv("ITGA11_MISTY_INPUT_ROOT", unset = file.path(code_dir, "inputs", "misty_inputs"))
output_root <- Sys.getenv("ITGA11_SPATIAL_OUTPUT_ROOT", unset = file.path(code_dir, "outputs", "misty"))
manifest <- fread(file = file.path(input_root, "input_manifest.tsv"))
target_col <- "Shared34_resid"

run_one <- function(sample) {
  input <- fread(file = file.path(input_root, paste0("Shared34_MISTy_input_", sample, ".tsv.gz")))
  targets <- as.data.frame(input[, ..target_col])
  juxta_cols <- grep("^juxta_", names(input), value = TRUE)
  para_cols <- grep("^para_", names(input), value = TRUE)
  juxta <- as.data.frame(input[, ..juxta_cols])
  para <- as.data.frame(input[, ..para_cols])
  names(juxta) <- sub("^juxta_", "", names(juxta))
  names(para) <- sub("^para_", "", names(para))
  names(juxta) <- make.names(names(juxta), unique = TRUE)
  names(para) <- make.names(names(para), unique = TRUE)

  views <- create_initial_view(targets, unique.id = paste0("Shared34_", sample))
  views <- add_views(views, create_view("juxta_celltypes", juxta, "juxta"))
  views <- add_views(views, create_view("para_celltypes", para, "para"))
  folder <- file.path(output_root, "objects", "misty_runs", sample)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  future::plan(future::sequential)
  start <- Sys.time()
  run_misty(
    views,
    results.folder = folder,
    seed = 20260817,
    target.subset = target_col,
    cv.folds = 5,
    cached = FALSE
  )
  end <- Sys.time()
  data.table(
    sample = sample,
    n_spots = nrow(input),
    runtime_minutes = as.numeric(difftime(end, start, units = "mins"))
  )
}

runtime <- rbindlist(lapply(manifest$sample, run_one))
dir.create(file.path(output_root, "results"), recursive = TRUE, showWarnings = FALSE)
fwrite(runtime, file.path(output_root, "results", "01_MISTy_runtime.tsv"), sep = "\t")

folders <- file.path(output_root, "objects", "misty_runs", manifest$sample)
res <- collect_results(folders)
saveRDS(res, file.path(output_root, "objects", "MISTy_collected_results.rds"))

improvements <- as.data.table(res$improvements)
improvements[, sample := basename(gsub("[/\\\\]+$", "", sample))]
fwrite(improvements, file.path(output_root, "results", "02_MISTy_slice_improvements.tsv"), sep = "\t")

contributions <- as.data.table(res$contributions)
contributions[, sample := basename(gsub("[/\\\\]+$", "", sample))]
fwrite(contributions, file.path(output_root, "results", "03_MISTy_slice_contributions.tsv"), sep = "\t")

importances <- as.data.table(res$importances)
importances[, sample := basename(gsub("[/\\\\]+$", "", sample))]
fwrite(importances, file.path(output_root, "results", "04_MISTy_slice_importances.tsv"), sep = "\t")

cat("MISTY_SHARED34_COMPLETE\n")
