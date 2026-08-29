#!/usr/bin/env Rscript
# Performance-equivalent scTenifoldKnk 1.0.2 core workflow.
# Each cohort builds one WT network reused by all five KO targets.

suppressPackageStartupMessages({
  library(qs)
  library(SeuratObject)
  library(Matrix)
  library(data.table)
  library(scTenifoldNet)
  library(scTenifoldKnk)
  library(RhpcBLASctl)
  library(parallel)
})

options(stringsAsFactors = FALSE, width = 180, scipen = 999)
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg)
source(file.path(dirname(dirname(script_path)), "config", "analysis_config.R"), encoding = "UTF-8")

args <- commandArgs(TRUE)
args <- args[args != "--args"]
if (length(args) != 1L || !args[[1]] %in% names(cohort_inputs)) {
  stop("Usage: Rscript 01_run_cohort_network_and_KO.R GSE212966|CRA001160")
}
cohort <- args[[1]]
set.seed(cohort_seeds[[cohort]])
RhpcBLASctl::omp_set_num_threads(n_cores_per_cohort)
RhpcBLASctl::blas_set_num_threads(n_cores_per_cohort)

cohort_object_dir <- file.path(objects_dir, cohort)
cohort_output_dir <- file.path(outputs_dir, cohort)
dir.create(cohort_object_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cohort_output_dir, recursive = TRUE, showWarnings = FALSE)

timings <- list()
tic <- function(label) structure(Sys.time(), label = label)
toc <- function(t0) {
  data.table(step = attr(t0, "label"), elapsed_seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

message("[", cohort, "] Loading full-cell counts")
t0 <- tic("load_and_subset_counts")
obj <- qread(cohort_inputs[[cohort]])
counts <- LayerData(obj, assay = "RNA", layer = "counts")
rm(obj)
genes <- fread(file.path(derived_dir, "01_common_5000_network_genes.tsv"))$gene
if (!all(genes %in% rownames(counts))) stop("Common network genes are incomplete in ", cohort)
counts <- counts[genes, , drop = FALSE]
if (ncol(counts) != expected_cells[[cohort]]) stop(cohort, " cell count differs from frozen design")
if (any(Matrix::rowMeans(counts != 0) < detection_fraction_min)) stop(cohort, " has a network gene below 5% detection")
timings[[length(timings) + 1L]] <- toc(t0)
invisible(gc(full = TRUE))

message("[", cohort, "] Building ", nc_nNet, " bootstrap networks from all ", ncol(counts),
        " cells with ", network_workers_per_cohort, " parallel PSOCK workers")
t0 <- tic("makeNetworks")
cl <- parallel::makePSOCKcluster(network_workers_per_cohort, outfile = "")
parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages({
    library(scTenifoldNet)
    library(Matrix)
    library(RhpcBLASctl)
  })
  RhpcBLASctl::omp_set_num_threads(1L)
  RhpcBLASctl::blas_set_num_threads(1L)
  NULL
})
parallel::clusterExport(
  cl,
  varlist = c("counts", "nc_q", "nc_nCells", "nc_scaleScores", "nc_symmetric",
              "nc_nComp", "cohort_seeds", "cohort"),
  envir = environment()
)
net_list <- parallel::parLapply(cl, seq_len(nc_nNet), function(network_index) {
  set.seed(cohort_seeds[[cohort]] + network_index)
  scTenifoldNet::makeNetworks(
    X = counts,
    q = nc_q,
    nNet = 1L,
    nCells = nc_nCells,
    scaleScores = nc_scaleScores,
    symmetric = nc_symmetric,
    nComp = nc_nComp,
    nCores = 1L
  )[[1L]]
})
parallel::stopCluster(cl)
rm(cl)
timings[[length(timings) + 1L]] <- toc(t0)
rm(counts)
invisible(gc(full = TRUE))

message("[", cohort, "] Tensor decomposition and WT network freeze")
t0 <- tic("tensorDecomposition_and_direction")
tensor <- scTenifoldNet::tensorDecomposition(
  xList = net_list,
  K = td_K,
  maxError = td_maxError,
  maxIter = td_maxIter,
  nDecimal = td_nDecimal
)
rm(net_list)
WT <- tensor$X
rm(tensor)
strictDirection <- get("strictDirection", envir = environment(scTenifoldKnk::scTenifoldKnk), inherits = TRUE)
WT <- strictDirection(WT, lambda = nc_lambda)
WT <- as.matrix(WT)
diag(WT) <- 0
WT <- t(WT)
stopifnot(identical(rownames(WT), genes), identical(colnames(WT), genes))
qsave(as(WT, "dgCMatrix"), file.path(cohort_object_dir, "01_WT_tensor_network.qs"), preset = "high")
timings[[length(timings) + 1L]] <- toc(t0)
invisible(gc(full = TRUE))

manifoldAlignment <- get("manifoldAlignment", envir = environment(scTenifoldKnk::scTenifoldKnk), inherits = TRUE)
dRegulation <- get("dRegulation", envir = environment(scTenifoldKnk::scTenifoldKnk), inherits = TRUE)

for (target in target_genes) {
  message("[", cohort, "] Virtual KO: ", target)
  t0 <- tic(paste0("KO_", target))
  KO <- WT
  KO[target, ] <- 0
  MA <- manifoldAlignment(WT, KO, d = ma_nDim, nCores = n_cores_per_cohort)
  DR <- as.data.table(dRegulation(MA, target))
  DR[, `:=`(
    cohort = cohort,
    KO_target = target,
    perturbation_rank = seq_len(.N),
    perturbation_percentile = 1 - (seq_len(.N) - 1) / (.N - 1)
  )]
  setcolorder(DR, c("cohort", "KO_target", "perturbation_rank", "perturbation_percentile",
                    "gene", "distance", "Z", "FC", "p.value", "p.adj"))
  fwrite(DR, file.path(cohort_output_dir, paste0("KO_", target, "_differential_regulation.tsv.gz")), sep = "\t")
  qsave(MA, file.path(cohort_object_dir, paste0("KO_", target, "_manifold_alignment.qs")), preset = "high")
  timings[[length(timings) + 1L]] <- toc(t0)
  rm(KO, MA, DR)
  invisible(gc(full = TRUE))
}

fwrite(rbindlist(timings), file.path(cohort_output_dir, "00_runtime_by_step.tsv"), sep = "\t")
writeLines(paste("COMPLETE", cohort, format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
           file.path(cohort_output_dir, "99_COMPLETE.txt"), useBytes = TRUE)
rm(WT)
invisible(gc(full = TRUE))
message("[", cohort, "] Complete")
