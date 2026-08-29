# Program: GSE62452 three-route candidate reproduction
# Program version: 1.1.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used by the complete workflow: limma 3.58.1; WGCNA 1.72.5;
# readxl 1.4.5; dynamicTreeCut 1.63.1; fastcluster 1.2.6;
# matrixStats 1.4.1; data.table 1.16.0.
# Historical-source packages (evidence only): Vcgxr410.DEGA 0.0.0.9000;
# Vcgxr410.WGCNA 0.0.0.9000.
# Statistical policy: raw two-sided P.Value < 0.05; no P-value adjustment;
# independent-sample (unpaired) design with no patient/pair blocking.

options(stringsAsFactors = FALSE)

project_dir_from_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) < 1L) {
    stop("Usage: Rscript <script.R> <project_directory>")
  }
  normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
}

ensure_dirs <- function(project_dir) {
  dirs <- file.path(project_dir, c("outputs", "qa", "logs", "environment", "parameters"))
  invisible(vapply(dirs, dir.create, logical(1), recursive = TRUE, showWarnings = FALSE))
}

read_expression <- function(project_dir) {
  path <- file.path(project_dir, "inputs", "GSE62452_expression_19998x120.csv")
  x <- read.csv(path, row.names = 1, check.names = FALSE)
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  x
}

read_metadata <- function(project_dir) {
  read.csv(file.path(project_dir, "inputs", "GSE62452_sample_metadata.csv"), check.names = FALSE)
}

align_metadata <- function(expr, meta) {
  idx <- match(colnames(expr), meta$sample_id)
  if (anyNA(idx)) {
    stop("Expression samples missing from metadata: ", paste(colnames(expr)[is.na(idx)], collapse = ", "))
  }
  meta <- meta[idx, , drop = FALSE]
  stopifnot(identical(colnames(expr), meta$sample_id))
  meta
}

write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

record_session_info <- function(project_dir) {
  sink(file.path(project_dir, "environment", "sessionInfo_current_reproduction.txt"))
  on.exit(sink(), add = TRUE)
  print(sessionInfo())
}

max_abs_diff <- function(x, y) {
  if (length(x) != length(y)) return(Inf)
  if (!length(x)) return(0)
  max(abs(as.numeric(x) - as.numeric(y)), na.rm = TRUE)
}

qa_row <- function(check, status, observed, expected, severity = "blocker") {
  data.frame(
    check = check,
    status = status,
    observed = as.character(observed),
    expected = as.character(expected),
    severity = severity,
    stringsAsFactors = FALSE
  )
}
