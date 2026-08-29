#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, width = 180)

args0 <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args0, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
module_dir <- dirname(dirname(script_path))
source(file.path(module_dir, "config", "analysis_config.R"), encoding = "UTF-8")

dir.create(file.path(module_dir, "results"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(module_dir, "logs"), recursive = TRUE, showWarnings = FALSE)

required_packages <- c(
  "Seurat", "SeuratObject", "Matrix", "data.table", "RcppML",
  "GeneNMF", "UCell", "qs", "ggplot2", "patchwork",
  "miloR", "BiocManager"
)

pkg_rows <- lapply(required_packages, function(pkg) {
  ok <- requireNamespace(pkg, quietly = TRUE)
  data.frame(
    package = pkg,
    installed = ok,
    version = if (ok) as.character(utils::packageVersion(pkg)) else NA_character_,
    library_path = if (ok) find.package(pkg) else NA_character_,
    stringsAsFactors = FALSE
  )
})
pkg_tbl <- do.call(rbind, pkg_rows)

input_tbl <- data.frame(
  item = "input_qs",
  path = input_qs,
  exists = file.exists(input_qs),
  stringsAsFactors = FALSE
)

input_info <- lapply(seq_len(nrow(input_tbl)), function(i) {
  p <- input_tbl$path[i]
  if (!file.exists(p)) {
    return(data.frame(
      item = input_tbl$item[i], path = p, exists = FALSE,
      size_bytes = NA_real_, modified = NA_character_,
      stringsAsFactors = FALSE
    ))
  }
  z <- file.info(p)
  data.frame(
    item = input_tbl$item[i], path = normalizePath(p, winslash = "/", mustWork = TRUE),
    exists = TRUE, size_bytes = as.numeric(z$size),
    modified = format(z$mtime, "%Y-%m-%d %H:%M:%S %Z"),
    stringsAsFactors = FALSE
  )
})
input_info <- do.call(rbind, input_info)

data.table::fwrite(
  pkg_tbl,
  file.path(module_dir, "results", "00_package_versions.tsv"),
  sep = "\t", na = "NA"
)
data.table::fwrite(
  input_info,
  file.path(module_dir, "results", "00_input_manifest.tsv"),
  sep = "\t", na = "NA"
)
writeLines(
  capture.output(sessionInfo()),
  file.path(module_dir, "results", "00_environment_sessionInfo.txt"),
  useBytes = TRUE
)

if (any(!pkg_tbl$installed)) {
  stop("Missing packages: ", paste(pkg_tbl$package[!pkg_tbl$installed], collapse = ", "))
}
if (any(!input_info$exists)) {
  stop("Missing inputs: ", paste(input_info$item[!input_info$exists], collapse = ", "))
}
if (as.character(packageVersion("GeneNMF")) != "0.9.2") {
  warning("GeneNMF version differs from the frozen version 0.9.2")
}

message("Environment check passed.")
message("R: ", R.version.string)
message("GeneNMF: ", packageVersion("GeneNMF"))
message("miloR: ", packageVersion("miloR"))
