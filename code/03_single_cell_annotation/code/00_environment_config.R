# GSE212966 reproducibility environment and shared configuration
# Historical runtime: R 4.4.3 (2025-02-28 ucrt), Windows 11 x64 build 26100
# Historical core packages: Seurat 5.1.0; SeuratObject 5.0.2; harmony 1.2.1;
# Matrix 1.7-2; future 1.34.0; data.table 1.16.0; ggplot2 3.5.1;
# dplyr 1.1.4; mclust 6.1.1; clustree 0.5.1; ineq 0.2-13;
# qs 0.26.3 (qs version recorded at 2026-08-15 validation).
# Program: Rscript.exe from the R 4.4.3 installation; PowerShell 5.1 runner.

options(stringsAsFactors = FALSE)
Sys.setenv(TZ = "Asia/Shanghai")
set.seed(1234)

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
PACKAGE_ROOT <- normalizePath(file.path(dirname(script_file), ".."), winslash = "/", mustWork = TRUE)

pkg_path <- function(...) file.path(PACKAGE_ROOT, ...)
ensure_dir <- function(...) {
  p <- pkg_path(...)
  dir.create(p, recursive = TRUE, showWarnings = FALSE)
  p
}

EXPECTED_VERSIONS <- c(
  Seurat = "5.1.0", SeuratObject = "5.0.2", harmony = "1.2.1",
  Matrix = "1.7.2", future = "1.34.0", data.table = "1.16.0",
  ggplot2 = "3.5.1", dplyr = "1.1.4", mclust = "6.1.1",
  clustree = "0.5.1", ineq = "0.2-13", qs = "0.26.3"
)

required_for_full <- c("Seurat", "SeuratObject", "harmony", "Matrix", "future", "data.table", "ggplot2", "dplyr", "mclust", "clustree", "ineq", "qs")
required_for_validation <- c("Seurat", "SeuratObject", "Matrix", "qs")

check_packages <- function(pkgs, strict_versions = FALSE) {
  rows <- lapply(pkgs, function(p) {
    installed <- requireNamespace(p, quietly = TRUE)
    actual <- if (installed) as.character(utils::packageVersion(p)) else NA_character_
    expected <- unname(EXPECTED_VERSIONS[p])
    data.frame(package = p, installed = installed, expected = expected,
               actual = actual, exact_match = installed && identical(actual, expected))
  })
  ans <- do.call(rbind, rows)
  if (any(!ans$installed)) stop("Missing packages: ", paste(ans$package[!ans$installed], collapse = ", "))
  if (strict_versions && any(!ans$exact_match)) stop("Package version mismatch; see environment table")
  ans
}
