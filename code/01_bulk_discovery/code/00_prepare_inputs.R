# Program: GSE62452 input preparation and QA
# Program version: 1.1.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used: readxl 1.4.5; base R utils/stats 4.4.3.
# Design policy: 60 tumor and 60 normal samples are analyzed as independent
# groups; historical pair identifiers are not imported or used in any model.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, winslash = "/")), "utils.R"))
project_dir <- project_dir_from_args()
ensure_dirs(project_dir)

suppressPackageStartupMessages(library(readxl))

expr <- read_expression(project_dir)
xlsx <- file.path(project_dir, "inputs", "GSE62452_paired_sample_information.xlsx")
raw_meta <- read_excel(xlsx, sheet = "Sheet1")

required <- c("GSE ID", "Sample", "T/N")
if (!all(required %in% names(raw_meta))) {
  stop("Paired-sample workbook does not contain required columns: ", paste(required, collapse = ", "))
}

meta <- data.frame(
  sample_id = as.character(raw_meta[["GSE ID"]]),
  source_sample_label = as.character(raw_meta[["Sample"]]),
  group = as.character(raw_meta[["T/N"]]),
  stringsAsFactors = FALSE
)

meta <- align_metadata(expr, meta)
write.csv(meta, file.path(project_dir, "inputs", "GSE62452_sample_metadata.csv"), row.names = FALSE, quote = TRUE)

checks <- rbind(
  qa_row("expression_dimensions", if (identical(dim(expr), c(19998L, 120L))) "PASS" else "FAIL", paste(dim(expr), collapse = "x"), "19998x120"),
  qa_row("unique_gene_symbols", if (!anyDuplicated(rownames(expr))) "PASS" else "FAIL", anyDuplicated(rownames(expr)), 0),
  qa_row("unique_sample_ids", if (!anyDuplicated(colnames(expr))) "PASS" else "FAIL", anyDuplicated(colnames(expr)), 0),
  qa_row("metadata_sample_coverage", if (nrow(meta) == 120L) "PASS" else "FAIL", nrow(meta), 120),
  qa_row("tumor_count", if (sum(meta$group == "T") == 60L) "PASS" else "FAIL", sum(meta$group == "T"), 60),
  qa_row("normal_count", if (sum(meta$group == "N") == 60L) "PASS" else "FAIL", sum(meta$group == "N"), 60),
  qa_row("statistical_design", if (!"pair_id" %in% names(meta)) "PASS" else "FAIL", "independent groups; no pair_id in modeling metadata", "unpaired design"),
  qa_row("missing_expression_values", if (!anyNA(expr)) "PASS" else "FAIL", sum(is.na(expr)), 0),
  qa_row("finite_expression_values", if (all(is.finite(as.matrix(expr)))) "PASS" else "FAIL", sum(!is.finite(as.matrix(expr))), 0)
)
write_tsv(checks, file.path(project_dir, "qa", "01_input_data_quality.tsv"))

if (any(checks$status != "PASS")) stop("Input data quality checks failed; see qa/01_input_data_quality.tsv")
cat("Input preparation and quality checks passed.\n")
