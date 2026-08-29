# Program: GSE62452 fixed five-model Top200 intersection reproduction
# Program version: 1.0.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used: data.table 1.16.0; base R 4.4.3.
# Fixed models: slda, svmLinearWeights, multinom, plr, gaussprLinear.
# Rule: verify each preserved model-specific importance ranking, select Rank
# 1-200, and take the strict intersection of the five Top200 gene sets.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], winslash = "/", mustWork = TRUE) else normalizePath(".", winslash = "/", mustWork = TRUE)
input_dir <- file.path(project_dir, "inputs", "frozen_importance")
output_dir <- file.path(project_dir, "outputs")
qa_dir <- file.path(project_dir, "qa")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

models <- c("slda", "svmLinearWeights", "multinom", "plr", "gaussprLinear")
top_n <- 200L
rankings <- vector("list", length(models))
names(rankings) <- models
qa <- list()

add_qa <- function(check, pass, observed, expected) {
  qa[[length(qa) + 1L]] <<- data.table(
    check = check,
    status = if (isTRUE(pass)) "PASS" else "FAIL",
    observed = as.character(observed),
    expected = as.character(expected)
  )
}

add_qa("fixed_model_count", length(models) == 5L, length(models), 5)

for (i in seq_along(models)) {
  model <- models[[i]]
  path <- file.path(input_dir, paste0(model, "_importance.tsv"))
  x <- fread(path)
  required <- c("Gene", "Method", "MeanImportance", "MedianImportance", "ImportanceSD",
                "PositiveFoldCount", "ZeroFoldCount", "NegativeFoldCount",
                "Fold1Importance", "Fold2Importance", "Fold3Importance", "Rank", "Top200")
  if (!all(required %in% names(x))) stop("Missing required columns in ", path)
  if (!all(x$Method == model)) stop("Unexpected model label in ", path)
  if (anyDuplicated(x$Gene)) stop("Duplicated genes in ", path)

  setorder(x, Rank)
  rank_complete <- identical(x$Rank, seq_len(nrow(x)))
  stored_top200_matches_rank <- identical(as.logical(x$Top200), x$Rank <= top_n)
  x[, Top200 := Rank <= top_n]

  keep <- c("Gene", "Method", "MeanImportance", "MedianImportance", "ImportanceSD",
            "PositiveFoldCount", "ZeroFoldCount", "NegativeFoldCount",
            "Fold1Importance", "Fold2Importance", "Fold3Importance", "Rank", "Top200")
  x <- x[, ..keep]
  rankings[[model]] <- x
  fwrite(x, file.path(output_dir, sprintf("%02d_%s_importance_ranking.tsv", i, model)), sep = "\t")

  add_qa(paste0(model, "_gene_count"), nrow(x) == 487L, nrow(x), 487)
  add_qa(paste0(model, "_top200_count"), sum(x$Top200) == top_n, sum(x$Top200), top_n)
  add_qa(paste0(model, "_rank_complete_sequence"), rank_complete, rank_complete, TRUE)
  add_qa(paste0(model, "_stored_Top200_matches_rank"), stored_top200_matches_rank,
         stored_top200_matches_rank, TRUE)
}

combined_rankings <- rbindlist(rankings, use.names = TRUE)
combined_rankings[, model_order := match(Method, models)]
setorder(combined_rankings, model_order, Rank)
combined_rankings[, model_order := NULL]
fwrite(combined_rankings, file.path(output_dir, "10_five_model_importance_rankings_combined.tsv"), sep = "\t")

performance <- rbindlist(lapply(models, function(model) {
  fread(file.path(input_dir, paste0(model, "_performance.tsv")))
}), use.names = TRUE, fill = TRUE)
performance[, model_order := match(Method, models)]
setorder(performance, model_order)
performance[, model_order := NULL]
fwrite(performance, file.path(output_dir, "06_five_model_performance.tsv"), sep = "\t")

all_genes <- sort(unique(unlist(lapply(rankings, function(x) x$Gene))))
membership <- data.table(Gene = all_genes)
for (model in models) {
  top_genes <- rankings[[model]][Top200 == TRUE, Gene]
  membership[, (model) := Gene %in% top_genes]
}
membership[, SupportCount := rowSums(.SD), .SDcols = models]
setorder(membership, -SupportCount, Gene)
fwrite(membership, file.path(output_dir, "07_five_model_Top200_membership.tsv"), sep = "\t")

intersection <- membership[SupportCount == length(models), .(Gene)]
setorder(intersection, Gene)
fwrite(intersection, file.path(output_dir, "08_five_model_strict_Top200_intersection_40_genes.tsv"), sep = "\t")

reference <- fread(file.path(project_dir, "inputs", "frozen_reference_40_genes.tsv"))$gene
add_qa("strict_intersection_gene_count", nrow(intersection) == 40L, nrow(intersection), 40)
add_qa("strict_intersection_matches_frozen_reference", setequal(intersection$Gene, reference),
       length(setdiff(union(intersection$Gene, reference), intersect(intersection$Gene, reference))), 0)
add_qa("ITGA11_in_strict_intersection", "ITGA11" %in% intersection$Gene,
       "ITGA11" %in% intersection$Gene, TRUE)

summary <- data.table(
  item = c("models", "importance_definition", "per_model_selection", "strict_intersection_gene_count"),
  value = c(paste(models, collapse = " ∩ "),
            "mean outer-fold permutation importance",
            "Top200 by each model",
            as.character(nrow(intersection)))
)
fwrite(summary, file.path(output_dir, "09_five_model_intersection_summary.tsv"), sep = "\t")

qa_table <- rbindlist(qa)
fwrite(qa_table, file.path(qa_dir, "01_five_model_reproduction_validation.tsv"), sep = "\t")
if (any(qa_table$status != "PASS")) stop("Validation failed; see qa/01_five_model_reproduction_validation.tsv")

cat("Fixed five-model Top200 intersection reproduced successfully.\n")
cat("Intersection gene count:", nrow(intersection), "\n")
