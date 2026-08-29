# Program: GSE62452 fixed five-model training and permutation importance
# Program version: 1.0.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Core packages: caret 6.0-94; pROC 1.18.5; data.table 1.16.0.
# Model packages: ipred 0.9-15; e1071 1.7-14; nnet 7.3-20;
# stepPlr 0.93; kernlab 0.9-33.
# Fixed models only: slda, svmLinearWeights, multinom, plr, gaussprLinear.
# Design: unpaired Tumor versus Normal classification; three fixed outer folds;
# repeated five-fold inner CV with three repeats; centered/scaled predictors.
# Importance: validation AUC decrease after one deterministic permutation of
# each gene in each outer fold, then mean across the three outer folds.

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(caret)
  library(pROC)
})

args <- commandArgs(trailingOnly = TRUE)
project_dir <- if (length(args)) normalizePath(args[[1]], winslash = "/", mustWork = TRUE) else normalizePath(".", winslash = "/", mustWork = TRUE)
input_dir <- file.path(project_dir, "inputs")
output_dir <- file.path(project_dir, "fresh_training_outputs")
model_dir <- file.path(output_dir, "models")
dir.create(model_dir, recursive = TRUE, showWarnings = FALSE)

seed <- 20260806L
models <- c("slda", "svmLinearWeights", "multinom", "plr", "gaussprLinear")

expr <- fread(file.path(input_dir, "GSE62452_487x120_gene_by_sample.csv"))
gene_column <- names(expr)[1]
genes <- make.names(expr[[gene_column]], unique = TRUE)
x <- as.data.frame(t(as.matrix(expr[, -1, with = FALSE])), check.names = FALSE)
colnames(x) <- genes
storage.mode(x) <- "double"
x$Sample <- rownames(x)

folds <- fread(file.path(input_dir, "outer3_fold_assignment.tsv"))
if (!all(c("Sample", "Class", "OuterFold") %in% names(folds))) stop("Invalid outer-fold assignment table")
dat <- merge(folds, x, by = "Sample", sort = FALSE)
if (nrow(dat) != 120L) stop("Expected 120 aligned samples; observed ", nrow(dat))
y <- factor(dat$Class, levels = c("Normal", "Tumor"))
x <- as.data.frame(dat[, setdiff(names(dat), c("Sample", "Class", "OuterFold")), with = FALSE])
nzv <- nearZeroVar(x)
if (length(nzv)) x <- x[, -nzv, drop = FALSE]

auc_value <- function(obs, probability) {
  as.numeric(pROC::auc(pROC::roc(obs, probability, levels = c("Normal", "Tumor"), direction = "<", quiet = TRUE)))
}

all_importance <- vector("list", length(models))
names(all_importance) <- models
all_performance <- list()

for (model_index in seq_along(models)) {
  method <- models[[model_index]]
  fold_importance <- vector("list", 3L)

  for (outer_fold in 1:3) {
    train_index <- dat$OuterFold != outer_fold
    valid_index <- !train_index
    x_train <- x[train_index, , drop = FALSE]
    y_train <- y[train_index]
    x_valid <- x[valid_index, , drop = FALSE]
    y_valid <- y[valid_index]

    set.seed(seed + outer_fold)
    inner_index <- createMultiFolds(y_train, k = 5, times = 3)
    ctrl <- trainControl(
      method = "repeatedcv", number = 5, repeats = 3,
      index = inner_index, classProbs = TRUE,
      summaryFunction = twoClassSummary,
      savePredictions = "final", allowParallel = FALSE
    )

    fit_args <- list(
      x = x_train, y = y_train, method = method,
      metric = "ROC", trControl = ctrl,
      preProcess = c("center", "scale"), tuneLength = 3
    )
    if (method == "multinom") {
      fit_args <- c(fit_args, list(trace = FALSE, maxit = 1000, MaxNWts = 100000))
    }
    set.seed(seed + model_index * 100L + outer_fold)
    fit <- suppressWarnings(do.call(caret::train, fit_args))
    saveRDS(fit, file.path(model_dir, paste0(method, "_fold", outer_fold, ".rds")), compress = "xz")

    base_probability <- predict(fit, newdata = x_valid, type = "prob")$Tumor
    base_auc <- auc_value(y_valid, base_probability)
    importance <- numeric(ncol(x_valid))

    for (gene_index in seq_len(ncol(x_valid))) {
      permuted <- x_valid
      set.seed(seed + model_index * 100000L + outer_fold * 1000L + gene_index)
      permuted[[gene_index]] <- sample(permuted[[gene_index]], replace = FALSE)
      permuted_probability <- predict(fit, newdata = permuted, type = "prob")$Tumor
      importance[[gene_index]] <- base_auc - auc_value(y_valid, permuted_probability)
    }

    fold_importance[[outer_fold]] <- data.table(
      Gene = colnames(x_valid),
      OuterFold = outer_fold,
      Importance = importance
    )
    all_performance[[paste(method, outer_fold, sep = "_")]] <- data.table(
      Method = method, OuterFold = outer_fold,
      ValidationAUC = base_auc,
      TrainN = sum(train_index), ValidationN = sum(valid_index)
    )
  }

  wide <- dcast(rbindlist(fold_importance), Gene ~ OuterFold, value.var = "Importance")
  setnames(wide, c("1", "2", "3"), c("Fold1Importance", "Fold2Importance", "Fold3Importance"))
  fold_columns <- c("Fold1Importance", "Fold2Importance", "Fold3Importance")
  wide[, `:=`(
    Method = method,
    MeanImportance = rowMeans(.SD),
    MedianImportance = apply(.SD, 1, median),
    ImportanceSD = apply(.SD, 1, sd),
    PositiveFoldCount = rowSums(.SD > 0),
    ZeroFoldCount = rowSums(.SD == 0),
    NegativeFoldCount = rowSums(.SD < 0)
  ), .SDcols = fold_columns]
  setorder(wide, -MeanImportance, -MedianImportance, ImportanceSD, Gene)
  wide[, `:=`(Rank = seq_len(.N), Top200 = seq_len(.N) <= 200L)]
  setcolorder(wide, c("Gene", "Method", "MeanImportance", "MedianImportance", "ImportanceSD",
                     "PositiveFoldCount", "ZeroFoldCount", "NegativeFoldCount",
                     fold_columns, "Rank", "Top200"))
  fwrite(wide, file.path(output_dir, paste0(method, "_importance_ranking.tsv")), sep = "\t")
  all_importance[[method]] <- wide
}

fwrite(rbindlist(all_performance), file.path(output_dir, "five_model_outer_fold_performance.tsv"), sep = "\t")
top_sets <- lapply(all_importance, function(z) z[Top200 == TRUE, Gene])
intersection <- sort(Reduce(intersect, top_sets))
fwrite(data.table(Gene = intersection), file.path(output_dir, "five_model_strict_Top200_intersection.tsv"), sep = "\t")
cat("Fresh fixed five-model training complete. Intersection size:", length(intersection), "\n")
