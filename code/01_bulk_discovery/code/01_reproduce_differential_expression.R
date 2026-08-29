# Program: GSE62452 differential-expression reproduction
# Program version: 1.1.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used: limma 3.58.1; base R stats 4.4.3.
# Statistics: independent-sample Limma and Wilcoxon rank-sum; raw two-sided
# P.Value < 0.05 only; no paired term and no adjusted P value is calculated.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, winslash = "/")), "utils.R"))
project_dir <- project_dir_from_args()
ensure_dirs(project_dir)

suppressPackageStartupMessages(library(limma))

expr <- read_expression(project_dir)
meta <- align_metadata(expr, read_metadata(project_dir))
group <- factor(meta$group, levels = c("N", "T"))

# The matrix is already log-scale and is neither log2-transformed again nor
# normalizeBetweenArrays-normalized. This is an unpaired T-N group design.
design <- model.matrix(~0 + group)
colnames(design) <- levels(group)
rownames(design) <- meta$sample_id
contrast <- makeContrasts(`T-N` = T - N, levels = design)

fit <- lmFit(expr, design)
fit <- contrasts.fit(fit, contrast)
fit <- eBayes(fit)
limma_result <- topTable(fit, coef = "T-N", n = Inf, adjust.method = "none")
limma_result <- na.omit(limma_result)
limma_result$adj.P.Val <- NULL

logfc_cutoff <- mean(abs(limma_result$logFC)) + 2 * sd(abs(limma_result$logFC))
limma_result$change <- ifelse(
  limma_result$P.Value < 0.05 & limma_result$logFC < -logfc_cutoff, "DOWN",
  ifelse(limma_result$P.Value < 0.05 & limma_result$logFC > logfc_cutoff, "UP", "NOT")
)

write.csv(limma_result, file.path(project_dir, "outputs", "01_limma_all_genes.csv"), row.names = TRUE)
limma_compact <- data.frame(gene_symbol = rownames(limma_result), change = limma_result$change, logFC = limma_result$logFC)
write.csv(limma_compact, file.path(project_dir, "outputs", "02_limma_logFC_and_change.csv"), row.names = FALSE)
write.csv(limma_compact[limma_compact$change != "NOT", ], file.path(project_dir, "outputs", "03_limma_selected_up_down.csv"), row.names = FALSE)
write.csv(limma_compact[limma_compact$change == "UP", ], file.path(project_dir, "outputs", "04_limma_up_genes.csv"), row.names = FALSE)

# Independent-sample Wilcoxon rank-sum test for each gene.
p_values <- vapply(seq_len(nrow(expr)), function(i) {
  suppressWarnings(wilcox.test(as.numeric(expr[i, ]) ~ group)$p.value)
}, numeric(1))

wilcox_logfc <- rowMeans(expr[, meta$group == "T", drop = FALSE]) - rowMeans(expr[, meta$group == "N", drop = FALSE])
wilcox_result <- data.frame(
  logFC = wilcox_logfc,
  P.Value = p_values,
  row.names = rownames(expr),
  check.names = FALSE
)
wilcox_result <- na.omit(wilcox_result)
wilcox_cutoff <- mean(abs(wilcox_result$logFC)) + 2 * sd(abs(wilcox_result$logFC))
wilcox_result$change <- ifelse(
  wilcox_result$P.Value < 0.05 & wilcox_result$logFC < -wilcox_cutoff, "DOWN",
  ifelse(wilcox_result$P.Value < 0.05 & wilcox_result$logFC > wilcox_cutoff, "UP", "NOT")
)

write.csv(wilcox_result[, c("logFC", "P.Value")], file.path(project_dir, "outputs", "05_wilcoxon_all_genes.csv"), row.names = TRUE)
wilcox_compact <- data.frame(gene_symbol = rownames(wilcox_result), change = wilcox_result$change, logFC = wilcox_result$logFC)
write.csv(wilcox_compact, file.path(project_dir, "outputs", "06_wilcoxon_logFC_and_change.csv"), row.names = FALSE)
write.csv(wilcox_compact[wilcox_compact$change != "NOT", ], file.path(project_dir, "outputs", "07_wilcoxon_selected_up_down.csv"), row.names = FALSE)
write.csv(wilcox_compact[wilcox_compact$change == "UP", ], file.path(project_dir, "outputs", "08_wilcoxon_up_genes.csv"), row.names = FALSE)

summary <- data.frame(
  method = c("limma", "Wilcoxon rank-sum"),
  comparison = "T-N",
  p_value_for_selection = "unadjusted P.Value < 0.05",
  logFC_cutoff = c(logfc_cutoff, wilcox_cutoff),
  down = c(sum(limma_result$change == "DOWN"), sum(wilcox_result$change == "DOWN")),
  not_significant = c(sum(limma_result$change == "NOT"), sum(wilcox_result$change == "NOT")),
  up = c(sum(limma_result$change == "UP"), sum(wilcox_result$change == "UP")),
  stringsAsFactors = FALSE
)
write_tsv(summary, file.path(project_dir, "outputs", "09_differential_expression_summary.tsv"))

itga11 <- data.frame(
  gene = "ITGA11",
  limma_logFC = limma_result["ITGA11", "logFC"],
  limma_P_value = limma_result["ITGA11", "P.Value"],
  wilcoxon_logFC = wilcox_result["ITGA11", "logFC"],
  wilcoxon_P_value = wilcox_result["ITGA11", "P.Value"]
)
write_tsv(itga11, file.path(project_dir, "outputs", "10_ITGA11_differential_statistics.tsv"))

cat("Differential expression reproduction complete.\n")
print(summary)
