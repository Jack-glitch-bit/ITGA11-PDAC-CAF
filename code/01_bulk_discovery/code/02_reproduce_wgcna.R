# Program: GSE62452 WGCNA reproduction
# Program version: 1.1.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used: WGCNA 1.72.5; dynamicTreeCut 1.63.1; fastcluster 1.2.6;
# matrixStats 1.4.1; data.table 1.16.0; base R stats 4.4.3.
# Design policy: tumor status is a binary unpaired trait; no pair blocking.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, winslash = "/")), "utils.R"))
project_dir <- project_dir_from_args()
ensure_dirs(project_dir)

suppressPackageStartupMessages(library(WGCNA))
options(stringsAsFactors = FALSE)
enableWGCNAThreads(nThreads = 2)

expr <- read_expression(project_dir)
meta <- align_metadata(expr, read_metadata(project_dir))

# Reproduce Vcgxr410.WGCNA::VXcgxr410_Run1.
expr <- expr[, !duplicated(colnames(expr)), drop = FALSE]
datExpr <- as.data.frame(t(expr), check.names = FALSE)
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes, drop = FALSE]

qx <- as.numeric(quantile(datExpr, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
log_transform_rule <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0) ||
  (qx[2] > 0 && qx[2] < 1 && qx[4] > 1 && qx[4] < 2)
if (log_transform_rule) datExpr <- log2(datExpr + 1)

# Reproduce Vcgxr410.WGCNA::VXcgxr410_Run2: MAD top 6,500, mean > 0.
gene_by_sample <- as.data.frame(t(datExpr), check.names = FALSE)
gene_mad <- apply(gene_by_sample, 1, mad)
selected_idx <- order(gene_mad, decreasing = TRUE)[seq_len(6500)]
gene_by_sample <- gene_by_sample[selected_idx, , drop = FALSE]
datExpr0 <- as.data.frame(t(gene_by_sample), check.names = FALSE)
datExpr0 <- datExpr0[, colMeans(datExpr0) > 0, drop = FALSE]

rt_filter <- data.frame(sample = colnames(datExpr0), t(datExpr0), check.names = FALSE)
write.table(rt_filter, file.path(project_dir, "outputs", "11_rt_filter_reproduced.xls"), sep = "\t", quote = FALSE, row.names = FALSE)
write_tsv(data.frame(gene = names(gene_mad), MAD = gene_mad, selected_top6500 = names(gene_mad) %in% colnames(datExpr0)), file.path(project_dir, "outputs", "12_gene_MAD_and_selection.tsv"))

# Historical cutli=1 and average-linkage sample tree; all 120 samples must remain.
sample_tree <- hclust(dist(datExpr0), method = "average")
cut_height <- as.numeric(quantile(sample_tree$height, 1))
clusters <- cutreeStatic(sample_tree, cutHeight = cut_height, minSize = 15)
largest_cluster <- as.numeric(names(which.max(table(clusters))))
keep_samples <- clusters == largest_cluster
datExpr0 <- datExpr0[keep_samples, , drop = FALSE]
meta <- meta[match(rownames(datExpr0), meta$sample_id), , drop = FALSE]
if (nrow(datExpr0) != 120L) stop("Historical cutli=1 should retain 120 samples; retained ", nrow(datExpr0))

traits <- data.frame(T = as.integer(meta$group == "T"), N = as.integer(meta$group == "N"))
rownames(traits) <- meta$sample_id

# Historical power scan 1:15, automatic result 15 (R^2=0.854664855574097).
powers <- 1:15
sft <- pickSoftThreshold(datExpr0, powerVector = powers, verbose = 5)
sft_table <- sft$fitIndices
write_tsv(sft_table, file.path(project_dir, "outputs", "13_soft_threshold_fit.tsv"))
soft_power <- 15L

pdf(file.path(project_dir, "outputs", "13_soft_threshold_plot.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2))
plot(sft_table[, 1], -sign(sft_table[, 3]) * sft_table[, 2], type = "n", xlab = "Soft threshold (power)", ylab = "Signed scale-free topology fit R^2")
text(sft_table[, 1], -sign(sft_table[, 3]) * sft_table[, 2], labels = powers, col = "red")
abline(h = 0.85, col = "red", lty = 2)
plot(sft_table[, 1], sft_table[, 5], type = "n", xlab = "Soft threshold (power)", ylab = "Mean connectivity")
text(sft_table[, 1], sft_table[, 5], labels = powers, col = "red")
dev.off()

# Historical defaults are unsigned adjacency/TOM with Pearson correlation.
adj <- adjacency(datExpr0, power = soft_power)
tom <- TOMsimilarity(adj)
rm(adj)
gc()
diss_tom <- 1 - tom
rm(tom)
gc()
gene_tree <- hclust(as.dist(diss_tom), method = "average")
dynamic_mods <- cutreeDynamic(
  dendro = gene_tree,
  distM = diss_tom,
  deepSplit = 1,
  pamRespectsDendro = FALSE,
  minClusterSize = 100
)
dynamic_colors <- labels2colors(dynamic_mods)
rm(diss_tom)
gc()

me_list <- moduleEigengenes(datExpr0, colors = dynamic_colors)
mes <- me_list$eigengenes
n_samples <- nrow(datExpr0)

module_trait_cor <- cor(mes, traits, use = "p", method = "pearson")
module_trait_p <- corPvalueStudent(module_trait_cor, n_samples)
module_trait <- data.frame(
  module = sub("^ME", "", rownames(module_trait_cor)),
  cor_T = module_trait_cor[, "T"],
  p_T = module_trait_p[, "T"],
  cor_N = module_trait_cor[, "N"],
  p_N = module_trait_p[, "N"],
  stringsAsFactors = FALSE
)
module_trait$tumor_positive_significant <- module_trait$cor_T > 0 & module_trait$p_T < 0.05
write_tsv(module_trait, file.path(project_dir, "outputs", "14_module_trait_correlations.tsv"))

module_colors <- dynamic_colors
probes <- colnames(datExpr0)
assignments <- data.frame(probes = probes, moduleColor = module_colors, stringsAsFactors = FALSE)
assignments <- assignments[order(assignments$moduleColor), , drop = FALSE]
write.csv(assignments, file.path(project_dir, "outputs", "15_all_genes_module_assignments.csv"), row.names = FALSE, quote = FALSE)

module_dir <- file.path(project_dir, "outputs", "module_gene")
dir.create(module_dir, showWarnings = FALSE, recursive = TRUE)
for (module in sort(unique(module_colors))) {
  write.table(probes[module_colors == module], file.path(module_dir, paste0("module_", module, ".csv")), sep = ",", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

mod_names <- substring(names(mes), 3)
gene_mm <- as.data.frame(cor(datExpr0, mes, use = "p"))
mm_p <- as.data.frame(corPvalueStudent(as.matrix(gene_mm), n_samples))
names(gene_mm) <- paste0("MM", mod_names)
names(mm_p) <- paste0("p.MM", mod_names)
gene_gs <- as.data.frame(cor(datExpr0, traits, use = "p"))
gs_p <- as.data.frame(corPvalueStudent(as.matrix(gene_gs), n_samples))
names(gene_gs) <- paste0("GS.", names(traits))
names(gs_p) <- paste0("p.GS.", names(traits))

gs_mm <- data.frame(probes = probes, moduleColor = module_colors, check.names = FALSE)
for (trait_name in names(traits)) {
  gs_name <- paste0("GS.", trait_name)
  pgs_name <- paste0("p.GS.", trait_name)
  gs_mm[[gs_name]] <- gene_gs[[gs_name]]
  gs_mm[[pgs_name]] <- gs_p[[pgs_name]]
}
for (module_name in mod_names) {
  mm_name <- paste0("MM", module_name)
  pmm_name <- paste0("p.MM", module_name)
  gs_mm[[mm_name]] <- gene_mm[[mm_name]]
  gs_mm[[pmm_name]] <- mm_p[[pmm_name]]
}
gs_mm <- gs_mm[order(gs_mm$moduleColor), , drop = FALSE]
write.table(gs_mm, file.path(project_dir, "outputs", "16_GS_MM_reproduced.xls"), sep = "\t", quote = TRUE, row.names = FALSE)

selected_modules <- module_trait$module[module_trait$tumor_positive_significant]
selected_genes <- sort(unique(probes[module_colors %in% selected_modules]))
write_tsv(data.frame(module = selected_modules), file.path(project_dir, "outputs", "17_tumor_positive_significant_modules.tsv"))
write_tsv(data.frame(gene = selected_genes), file.path(project_dir, "outputs", "18_WGCNA_tumor_positive_module_genes.tsv"))

pdf(file.path(project_dir, "outputs", "14_module_trait_heatmap.pdf"), width = 8, height = 7)
text_matrix <- paste(signif(module_trait_cor, 2), "\n(", signif(module_trait_p, 1), ")", sep = "")
dim(text_matrix) <- dim(module_trait_cor)
labeledHeatmap(
  Matrix = module_trait_cor,
  xLabels = names(traits),
  yLabels = rownames(module_trait_cor),
  ySymbols = rownames(module_trait_cor),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = text_matrix,
  setStdMargins = TRUE,
  zlim = c(-1, 1),
  main = "Module-trait relationships"
)
dev.off()

saveRDS(
  list(
    parameters = list(MAD_genes = 6500L, softPower = soft_power, network = "unsigned", correlation = "pearson", minModuleSize = 100L, deepSplit = 1L, pamRespectsDendro = FALSE),
    datExpr = datExpr0,
    traits = traits,
    geneTree = gene_tree,
    moduleColors = module_colors,
    MEs = mes,
    moduleTraitCor = module_trait_cor,
    moduleTraitPvalue = module_trait_p,
    softThreshold = sft
  ),
  file.path(project_dir, "outputs", "19_wgcna_reproduced_objects.rds"),
  compress = "xz"
)

summary <- data.frame(
  metric = c("input_samples", "MAD_selected_genes", "soft_power", "module_count_including_grey", "tumor_positive_significant_modules", "tumor_positive_module_genes"),
  value = c(nrow(datExpr0), ncol(datExpr0), soft_power, length(unique(module_colors)), paste(sort(selected_modules), collapse = ","), length(selected_genes))
)
write_tsv(summary, file.path(project_dir, "outputs", "20_WGCNA_summary.tsv"))
cat("WGCNA reproduction complete.\n")
print(summary)
