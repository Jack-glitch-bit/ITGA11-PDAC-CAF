# Program: GSE62452 487-gene intersection and expression extraction
# Program version: 1.1.0 (2026-08-14)
# Runtime: R 4.4.3 (2025-02-28 ucrt), Windows x86_64
# Packages used: base R utils/stats 4.4.3.
# Scope: creates the gene-by-sample 487x120 matrix only. A transposed 120x487
# machine-learning table is deliberately not created and is not used upstream.

script_file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_file, winslash = "/")), "utils.R"))
project_dir <- project_dir_from_args()
ensure_dirs(project_dir)

limma_up <- read.csv(file.path(project_dir, "outputs", "04_limma_up_genes.csv"), check.names = FALSE)$gene_symbol
wilcox_up <- read.csv(file.path(project_dir, "outputs", "08_wilcoxon_up_genes.csv"), check.names = FALSE)$gene_symbol
wgcna_genes <- read.delim(file.path(project_dir, "outputs", "18_WGCNA_tumor_positive_module_genes.tsv"), check.names = FALSE)$gene

genes_487 <- sort(Reduce(intersect, list(limma_up, wilcox_up, wgcna_genes)))
write.csv(data.frame(gene = genes_487), file.path(project_dir, "outputs", "21_reproduced_487_gene_list.csv"), row.names = FALSE)

expr <- read_expression(project_dir)
submatrix <- expr[genes_487, , drop = FALSE]
write.csv(data.frame(Gene = rownames(submatrix), submatrix, check.names = FALSE), file.path(project_dir, "outputs", "22_GSE62452_487x120_gene_by_sample.csv"), row.names = FALSE)

symbol_map <- data.frame(original_gene_symbol = genes_487, R_make_names_symbol = make.names(genes_487))
write_tsv(symbol_map, file.path(project_dir, "outputs", "23_gene_symbol_make_names_mapping.tsv"))

module_assignments <- read.csv(file.path(project_dir, "outputs", "15_all_genes_module_assignments.csv"), check.names = FALSE)
candidate_modules <- module_assignments[module_assignments$probes %in% genes_487, , drop = FALSE]
module_counts <- as.data.frame(table(candidate_modules$moduleColor), stringsAsFactors = FALSE)
names(module_counts) <- c("module", "candidate_gene_count")
write_tsv(module_counts, file.path(project_dir, "outputs", "24_487_genes_by_WGCNA_module.tsv"))

summary <- data.frame(
  component = c("limma_up", "wilcoxon_up", "WGCNA_tumor_positive_modules", "three_way_intersection"),
  count = c(length(unique(limma_up)), length(unique(wilcox_up)), length(unique(wgcna_genes)), length(genes_487))
)
write_tsv(summary, file.path(project_dir, "outputs", "25_candidate_intersection_summary.tsv"))

if (length(genes_487) != 487L) stop("Expected 487 genes; reproduced ", length(genes_487))
cat("Three-way intersection reproduced 487 genes.\n")
print(summary)
