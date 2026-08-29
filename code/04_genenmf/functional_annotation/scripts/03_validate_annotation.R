#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(digest)
})

options(stringsAsFactors = FALSE, width = 220)

args0 <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args0, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
module_dir <- dirname(dirname(script_path))
source(file.path(module_dir, "config", "annotation_config.R"), encoding = "UTF-8")

results_dir <- file.path(module_dir, "results")
figures_dir <- file.path(module_dir, "figures")

loading_qc <- fread(file.path(results_dir, "01_full_loading_reconstruction_QC.tsv"))
loadings <- fread(file.path(results_dir, "01_full_2000HVG_consensus_loadings.tsv.gz"))
collections <- fread(file.path(results_dir, "02_pathway_collection_manifest.tsv"))
ora <- fread(file.path(results_dir, "03_ORA_all_results.tsv.gz"))
deoverlap_manifest <- fread(file.path(results_dir, "04_MP2_MP3_deoverlap_manifest.tsv"))
deoverlap <- fread(file.path(results_dir, "04_MP2_MP3_deoverlap_ORA.tsv.gz"))
mapping_qc <- fread(file.path(results_dir, "05_ID_mapping_QC.tsv"))
fgsea <- fread(file.path(results_dir, "06_fgsea_full_weighted_results.tsv.gz"))
figure_manifest <- fread(file.path(results_dir, "08_figure_manifest.tsv"))

recomputed_ora <- ora[, p.adjust(pvalue, method = "BH"), by = collection]$V1
recomputed_fgsea <- fgsea[, p.adjust(pval, method = "BH"), by = collection]$V1

figure_png <- file.path(figures_dir, figure_manifest$png)
figure_pdf <- file.path(figures_dir, figure_manifest$pdf)
figure_source <- file.path(results_dir, figure_manifest$source_table)

checks <- data.table(
  check = c(
    "five_programs_each_have_2000_loadings",
    "ITGA11_absent_from_discovery_universe",
    "saved_weights_exactly_reconstructed",
    "all_full_loadings_finite_nonnegative",
    "four_pathway_collections_present",
    "ORA_global_BH_recomputes",
    "fgsea_global_BH_recomputes",
    "fgsea_uses_2000_gene_positive_rank",
    "MP2_MP3_shared_gene_count_is_15",
    "MP2_unique_gene_count_is_103",
    "MP3_unique_gene_count_is_18",
    "symbol_mapping_fraction_above_95_percent",
    "all_figures_and_sources_exist",
    "all_figure_files_nonempty"
  ),
  passed = c(
    all(loadings[, .N, by = metaprogram]$N == 2000L) && uniqueN(loadings$metaprogram) == 5L,
    !"ITGA11" %in% loadings$gene,
    all(loading_qc$spearman_saved_vs_reconstructed == 1) &&
      all(loading_qc$max_abs_weight_difference < 1e-10),
    all(is.finite(loadings$full_consensus_weight)) &&
      all(loadings$full_consensus_weight >= 0),
    setequal(collections$collection, c("HALLMARK", "REACTOME", "GO_BP", "KEGG")),
    isTRUE(all.equal(ora$padj_global_across_5MP, recomputed_ora, tolerance = 1e-15)),
    isTRUE(all.equal(fgsea$padj_global_across_5MP, recomputed_fgsea, tolerance = 1e-15)),
    all(fgsea$rank_gene_count == 2000L) &&
      all(fgsea$score_type == "pos") &&
      all(fgsea$ES >= 0),
    deoverlap_manifest[gene_set == "MP2_MP3_shared", n_genes] == 15L,
    deoverlap_manifest[gene_set == "MP2_unique", n_genes] == 103L,
    deoverlap_manifest[gene_set == "MP3_unique", n_genes] == 18L,
    mapping_qc$mapping_fraction > 0.95,
    all(file.exists(c(figure_png, figure_pdf, figure_source))),
    all(file.info(c(figure_png, figure_pdf, figure_source))$size > 100)
  )
)
checks[, status := fifelse(passed, "PASS", "FAIL")]
fwrite(checks, file.path(results_dir, "09_validation_checks.tsv"), sep = "\t")
if (any(!checks$passed)) {
  print(checks[passed == FALSE])
  stop("Functional annotation validation failed")
}

claim_table <- data.table(
  claim = c(
    "MP2 remains ECM/collagen/adhesion/contractile after de-overlap",
    "MP3 remains stress/heat-shock/MAPK-related after de-overlap",
    "MP1 has high-confidence ECM/collagen enrichment",
    "MP4 has no high-confidence full-loading fgsea result",
    "MP5 has no high-confidence ORA or fgsea result"
  ),
  verified = c(
    any(deoverlap$metaprogram == "MP2" & deoverlap$high_confidence &
          grepl("EXTRACELLULAR_MATRIX_ORGANIZATION|COLLAGEN_FORMATION|INTEGRIN_CELL_SURFACE_INTERACTIONS|SMOOTH_MUSCLE_CONTRACTION|FOCAL_ADHESION", deoverlap$term)),
    any(deoverlap$metaprogram == "MP3" & deoverlap$high_confidence &
          grepl("HSF1|HEAT|PROTEIN_FOLDING|MAPK|STRESS", deoverlap$term)),
    any(ora$metaprogram == "MP1" & ora$high_confidence &
          grepl("EXTRACELLULAR_MATRIX_ORGANIZATION|COLLAGEN", ora$term)),
    !any(fgsea$metaprogram == "MP4" & fgsea$high_confidence),
    !any(ora$metaprogram == "MP5" & ora$high_confidence) &&
      !any(fgsea$metaprogram == "MP5" & fgsea$high_confidence)
  )
)
claim_table[, status := fifelse(verified, "PASS", "FAIL")]
fwrite(claim_table, file.path(results_dir, "09_claim_verification.tsv"), sep = "\t")
if (any(!claim_table$verified)) stop("One or more planned interpretation claims were not verified")

all_files <- list.files(module_dir, recursive = TRUE, full.names = TRUE)
all_files <- all_files[file.info(all_files)$isdir %in% FALSE]
relative_all <- substring(
  normalizePath(all_files, winslash = "/", mustWork = TRUE),
  nchar(normalizePath(module_dir, winslash = "/", mustWork = TRUE)) + 2L
)
keep_manifest <- (
  relative_all != "results/10_file_manifest_sha256.tsv" &
    !startsWith(relative_all, "logs/")
)
all_files <- all_files[keep_manifest]
relative_all <- relative_all[keep_manifest]
manifest <- data.table(
  relative_path = relative_all,
  size_bytes = file.info(all_files)$size,
  sha256 = vapply(all_files, digest::digest, character(1), file = TRUE, algo = "sha256")
)
setorder(manifest, relative_path)
fwrite(manifest, file.path(results_dir, "10_file_manifest_sha256.tsv"), sep = "\t")

validation_summary <- data.table(
  overall_assessment = "Ready for interpretation with stated caveats",
  checks_passed = sum(checks$passed),
  checks_total = nrow(checks),
  claims_verified = sum(claim_table$verified),
  claims_total = nrow(claim_table),
  primary_background = "Collection-mapped subset of the 2,000 shared HVGs",
  primary_test = "ORA on complete retained MP gene sets",
  sensitivity_test = "fgseaMultilevel on reconstructed 2,000-HVG non-negative loadings",
  causal_interpretation_allowed = FALSE
)
fwrite(validation_summary, file.path(results_dir, "99_validation_summary.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(results_dir, "10_validation_sessionInfo.txt"), useBytes = TRUE)
message("Validation completed")

