#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(qs)
  library(GeneNMF)
  library(clusterProfiler)
  library(ReactomePA)
  library(fgsea)
  library(msigdbr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

options(stringsAsFactors = FALSE, width = 220)

args0 <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args0, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
module_dir <- dirname(dirname(script_path))
source(file.path(module_dir, "config", "annotation_config.R"), encoding = "UTF-8")

results_dir <- file.path(module_dir, "results")
objects_dir <- file.path(module_dir, "objects")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(objects_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(analysis_seed)

required_files <- c(
  primary_fit_qs, primary_mp_qs, frozen_discovery_qs,
  retained_gene_table, hvg_table
)
if (!all(file.exists(required_files))) {
  stop("Missing required input files: ", paste(required_files[!file.exists(required_files)], collapse = "; "))
}

message("[1/9] Reading frozen GeneNMF inputs")
fit <- qs::qread(primary_fit_qs)
mp_all <- qs::qread(primary_mp_qs)
frozen <- qs::qread(frozen_discovery_qs)
retained <- fread(retained_gene_table)
hvg_file <- fread(hvg_table)
primary_mp <- mp_all[[primary_mp_object_name]]

hvg <- as.character(frozen$shared_hvg)
if (length(hvg) != 2000L || anyDuplicated(hvg)) {
  stop("Expected 2,000 unique shared HVGs")
}
if (!identical(hvg, as.character(hvg_file$gene))) {
  stop("Frozen shared HVGs differ from the exported HVG table")
}
if ("ITGA11" %in% hvg) stop("ITGA11 unexpectedly present in NMF universe")
mp_names <- names(primary_mp$metaprograms.genes.weights)
if (!identical(mp_names, paste0("MP", 1:5))) {
  stop("Expected MP1-MP5, observed: ", paste(mp_names, collapse = ", "))
}

input_manifest <- data.table(
  item = c("primary_fit_qs", "primary_mp_qs", "frozen_discovery_qs", "retained_gene_table", "hvg_table"),
  path = required_files,
  size_bytes = file.info(required_files)$size,
  modified_time = format(file.info(required_files)$mtime, "%Y-%m-%d %H:%M:%S")
)
fwrite(input_manifest, file.path(results_dir, "00_input_manifest.tsv"), sep = "\t")

message("[2/9] Reconstructing full 2,000-HVG consensus loadings")
weighted_components <- GeneNMF:::weightedLoadings(
  nmf.res = fit,
  specificity.weight = specificity_weight
)
component_table <- GeneNMF:::geneList2table(weighted_components)
clusters <- primary_mp$programs.clusters

if (!setequal(colnames(component_table), names(clusters))) {
  stop("Component names do not match the saved GeneNMF cluster assignment")
}
component_table <- component_table[, names(clusters), drop = FALSE]

consensus_mean <- function(x) {
  mean_all <- mean(x)
  if (length(x) < 3L) return(mean_all)
  sd_all <- stats::sd(x)
  if (!is.finite(sd_all) || sd_all == 0) return(mean_all)
  x_out <- x[x > mean_all - 3 * sd_all & x < mean_all + 3 * sd_all]
  if (!length(x_out)) return(mean_all)
  mean(x_out)
}

full_loading_list <- lapply(seq_along(mp_names), function(i) {
  mp <- mp_names[i]
  selected <- names(clusters)[clusters == i]
  if (!length(selected)) stop("No component programs assigned to ", mp)
  z <- apply(component_table[, selected, drop = FALSE], 1, consensus_mean)
  z <- sort(z, decreasing = TRUE)
  data.table(
    metaprogram = mp,
    gene = names(z),
    full_consensus_weight = as.numeric(z),
    full_weight_fraction = as.numeric(z) / sum(z),
    full_rank = seq_along(z),
    n_component_programs = length(selected)
  )
})
full_loading <- rbindlist(full_loading_list)
if (nrow(full_loading) != 5L * 2000L) stop("Unexpected full-loading row count")
fwrite(full_loading, file.path(results_dir, "01_full_2000HVG_consensus_loadings.tsv.gz"), sep = "\t")

reconstruction_qc <- rbindlist(lapply(mp_names, function(mp) {
  old <- retained[metaprogram == mp][order(rank)]
  new <- full_loading[metaprogram == mp & gene %in% old$gene]
  setkey(new, gene)
  new <- new[old$gene]
  reconstructed_retained_weight <- new$full_consensus_weight / sum(new$full_consensus_weight)
  data.table(
    metaprogram = mp,
    retained_gene_count = nrow(old),
    full_gene_count = nrow(full_loading[metaprogram == mp]),
    spearman_saved_vs_reconstructed = cor(old$weight, reconstructed_retained_weight, method = "spearman"),
    pearson_saved_vs_reconstructed = cor(old$weight, reconstructed_retained_weight, method = "pearson"),
    max_abs_weight_difference = max(abs(old$weight - reconstructed_retained_weight)),
    all_finite = all(is.finite(new$full_consensus_weight)),
    nonnegative = all(new$full_consensus_weight >= 0)
  )
}))
fwrite(reconstruction_qc, file.path(results_dir, "01_full_loading_reconstruction_QC.tsv"), sep = "\t")
if (any(reconstruction_qc$spearman_saved_vs_reconstructed < 0.999999) ||
    any(reconstruction_qc$max_abs_weight_difference > 1e-10)) {
  stop("Full consensus reconstruction failed to reproduce retained GeneNMF weights")
}

message("[3/9] Loading frozen MSigDB collections")
get_msig <- function(category, subcategory = NULL) {
  if (is.null(subcategory)) {
    as.data.table(msigdbr::msigdbr(species = "Homo sapiens", category = category))
  } else {
    as.data.table(msigdbr::msigdbr(
      species = "Homo sapiens",
      category = category,
      subcategory = subcategory
    ))
  }
}

gene_sets <- lapply(names(msigdb_collections), function(collection) {
  spec <- msigdb_collections[[collection]]
  x <- get_msig(spec$category, spec$subcategory)
  x <- unique(x[, .(term = gs_name, gene = gene_symbol)])
  x[, collection := collection]
  setcolorder(x, c("collection", "term", "gene"))
  x
})
names(gene_sets) <- names(msigdb_collections)
gene_set_long <- rbindlist(gene_sets)
fwrite(gene_set_long, file.path(results_dir, "02_msigdb_gene_sets_used.tsv.gz"), sep = "\t")

collection_manifest <- rbindlist(lapply(names(gene_sets), function(collection) {
  x <- gene_sets[[collection]]
  effective <- x[gene %in% hvg]
  sizes <- effective[, .(effective_size = uniqueN(gene)), by = term]
  data.table(
    collection = collection,
    msigdbr_package_version = as.character(packageVersion("msigdbr")),
    raw_term_count = uniqueN(x$term),
    raw_gene_count = uniqueN(x$gene),
    hvg_effective_universe_size = uniqueN(effective$gene),
    eligible_term_count_size_10_500 = sum(
      sizes$effective_size >= min_gene_set_size &
        sizes$effective_size <= max_gene_set_size
    ),
    min_gene_set_size = min_gene_set_size,
    max_gene_set_size = max_gene_set_size
  )
}))
fwrite(collection_manifest, file.path(results_dir, "02_pathway_collection_manifest.tsv"), sep = "\t")

message("[4/9] Running primary over-representation analysis")
run_ora_one <- function(query_genes, mp, collection, scenario) {
  t2g <- gene_sets[[collection]][gene %in% hvg]
  effective_universe <- sort(unique(t2g$gene))
  query_full <- sort(unique(intersect(query_genes, hvg)))
  query_effective <- sort(intersect(query_full, effective_universe))
  if (length(query_effective) < 2L) return(NULL)
  res <- clusterProfiler::enricher(
    gene = query_effective,
    universe = effective_universe,
    TERM2GENE = as.data.frame(t2g[, .(term, gene)]),
    pAdjustMethod = ora_p_adjust_method,
    pvalueCutoff = ora_p_value_cutoff,
    qvalueCutoff = ora_q_value_cutoff,
    minGSSize = min_gene_set_size,
    maxGSSize = max_gene_set_size
  )
  if (is.null(res) || !nrow(as.data.frame(res))) return(NULL)
  z <- as.data.table(as.data.frame(res))
  setnames(z, old = intersect(c("ID", "Description", "p.adjust"), names(z)),
           new = c("term", "description", "padj_within_mp")[match(
             intersect(c("ID", "Description", "p.adjust"), names(z)),
             c("ID", "Description", "p.adjust")
           )])
  z[, `:=`(
    scenario = scenario,
    metaprogram = mp,
    collection = collection,
    query_gene_count_full = length(query_full),
    query_gene_count_effective = length(query_effective),
    effective_universe_size = length(effective_universe)
  )]
  parse_ratio <- function(v) {
    parts <- tstrsplit(v, "/", fixed = TRUE)
    as.numeric(parts[[1]]) / as.numeric(parts[[2]])
  }
  z[, fold_enrichment := parse_ratio(GeneRatio) / parse_ratio(BgRatio)]
  setcolorder(z, c(
    "scenario", "metaprogram", "collection", "term", "description",
    "query_gene_count_full", "query_gene_count_effective", "effective_universe_size",
    "GeneRatio", "BgRatio", "fold_enrichment", "pvalue", "padj_within_mp",
    "qvalue", "Count", "geneID"
  ))
  z
}

primary_ora <- rbindlist(lapply(mp_names, function(mp) {
  rbindlist(lapply(names(gene_sets), function(collection) {
    run_ora_one(
      query_genes = primary_mp$metaprograms.genes[[mp]],
      mp = mp,
      collection = collection,
      scenario = "full_retained_program"
    )
  }), fill = TRUE)
}), fill = TRUE)

if (!nrow(primary_ora)) stop("Primary ORA returned no results")
primary_ora[, padj_global_across_5MP := p.adjust(pvalue, method = "BH"), by = collection]
primary_ora[, high_confidence := (
  padj_within_mp < significance_cutoff &
    padj_global_across_5MP < significance_cutoff
)]
setorder(primary_ora, collection, metaprogram, padj_global_across_5MP, -fold_enrichment)
fwrite(primary_ora, file.path(results_dir, "03_ORA_all_results.tsv.gz"), sep = "\t")
fwrite(
  primary_ora[high_confidence == TRUE],
  file.path(results_dir, "03_ORA_high_confidence.tsv"),
  sep = "\t"
)

top_terms <- primary_ora[high_confidence == TRUE][
  order(padj_global_across_5MP, -fold_enrichment),
  head(.SD, 10L),
  by = .(metaprogram, collection)
]
fwrite(top_terms, file.path(results_dir, "03_ORA_top10_per_MP_collection.tsv"), sep = "\t")

message("[5/9] Running MP2-vs-MP3 gene de-overlap sensitivity")
mp2_genes <- primary_mp$metaprograms.genes[["MP2"]]
mp3_genes <- primary_mp$metaprograms.genes[["MP3"]]
shared_23 <- sort(intersect(mp2_genes, mp3_genes))
mp2_unique <- setdiff(mp2_genes, shared_23)
mp3_unique <- setdiff(mp3_genes, shared_23)

deoverlap_manifest <- data.table(
  gene_set = c("MP2_full", "MP3_full", "MP2_MP3_shared", "MP2_unique", "MP3_unique"),
  n_genes = c(length(mp2_genes), length(mp3_genes), length(shared_23), length(mp2_unique), length(mp3_unique)),
  genes = c(
    paste(mp2_genes, collapse = ";"),
    paste(mp3_genes, collapse = ";"),
    paste(shared_23, collapse = ";"),
    paste(mp2_unique, collapse = ";"),
    paste(mp3_unique, collapse = ";")
  )
)
fwrite(deoverlap_manifest, file.path(results_dir, "04_MP2_MP3_deoverlap_manifest.tsv"), sep = "\t")

deoverlap_ora <- rbindlist(list(
  rbindlist(lapply(names(gene_sets), function(collection) {
    run_ora_one(mp2_unique, "MP2", collection, "remove_MP2_MP3_shared_genes")
  }), fill = TRUE),
  rbindlist(lapply(names(gene_sets), function(collection) {
    run_ora_one(mp3_unique, "MP3", collection, "remove_MP2_MP3_shared_genes")
  }), fill = TRUE)
), fill = TRUE)

if (nrow(deoverlap_ora)) {
  deoverlap_ora[, padj_global_across_2MP := p.adjust(pvalue, method = "BH"), by = collection]
  deoverlap_ora[, high_confidence := (
    padj_within_mp < significance_cutoff &
      padj_global_across_2MP < significance_cutoff
  )]
  setorder(deoverlap_ora, collection, metaprogram, padj_global_across_2MP, -fold_enrichment)
}
fwrite(deoverlap_ora, file.path(results_dir, "04_MP2_MP3_deoverlap_ORA.tsv.gz"), sep = "\t")

overlap_pairs <- CJ(mp_a = mp_names, mp_b = mp_names)
overlap_pairs[, `:=`(
  n_a = lengths(primary_mp$metaprograms.genes[mp_a]),
  n_b = lengths(primary_mp$metaprograms.genes[mp_b])
)]
overlap_pairs[, intersection := mapply(
  function(a, b) length(intersect(
    primary_mp$metaprograms.genes[[a]],
    primary_mp$metaprograms.genes[[b]]
  )),
  mp_a, mp_b
)]
overlap_pairs[, union := mapply(
  function(a, b) length(union(
    primary_mp$metaprograms.genes[[a]],
    primary_mp$metaprograms.genes[[b]]
  )),
  mp_a, mp_b
)]
overlap_pairs[, jaccard := intersection / union]
fwrite(overlap_pairs, file.path(results_dir, "04_MP_gene_overlap_Jaccard.tsv"), sep = "\t")

message("[6/9] Running native GO BP and Reactome cross-checks")
id_mapping <- as.data.table(AnnotationDbi::select(
  org.Hs.eg.db,
  keys = hvg,
  columns = c("SYMBOL", "ENTREZID"),
  keytype = "SYMBOL"
))
id_mapping <- unique(id_mapping[!is.na(ENTREZID)])
id_mapping[, in_hvg := SYMBOL %in% hvg]
fwrite(id_mapping, file.path(results_dir, "05_HVG_SYMBOL_ENTREZ_mapping.tsv"), sep = "\t")

mapping_qc <- data.table(
  hvg_gene_count = length(hvg),
  mapped_hvg_symbols = uniqueN(id_mapping$SYMBOL),
  mapped_entrez_ids = uniqueN(id_mapping$ENTREZID),
  mapping_fraction = uniqueN(id_mapping$SYMBOL) / length(hvg),
  symbols_with_multiple_entrez = id_mapping[, .N, by = SYMBOL][N > 1, .N]
)
fwrite(mapping_qc, file.path(results_dir, "05_ID_mapping_QC.tsv"), sep = "\t")

symbol_to_entrez <- split(id_mapping$ENTREZID, id_mapping$SYMBOL)
map_genes <- function(genes) unique(unlist(symbol_to_entrez[intersect(genes, names(symbol_to_entrez))], use.names = FALSE))
universe_entrez <- unique(id_mapping$ENTREZID)

run_native <- function(mp, database) {
  ids <- map_genes(primary_mp$metaprograms.genes[[mp]])
  if (database == "GO_BP_NATIVE") {
    obj <- clusterProfiler::enrichGO(
      gene = ids,
      universe = universe_entrez,
      OrgDb = org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = ora_p_adjust_method,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = min_gene_set_size,
      maxGSSize = max_gene_set_size,
      readable = TRUE
    )
  } else {
    obj <- ReactomePA::enrichPathway(
      gene = ids,
      universe = universe_entrez,
      organism = "human",
      pAdjustMethod = ora_p_adjust_method,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      minGSSize = min_gene_set_size,
      maxGSSize = max_gene_set_size,
      readable = TRUE
    )
  }
  if (is.null(obj) || !nrow(as.data.frame(obj))) return(NULL)
  z <- as.data.table(as.data.frame(obj))
  setnames(z, "p.adjust", "padj_within_mp")
  z[, `:=`(
    metaprogram = mp,
    database = database,
    query_entrez_count = length(ids),
    universe_entrez_count = length(universe_entrez)
  )]
  z
}

native_results <- rbindlist(lapply(mp_names, function(mp) {
  rbindlist(lapply(c("GO_BP_NATIVE", "REACTOME_NATIVE"), function(db) {
    run_native(mp, db)
  }), fill = TRUE)
}), fill = TRUE)
if (nrow(native_results)) {
  native_results[, padj_global_across_5MP := p.adjust(pvalue, method = "BH"), by = database]
  native_results[, high_confidence := (
    padj_within_mp < significance_cutoff &
      padj_global_across_5MP < significance_cutoff
  )]
  setorder(native_results, database, metaprogram, padj_global_across_5MP)
}
fwrite(native_results, file.path(results_dir, "05_native_GO_Reactome_crosscheck.tsv.gz"), sep = "\t")

message("[7/9] Running weighted fgsea sensitivity on full loadings")
run_fgsea_one <- function(mp, collection) {
  stat_tbl <- full_loading[metaprogram == mp]
  stats <- setNames(stat_tbl$full_consensus_weight, stat_tbl$gene)
  stats <- sort(stats, decreasing = TRUE)
  t2g <- gene_sets[[collection]][gene %in% names(stats)]
  pathways <- split(t2g$gene, t2g$term)
  pathways <- lapply(pathways, unique)
  set.seed(analysis_seed + match(mp, mp_names) * 100L + match(collection, names(gene_sets)))
  z <- fgsea::fgseaMultilevel(
    pathways = pathways,
    stats = stats,
    minSize = min_gene_set_size,
    maxSize = max_gene_set_size,
    eps = 0,
    scoreType = "pos",
    nproc = 1
  )
  z <- as.data.table(z)
  if (!nrow(z)) return(NULL)
  z[, leadingEdge := vapply(leadingEdge, paste, character(1), collapse = ";")]
  setnames(z, c("pathway", "padj"), c("term", "padj_within_mp"))
  z[, `:=`(
    metaprogram = mp,
    collection = collection,
    rank_gene_count = length(stats),
    unique_statistic_count = uniqueN(stats),
    tie_fraction = 1 - uniqueN(stats) / length(stats),
    score_type = "pos"
  )]
  z
}

fgsea_results <- rbindlist(lapply(mp_names, function(mp) {
  rbindlist(lapply(names(gene_sets), function(collection) {
    message("  fgsea ", mp, " / ", collection)
    run_fgsea_one(mp, collection)
  }), fill = TRUE)
}), fill = TRUE)
if (!nrow(fgsea_results)) stop("fgsea returned no results")
fgsea_results[, padj_global_across_5MP := p.adjust(pval, method = "BH"), by = collection]
fgsea_results[, high_confidence := (
  padj_within_mp < significance_cutoff &
    padj_global_across_5MP < significance_cutoff
)]
setorder(fgsea_results, collection, metaprogram, padj_global_across_5MP, -NES)
fwrite(fgsea_results, file.path(results_dir, "06_fgsea_full_weighted_results.tsv.gz"), sep = "\t")
fwrite(
  fgsea_results[high_confidence == TRUE],
  file.path(results_dir, "06_fgsea_high_confidence.tsv"),
  sep = "\t"
)

fgsea_qc <- fgsea_results[, .(
  tested_pathways = .N,
  significant_within_mp = sum(padj_within_mp < significance_cutoff, na.rm = TRUE),
  significant_global = sum(padj_global_across_5MP < significance_cutoff, na.rm = TRUE),
  rank_gene_count = unique(rank_gene_count),
  unique_statistic_count = unique(unique_statistic_count),
  tie_fraction = unique(tie_fraction),
  min_ES = min(ES, na.rm = TRUE),
  max_ES = max(ES, na.rm = TRUE),
  all_ES_nonnegative = all(ES >= 0)
), by = .(metaprogram, collection)]
fwrite(fgsea_qc, file.path(results_dir, "06_fgsea_QC.tsv"), sep = "\t")

message("[8/9] Building focused theme and cross-method summaries")
assign_themes <- function(dt, global_col) {
  if (!nrow(dt)) return(data.table())
  out <- rbindlist(lapply(names(focus_theme_regex), function(theme) {
    hit <- grepl(focus_theme_regex[[theme]], dt$term, ignore.case = TRUE)
    if (!any(hit)) return(NULL)
    z <- copy(dt[hit])
    z[, theme := theme]
    z[, global_adjusted_p := get(global_col)]
    z
  }), fill = TRUE)
  out
}

focus_primary <- assign_themes(primary_ora[metaprogram %in% c("MP2", "MP3")], "padj_global_across_5MP")
focus_deoverlap <- if (nrow(deoverlap_ora)) {
  assign_themes(deoverlap_ora, "padj_global_across_2MP")
} else {
  data.table()
}
focus_all <- rbindlist(list(focus_primary, focus_deoverlap), fill = TRUE)
if (nrow(focus_all)) {
  setorder(focus_all, scenario, theme, collection, metaprogram, global_adjusted_p, -fold_enrichment)
}
fwrite(focus_all, file.path(results_dir, "07_MP2_MP3_focused_theme_ORA.tsv.gz"), sep = "\t")

concordance <- merge(
  primary_ora[, .(
    metaprogram, collection, term,
    ORA_padj_global = padj_global_across_5MP,
    ORA_fold_enrichment = fold_enrichment,
    ORA_high_confidence = high_confidence
  )],
  fgsea_results[, .(
    metaprogram, collection, term,
    fgsea_padj_global = padj_global_across_5MP,
    fgsea_NES = NES,
    fgsea_high_confidence = high_confidence
  )],
  by = c("metaprogram", "collection", "term"),
  all = TRUE
)
concordance[, evidence_class := fifelse(
  ORA_high_confidence %in% TRUE & fgsea_high_confidence %in% TRUE,
  "ORA_and_fgsea",
  fifelse(
    ORA_high_confidence %in% TRUE,
    "ORA_only",
    fifelse(fgsea_high_confidence %in% TRUE, "fgsea_only", "neither")
  )
)]
setorder(concordance, metaprogram, collection, evidence_class, ORA_padj_global, fgsea_padj_global)
fwrite(concordance, file.path(results_dir, "07_ORA_fgsea_concordance.tsv.gz"), sep = "\t")

summary_counts <- merge(
  primary_ora[, .(
    ORA_tested = .N,
    ORA_within_significant = sum(padj_within_mp < significance_cutoff, na.rm = TRUE),
    ORA_global_significant = sum(padj_global_across_5MP < significance_cutoff, na.rm = TRUE)
  ), by = .(metaprogram, collection)],
  fgsea_results[, .(
    fgsea_tested = .N,
    fgsea_within_significant = sum(padj_within_mp < significance_cutoff, na.rm = TRUE),
    fgsea_global_significant = sum(padj_global_across_5MP < significance_cutoff, na.rm = TRUE)
  ), by = .(metaprogram, collection)],
  by = c("metaprogram", "collection"),
  all = TRUE
)
fwrite(summary_counts, file.path(results_dir, "07_enrichment_summary_counts.tsv"), sep = "\t")

analysis_object <- list(
  input_manifest = input_manifest,
  hvg = hvg,
  retained_programs = primary_mp$metaprograms.genes,
  full_loadings = full_loading,
  reconstruction_qc = reconstruction_qc,
  collection_manifest = collection_manifest,
  primary_ora = primary_ora,
  deoverlap_manifest = deoverlap_manifest,
  deoverlap_ora = deoverlap_ora,
  native_results = native_results,
  fgsea_results = fgsea_results,
  concordance = concordance,
  parameters = list(
    analysis_date = analysis_date,
    analysis_seed = analysis_seed,
    min_gene_set_size = min_gene_set_size,
    max_gene_set_size = max_gene_set_size,
    significance_cutoff = significance_cutoff,
    ora_adjustment = ora_p_adjust_method,
    fgsea_score_type = "pos"
  )
)
saveRDS(analysis_object, file.path(objects_dir, "functional_annotation_analysis_object.rds"))

message("[9/9] Saving session and completion metadata")
pkg_names <- c(
  "GeneNMF", "clusterProfiler", "ReactomePA", "fgsea", "msigdbr",
  "org.Hs.eg.db", "AnnotationDbi", "data.table", "qs"
)
pkg_versions <- data.table(
  package = pkg_names,
  version = vapply(pkg_names, function(p) as.character(packageVersion(p)), character(1))
)
fwrite(pkg_versions, file.path(results_dir, "00_package_versions.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(results_dir, "08_sessionInfo.txt"), useBytes = TRUE)

completion <- data.table(
  check = c(
    "full_loading_reconstruction",
    "primary_ORA",
    "MP2_MP3_deoverlap",
    "native_GO_Reactome_crosscheck",
    "full_weighted_fgsea",
    "ORA_fgsea_concordance"
  ),
  status = c(
    ifelse(all(reconstruction_qc$spearman_saved_vs_reconstructed > 0.999999), "PASS", "FAIL"),
    ifelse(nrow(primary_ora) > 0, "PASS", "FAIL"),
    ifelse(nrow(deoverlap_ora) > 0, "PASS", "FAIL"),
    ifelse(nrow(native_results) > 0, "PASS", "FAIL"),
    ifelse(nrow(fgsea_results) > 0, "PASS", "FAIL"),
    ifelse(nrow(concordance) > 0, "PASS", "FAIL")
  )
)
fwrite(completion, file.path(results_dir, "99_completion_summary.tsv"), sep = "\t")
if (any(completion$status != "PASS")) stop("One or more completion checks failed")

message("Functional annotation analysis completed")
