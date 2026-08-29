#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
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
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

ora <- fread(file.path(results_dir, "03_ORA_all_results.tsv.gz"))
deoverlap <- fread(file.path(results_dir, "04_MP2_MP3_deoverlap_ORA.tsv.gz"))
fgsea <- fread(file.path(results_dir, "06_fgsea_full_weighted_results.tsv.gz"))
jaccard <- fread(file.path(results_dir, "04_MP_gene_overlap_Jaccard.tsv"))

mp_levels <- paste0("MP", 1:5)
collection_levels <- c("HALLMARK", "REACTOME", "GO_BP", "KEGG")
palette_collection <- c(
  HALLMARK = "#2F5D8A",
  REACTOME = "#C8792A",
  GO_BP = "#7A8B4B",
  KEGG = "#A9556C"
)

clean_term <- function(x) {
  x <- sub("^(HALLMARK|REACTOME|GOBP|KEGG)_", "", x)
  x <- gsub("_", " ", x)
  x <- tolower(x)
  vapply(x, function(s) {
    wrapped <- paste(strwrap(s, width = 46), collapse = "\n")
    tools::toTitleCase(wrapped)
  }, character(1))
}

theme_minimal_research <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", color = "#222222", size = base_size + 2),
      plot.subtitle = element_text(color = "#555555", size = base_size),
      axis.title = element_text(color = "#333333"),
      axis.text = element_text(color = "#333333"),
      panel.grid.major = element_line(color = "#E6E6E6", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "bold", color = "#333333"),
      strip.background = element_rect(fill = "#F4F4F4", color = NA),
      legend.position = "bottom",
      plot.margin = margin(10, 15, 10, 10)
    )
}

save_both <- function(plot, stem, width, height) {
  ggsave(
    file.path(figures_dir, paste0(stem, ".png")),
    plot,
    width = width,
    height = height,
    units = "in",
    dpi = 320,
    bg = "white"
  )
  ggsave(
    file.path(figures_dir, paste0(stem, ".pdf")),
    plot,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )
}

message("[1/4] ORA overview")
ora_source <- ora[high_confidence == TRUE][
  order(padj_global_across_5MP, -fold_enrichment),
  head(.SD, 2L),
  by = .(metaprogram, collection)
]
ora_source[, metaprogram := factor(metaprogram, levels = mp_levels)]
ora_source[, collection := factor(collection, levels = collection_levels)]
ora_source[, term_label := clean_term(term)]
ora_source[, minus_log10_global_BH := -log10(pmax(padj_global_across_5MP, 1e-300))]
fwrite(ora_source, file.path(results_dir, "08_figure1_ORA_source.tsv"), sep = "\t")

p1 <- ggplot(
  ora_source,
  aes(
    x = metaprogram,
    y = reorder(term_label, minus_log10_global_BH),
    size = minus_log10_global_BH,
    color = log2(fold_enrichment)
  )
) +
  geom_point(alpha = 0.9) +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
  scale_color_gradient2(
    low = "#DCE8F2",
    mid = "#6D8FAE",
    high = "#173B59",
    midpoint = 2,
    name = "log2 fold\nenrichment"
  ) +
  scale_size_continuous(range = c(2.5, 8), name = expression(-log[10]("global BH"))) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Primary over-representation analysis of GeneNMF meta-programs",
    subtitle = "Top two high-confidence terms per meta-program and collection; background is the collection-mapped subset of 2,000 shared HVGs",
    x = NULL,
    y = NULL
  ) +
  theme_minimal_research(10) +
  theme(axis.text.y = element_text(size = 8))
save_both(p1, "Figure_1_primary_ORA_overview", 10.5, 16)

message("[2/4] MP2-MP3 de-overlap comparison")
assign_first_theme <- function(term) {
  for (theme in names(focus_theme_regex)) {
    if (grepl(focus_theme_regex[[theme]], term, ignore.case = TRUE)) return(theme)
  }
  NA_character_
}
deoverlap[, theme := vapply(term, assign_first_theme, character(1))]
deoverlap_source <- deoverlap[
  high_confidence == TRUE & !is.na(theme)
][
  order(padj_global_across_2MP, -fold_enrichment),
  head(.SD, 2L),
  by = .(metaprogram, theme)
]
deoverlap_source[, metaprogram := factor(metaprogram, levels = c("MP2", "MP3"))]
deoverlap_source[, term_label := clean_term(term)]
deoverlap_source[, minus_log10_global_BH := -log10(pmax(padj_global_across_2MP, 1e-300))]
deoverlap_source[, theme := factor(theme, levels = names(focus_theme_regex))]
theme_labels <- c(
  COLLAGEN_ECM = "COLLAGEN / ECM",
  FOCAL_INTEGRIN_ADHESION = "FOCAL / INTEGRIN",
  ACTOMYOSIN_CONTRACTION = "CONTRACTION",
  TGFB = "TGF-BETA",
  INTERFERON = "INTERFERON",
  AP1_IMMEDIATE_EARLY = "STRESS / IEG",
  HYPOXIA = "HYPOXIA",
  NFKB_INFLAMMATION = "NF-KB"
)
deoverlap_source[, theme_label := factor(
  theme_labels[as.character(theme)],
  levels = theme_labels
)]
fwrite(deoverlap_source, file.path(results_dir, "08_figure2_MP2_MP3_deoverlap_source.tsv"), sep = "\t")

p2 <- ggplot(
  deoverlap_source,
  aes(
    x = metaprogram,
    y = reorder(term_label, minus_log10_global_BH),
    size = Count,
    color = log2(fold_enrichment)
  )
) +
  geom_point(alpha = 0.9) +
  facet_grid(theme_label ~ ., scales = "free_y", space = "free_y") +
  scale_color_gradient2(
    low = "#F2E4D7",
    mid = "#C8792A",
    high = "#6E3412",
    midpoint = 2,
    name = "log2 fold\nenrichment"
  ) +
  scale_size_continuous(range = c(2.5, 8), name = "overlap\ngenes") +
  labs(
    title = "MP2 and MP3 functional enrichment after gene de-overlap",
    subtitle = paste(
      "The 15 genes shared by MP2 and MP3 were removed before ORA.",
      "Only high-confidence terms passing within-program and cross-program BH are shown.",
      sep = "\n"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_minimal_research(10) +
  theme(axis.text.y = element_text(size = 8))
save_both(p2, "Figure_2_MP2_MP3_deoverlap", 10.5, 13)

message("[3/4] Weighted fgsea sensitivity")
fgsea_source <- fgsea[high_confidence == TRUE][
  order(padj_global_across_5MP, -NES),
  head(.SD, 2L),
  by = .(metaprogram, collection)
]
fgsea_source[, metaprogram := factor(metaprogram, levels = mp_levels)]
fgsea_source[, collection := factor(collection, levels = collection_levels)]
fgsea_source[, term_label := clean_term(term)]
fgsea_source[, minus_log10_global_BH := -log10(pmax(padj_global_across_5MP, 1e-300))]
fwrite(fgsea_source, file.path(results_dir, "08_figure3_fgsea_source.tsv"), sep = "\t")

p3 <- ggplot(
  fgsea_source,
  aes(
    x = metaprogram,
    y = reorder(term_label, minus_log10_global_BH),
    size = minus_log10_global_BH,
    color = NES
  )
) +
  geom_point(alpha = 0.9) +
  facet_grid(collection ~ ., scales = "free_y", space = "free_y") +
  scale_color_gradient(
    low = "#E5EDF4",
    high = "#244E72",
    name = "positive NES"
  ) +
  scale_size_continuous(range = c(2.5, 8), name = expression(-log[10]("global BH"))) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Weighted enrichment sensitivity using full GeneNMF loadings",
    subtitle = paste(
      "fgseaMultilevel with all 2,000 shared HVGs and scoreType='pos'.",
      "Enrichment denotes concentration near the top of a non-negative loading rank.",
      sep = "\n"
    ),
    x = NULL,
    y = NULL
  ) +
  theme_minimal_research(10) +
  theme(axis.text.y = element_text(size = 8))
save_both(p3, "Figure_3_full_loading_fgsea", 10.5, 12)

message("[4/4] Program-gene Jaccard heatmap")
jaccard[, mp_a := factor(mp_a, levels = mp_levels)]
jaccard[, mp_b := factor(mp_b, levels = rev(mp_levels))]
fwrite(jaccard, file.path(results_dir, "08_figure4_Jaccard_source.tsv"), sep = "\t")

p4 <- ggplot(jaccard, aes(x = mp_a, y = mp_b, fill = jaccard)) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(aes(label = sprintf("%.2f", jaccard)), color = "#222222", size = 3.7) +
  scale_fill_gradient(
    low = "#F3F6F8",
    high = "#2F5D8A",
    limits = c(0, 1),
    name = "Jaccard"
  ) +
  coord_equal() +
  labs(
    title = "Pairwise overlap of retained GeneNMF program genes",
    subtitle = "Jaccard index calculated from the complete retained gene sets for MP1-MP5",
    x = NULL,
    y = NULL
  ) +
  theme_minimal_research(11) +
  theme(panel.grid = element_blank())
save_both(p4, "Figure_4_program_gene_Jaccard", 6.8, 6.2)

figure_manifest <- data.table(
  figure = paste0("Figure_", 1:4),
  png = c(
    "Figure_1_primary_ORA_overview.png",
    "Figure_2_MP2_MP3_deoverlap.png",
    "Figure_3_full_loading_fgsea.png",
    "Figure_4_program_gene_Jaccard.png"
  ),
  pdf = c(
    "Figure_1_primary_ORA_overview.pdf",
    "Figure_2_MP2_MP3_deoverlap.pdf",
    "Figure_3_full_loading_fgsea.pdf",
    "Figure_4_program_gene_Jaccard.pdf"
  ),
  source_table = c(
    "08_figure1_ORA_source.tsv",
    "08_figure2_MP2_MP3_deoverlap_source.tsv",
    "08_figure3_fgsea_source.tsv",
    "08_figure4_Jaccard_source.tsv"
  ),
  purpose = c(
    "Primary ORA overview",
    "MP2-MP3 de-overlap sensitivity",
    "Full-loading fgsea sensitivity",
    "Program gene-set overlap"
  )
)
fwrite(figure_manifest, file.path(results_dir, "08_figure_manifest.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(results_dir, "08_figure_sessionInfo.txt"), useBytes = TRUE)
message("Figures completed")


