#!/usr/bin/env Rscript

# Static research figures for the GeneNMF reconstruction.
# Chart contract:
# - Final surface: PNG/PDF files inside the requested NMF module.
# - Questions: program quality/coverage, program gene identity,
#   score-method concordance, and patient-level ITGA11 association.
# - Families: dot/bar comparison and heatmaps; no trend or causal chart.
# - Palette: restrained blue/gold/orange/olive/pink roots plus neutral gray.
# - QA: explicit titles/subtitles, honest fixed limits for correlations, and
#   numeric labels in matrices.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

options(stringsAsFactors = FALSE, width = 180)

args0 <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args0, value = TRUE)
if (length(script_arg) != 1L) stop("Cannot resolve script path")
script_path <- normalizePath(sub("^--file=", "", script_arg), winslash = "/", mustWork = TRUE)
module_dir <- dirname(dirname(script_path))

results_dir <- file.path(module_dir, "results")
figures_dir <- file.path(module_dir, "figures")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

palette_mp <- c(
  MP1 = "#3266A8",
  MP2 = "#D89B24",
  MP3 = "#D46A35",
  MP4 = "#718A3A",
  MP5 = "#B85C82"
)
ink <- "#252A31"
grid <- "#E1E5EA"
neutral <- "#9099A5"

theme_nmf <- function(base_size = 11) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(
      plot.title = element_text(face = "bold", color = ink, size = rel(1.2)),
      plot.subtitle = element_text(color = "#59616B", margin = margin(b = 8)),
      plot.caption = element_text(color = "#707984", hjust = 0),
      axis.title = element_text(color = ink),
      axis.text = element_text(color = ink),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(color = grid, linewidth = 0.3),
      strip.text = element_text(face = "bold", color = ink),
      legend.position = "top",
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA)
    )
}

save_both <- function(plot, stem, width, height) {
  ggsave(
    filename = file.path(figures_dir, paste0(stem, ".png")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = 320,
    bg = "white"
  )
  ggsave(
    filename = file.path(figures_dir, paste0(stem, ".pdf")),
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = cairo_pdf,
    bg = "white"
  )
}

labels_tbl <- data.table(
  metaprogram = paste0("MP", 1:5),
  working_label = c(
    "MMP11/TGFBI/POSTN matrix-remodeling",
    "IFN/AP-1/contractile-matrix mixed",
    "AP-1/immediate-early stress",
    "CXCL14/COMP/MATN3 contractile matrix",
    "COL14A1/C7/PTGDS matrix-support/complement-like"
  ),
  basis = c(
    "Top genes include MMP11, TGFBI, COL5A3, POSTN and COL7A1.",
    "Top genes include IFI6, ISG15, JUN, FOS, COMP, ACTG2, CNN1 and ACTA2.",
    "Top genes include ATF3, FOSB, HSPA1B, JUN, FOS, EGR1 and NR4A1.",
    "Top genes include CXCL14, COMP, MATN3, ELN, SEMA3C and IGFBP3.",
    "Top genes include C7, PTGDS, COL14A1, C3, RARRES1 and SPARCL1."
  ),
  caveat = c(
    "Working functional label; not a fixed CAF subtype.",
    "Mixed program; do not interpret as one pathway or as causal activation.",
    "May partly reflect dissociation or acute-response effects.",
    "Working functional label with overlap across matrix programs.",
    "Low sample coverage in the primary nMP=5 solution; interpret cautiously."
  )
)
fwrite(labels_tbl, file.path(results_dir, "13_primary_metaprogram_working_labels.tsv"), sep = "\t")

metrics <- fread(file.path(results_dir, "04_primary_metaprogram_metrics.tsv"))
metrics <- merge(metrics, labels_tbl, by = "metaprogram", all.x = TRUE)
metrics[, metaprogram := factor(metaprogram, levels = paste0("MP", 5:1))]

p_coverage <- ggplot(metrics, aes(x = sampleCoverage, y = metaprogram)) +
  geom_segment(aes(x = 0, xend = sampleCoverage, yend = metaprogram), color = grid, linewidth = 1.4) +
  geom_point(aes(color = metaprogram), size = 3.2) +
  scale_color_manual(values = palette_mp, guide = "none") +
  scale_x_continuous(limits = c(0, 1.04), breaks = seq(0, 1, 0.25), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "GeneNMF meta-program sample coverage",
    subtitle = "Tumor samples contributing component programs (six total)",
    x = "Sample coverage",
    y = NULL
  ) +
  theme_nmf()

p_silhouette <- ggplot(metrics, aes(x = silhouette, y = metaprogram)) +
  geom_segment(aes(x = 0, xend = silhouette, yend = metaprogram), color = grid, linewidth = 1.4) +
  geom_point(aes(color = metaprogram), size = 3.2) +
  scale_color_manual(values = palette_mp, guide = "none") +
  scale_x_continuous(limits = c(0, max(0.55, max(metrics$silhouette) * 1.08)), expand = expansion(mult = c(0, 0.01))) +
  labs(
    title = "GeneNMF meta-program separation",
    subtitle = "Component-program cluster silhouette; higher is better",
    x = "Silhouette width",
    y = NULL
  ) +
  theme_nmf()

p_metrics <- p_coverage + p_silhouette +
  plot_annotation(
    caption = "Source: GSE212966 original res0.2 ECM-CAF; GeneNMF 0.9.2; primary nMP=5."
  )
save_both(p_metrics, "Figure_1_primary_metaprogram_metrics", 10.5, 4.8)

weights <- fread(file.path(results_dir, "05_primary_metaprogram_genes_weights.tsv"))[
  rank <= 12
]
weights[, gene_plot := factor(
  paste(metaprogram, gene, sep = "__"),
  levels = rev(paste(metaprogram, gene, sep = "__"))
)]

p_genes <- ggplot(weights, aes(x = weight, y = gene_plot, fill = metaprogram)) +
  geom_col(width = 0.72, color = "white", linewidth = 0.2) +
  facet_wrap(~metaprogram, scales = "free_y", ncol = 5) +
  scale_fill_manual(values = palette_mp, guide = "none") +
  scale_y_discrete(labels = function(x) sub("^.*__", "", x)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(
    title = "Top weighted genes in the primary GeneNMF meta-programs",
    subtitle = "Twelve highest consensus weights per program; ITGA11 was excluded before NMF",
    x = "Consensus gene weight",
    y = NULL,
    caption = "ITGB1 was handled as an ordinary gene and was not selected as a shared HVG."
  ) +
  theme_nmf(9.5) +
  theme(
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 7.7),
    strip.text = element_text(size = 10)
  )
save_both(p_genes, "Figure_2_primary_metaprogram_top_genes", 14.5, 7.2)

concordance <- fread(file.path(results_dir, "08_score_type_concordance.tsv"))
concordance[, pair := paste(score_1, score_2, sep = " vs ")]
concordance[, pair := factor(pair, levels = c(
  "absolute vs UCell",
  "fraction vs UCell",
  "absolute vs fraction"
))]
concordance[, metaprogram := factor(metaprogram, levels = rev(paste0("MP", 1:5)))]

p_concordance <- ggplot(
  concordance,
  aes(x = pair, y = metaprogram, fill = spearman_rho_tumor_ECM_CAF)
) +
  geom_tile(color = "white", linewidth = 0.8) +
  geom_text(
    aes(label = sprintf("%.2f", spearman_rho_tumor_ECM_CAF)),
    color = ink,
    size = 3.5
  ) +
  scale_fill_gradient(low = "#F4F6F8", high = "#3266A8", limits = c(0, 1), name = "Spearman ρ") +
  labs(
    title = "Concordance of three program scoring methods",
    subtitle = "Tumor ECM-CAF cells (n=3,616); UCell is primary and NMF fraction is the secondary compositional score",
    x = "Score comparison",
    y = NULL,
    caption = "Lower fraction–UCell concordance for MP1/MP2 reflects the sum-to-one constraint of fractions."
  ) +
  theme_nmf() +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )
save_both(p_concordance, "Figure_3_score_method_concordance", 8.4, 5.5)

assoc <- fread(file.path(results_dir, "11_ITGA11_program_patient_associations.tsv"))[
  score_type == "UCell"
]
assoc[, metaprogram := factor(metaprogram, levels = rev(paste0("MP", 1:5)))]
assoc[, sample_name := factor(sample_name, levels = paste0("PDAC", 1:6))]
assoc_median <- assoc[
  ,
  .(spearman_rho = median(spearman_rho, na.rm = TRUE)),
  by = metaprogram
]

p_assoc <- ggplot(assoc, aes(x = spearman_rho, y = metaprogram, color = metaprogram)) +
  geom_vline(xintercept = 0, color = neutral, linewidth = 0.6, linetype = "dashed") +
  geom_point(
    aes(shape = sample_name),
    size = 2.8,
    stroke = 0.7,
    position = position_jitter(width = 0, height = 0.07, seed = 20260723)
  ) +
  geom_point(
    data = assoc_median,
    aes(x = spearman_rho, y = metaprogram),
    inherit.aes = FALSE,
    shape = 23,
    size = 3.7,
    fill = "white",
    color = ink,
    stroke = 0.9
  ) +
  scale_color_manual(values = palette_mp, guide = "none") +
  scale_shape_manual(
    values = c(PDAC1 = 16, PDAC2 = 17, PDAC3 = 15, PDAC4 = 3, PDAC5 = 7, PDAC6 = 8),
    name = "Patient"
  ) +
  scale_x_continuous(limits = c(-0.45, 0.45), breaks = seq(-0.4, 0.4, 0.2)) +
  labs(
    title = "Patient-level association between ITGA11 expression and UCell programs",
    subtitle = "Six within-patient Spearman correlations; diamonds show the patient median",
    x = "Spearman ρ",
    y = NULL,
    caption = "Each patient is one biological replicate. Associations describe covariation, not ITGA11-driven causality."
  ) +
  theme_nmf() +
  theme(legend.position = "top")
save_both(p_assoc, "Figure_4_ITGA11_UCell_patient_associations", 8.8, 5.8)
chart_map <- data.table(
  figure = paste0("Figure_", 1:4),
  question = c(
    "How broadly and cleanly are the primary meta-programs represented across tumor samples?",
    "Which genes define each primary meta-program?",
    "How concordant are raw NMF coefficients, compositional fractions, and UCell scores?",
    "Which reconstructed programs covary with continuous ITGA11 expression within each patient?"
  ),
  chart_family = c("comparison/dot", "comparison/ranked bars", "matrix/heatmap", "relationship/faceted dot"),
  source_table = c(
    "04_primary_metaprogram_metrics.tsv",
    "05_primary_metaprogram_genes_weights.tsv",
    "08_score_type_concordance.tsv",
    "11_ITGA11_program_patient_associations.tsv"
  ),
  takeaway_boundary = c(
    "Coverage and separation are program-specific.",
    "Labels are working functional descriptions, not fixed subtypes.",
    "UCell and raw coefficients agree, while fractions can diverge through compositional closure.",
    "Associations are continuous and patient-stratified; they do not prove mechanism."
  )
)
fwrite(chart_map, file.path(results_dir, "14_figure_chart_map.tsv"), sep = "\t")

message("All static figures and summary tables completed.")
