#!/usr/bin/env Rscript
# Runtime: R 4.4.3; qs 0.26.3; SeuratObject 5.0.2; data.table 1.16.0;
# ggplot2 3.5.1; patchwork 1.2.0; scales 1.3.0. Parameters: config/analysis_config.R.

options(stringsAsFactors = FALSE, scipen = 999)
set.seed(20260724)

suppressPackageStartupMessages({
  library(qs)
  library(SeuratObject)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 03_make_figures.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
result_dir <- file.path(module_root, "results")
object_path <- file.path(module_root, "objects", "CRA001160_clean_stromal_with_frozen_MP_scores.qs")
figure_dir <- file.path(module_root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

labels <- fread(file.path(module_root, "config", "frozen_program_labels.tsv"))
overlap <- fread(file.path(result_dir, "01_gene_overlap_QC.tsv"))
concord <- fread(file.path(result_dir, "02_score_concordance.tsv"))
within <- fread(file.path(result_dir, "04_ITGA11_program_within_patient.tsv"))
meta <- fread(file.path(result_dir, "04_ITGA11_program_meta_summary.tsv"))
state <- fread(file.path(result_dir, "05_patient_state_program_medians.tsv"))
obj <- qread(object_path)

theme_set(theme_classic(base_size = 11))
program_levels <- paste0("MP", 1:5)
analysis_programs <- "MP2"
program_colors <- c(MP1 = "#4C78A8", MP2 = "#E45756", MP3 = "#54A24B", MP4 = "#F2CF5B", MP5 = "#B279A2")

overlap[, program := factor(program, levels = program_levels)]
p_cov1 <- ggplot(overlap, aes(program, frozen_weight_retained, fill = program)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  geom_text(aes(label = percent(frozen_weight_retained, accuracy = 0.1)), vjust = -0.35, size = 3.2) +
  scale_fill_manual(values = program_colors) +
  scale_y_continuous(labels = percent, limits = c(0, 1.05), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "Frozen NMF weight retained", title = "Frozen program gene coverage in CRA001160")
p_cov2 <- ggplot(overlap, aes(program, UCell_gene_fraction, fill = program)) +
  geom_col(width = 0.72, show.legend = FALSE) +
  geom_text(aes(label = paste0(shared_UCell_gene_n, "/", frozen_UCell_gene_n)), vjust = -0.35, size = 3.2) +
  scale_fill_manual(values = program_colors) +
  scale_y_continuous(labels = percent, limits = c(0, 1.05), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "UCell genes detected", title = "Frozen UCell signature coverage")
p_cov <- p_cov1 + p_cov2 + plot_annotation(tag_levels = "A")
ggsave(file.path(figure_dir, "01_projection_gene_coverage.png"), p_cov, width = 9, height = 4.2, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "01_projection_gene_coverage.pdf"), p_cov, width = 9, height = 4.2, device = cairo_pdf, bg = "white")

concord_core <- concord[compartment == "fibroblast_core"]
concord_core[, program := factor(program, levels = program_levels)]
concord_measure_cols <- c(
  "spearman_UCell_vs_NMF_absolute",
  "spearman_NMF_absolute_l1_vs_rawW",
  "spearman_UCell_vs_fraction"
)
concord_core[, (concord_measure_cols) := lapply(.SD, as.numeric), .SDcols = concord_measure_cols]
concord_long <- melt(
  concord_core,
  id.vars = c("compartment", "program", "n_cells"),
  measure.vars = c(
    "spearman_UCell_vs_NMF_absolute",
    "spearman_NMF_absolute_l1_vs_rawW",
    "spearman_UCell_vs_fraction"
  ),
  variable.name = "comparison",
  value.name = "rho"
)
comparison_labels <- c(
  spearman_UCell_vs_NMF_absolute = "UCell vs NMF absolute",
  spearman_NMF_absolute_l1_vs_rawW = "L1-renormalized vs raw shared W",
  spearman_UCell_vs_fraction = "UCell vs NMF fraction"
)
concord_long[, comparison := factor(comparison, levels = names(comparison_labels), labels = comparison_labels)]
p_conc <- ggplot(concord_long, aes(program, rho, color = program)) +
  geom_hline(yintercept = 0, color = "grey80") +
  geom_point(size = 2.8) +
  geom_line(aes(group = comparison), color = "grey75", linewidth = 0.45) +
  facet_wrap(~comparison, nrow = 1) +
  scale_color_manual(values = program_colors, guide = "none") +
  coord_cartesian(ylim = c(-1, 1)) +
  labs(x = NULL, y = "Spearman rho", title = "Score concordance in the frozen fibroblast-core subset")
ggsave(file.path(figure_dir, "02_score_concordance.png"), p_conc, width = 10.5, height = 3.8, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "02_score_concordance.pdf"), p_conc, width = 10.5, height = 3.8, device = cairo_pdf, bg = "white")

emb <- as.data.table(Embeddings(obj, "umap"), keep.rownames = "cell")
setnames(emb, c("cell", "UMAP_1", "UMAP_2"))
md <- as.data.table(obj@meta.data, keep.rownames = "cell")
um <- merge(emb, md[, .(cell, analysis_compartment, local_audit_label, ITGA11_log1p, MP2_UCell)], by = "cell")
um <- um[sample(.N)]

feature_plot <- function(field, title) {
  ggplot(um, aes(UMAP_1, UMAP_2, color = .data[[field]])) +
    geom_point(size = 0.22, alpha = 0.8) +
    scale_color_viridis_c(option = "magma", direction = -1, oob = squish) +
    coord_equal() +
    theme_void(base_size = 10) +
    theme(plot.title = element_text(hjust = 0.5), legend.position = "right") +
    labs(color = NULL, title = title)
}
p_umap <- feature_plot("ITGA11_log1p", "ITGA11 log-normalized expression") +
  feature_plot("MP2_UCell", "MP2 adhesion/contractile ECM") +
  plot_annotation(title = "Frozen program projection across CRA001160 clean stroma", tag_levels = "A")
ggsave(file.path(figure_dir, "03_frozen_program_UMAP.png"), p_umap, width = 8.4, height = 4.1, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "03_frozen_program_UMAP.pdf"), p_umap, width = 8.4, height = 4.1, device = cairo_pdf, bg = "white")

within_u <- within[score_type == "UCell" & is.finite(rho_all_cells)]
within_u[, program := factor(program, levels = analysis_programs)]
meta_u <- meta[score_type == "UCell"]
meta_u[, program := factor(program, levels = analysis_programs)]
p_rho <- ggplot(within_u, aes(program, rho_all_cells, color = program)) +
  geom_hline(yintercept = 0, color = "grey65", linetype = 2) +
  geom_jitter(width = 0.13, height = 0, alpha = 0.62, size = 1.8) +
  geom_errorbar(
    data = meta_u,
    aes(x = program, ymin = random_effects_CI_low, ymax = random_effects_CI_high),
    width = 0.13, linewidth = 0.8, color = "black", inherit.aes = FALSE
  ) +
  geom_point(
    data = meta_u,
    aes(x = program, y = random_effects_rho),
    shape = 23, fill = "white", color = "black", size = 3.2, stroke = 0.9,
    inherit.aes = FALSE
  ) +
  scale_color_manual(values = program_colors, guide = "none") +
  coord_cartesian(ylim = c(-0.65, 0.65)) +
  labs(
    x = NULL,
    y = "Within-patient Spearman rho",
    title = "ITGA11–MP2 association across eligible CRA001160 tumor samples",
    subtitle = "Points: patients; diamonds and bars: random-effects estimate and 95% CI"
  )
ggsave(file.path(figure_dir, "04_patient_ITGA11_program_correlations.png"), p_rho, width = 7.5, height = 5.1, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "04_patient_ITGA11_program_correlations.pdf"), p_rho, width = 7.5, height = 5.1, device = cairo_pdf, bg = "white")

state <- state[local_audit_label %in% c(
  "COL11A1-CTHRC1 matrix CAF", "C7-APOD fibroblast", "C3-IGF1 fibroblast"
)]
state_long <- melt(
  state,
  id.vars = c("sample_name", "local_audit_label", "n_cells", "ITGA11_detection_fraction", "median_ITGA11_log1p"),
  measure.vars = paste0(analysis_programs, "_UCell"),
  variable.name = "program",
  value.name = "patient_state_median_UCell"
)
state_long[, program := sub("_UCell$", "", program)]
state_long[, program := factor(program, levels = analysis_programs)]
state_short <- c(
  "C3-IGF1 fibroblast" = "C3/IGF1",
  "C7-APOD fibroblast" = "C7/APOD",
  "COL11A1-CTHRC1 matrix CAF" = "COL11A1/CTHRC1"
)
state_long[, state_label := unname(state_short[as.character(local_audit_label)])]
p_state <- ggplot(state_long, aes(state_label, patient_state_median_UCell, color = program)) +
  geom_boxplot(outlier.shape = NA, width = 0.62, color = "grey55", fill = "white") +
  geom_jitter(width = 0.13, alpha = 0.65, size = 1.4) +
  facet_wrap(~program, scales = "free_y", nrow = 1) +
  scale_color_manual(values = program_colors, guide = "none") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)) +
  labs(
    x = NULL,
    y = "Patient-state median UCell score",
    title = "Frozen MP2 scores across locally curated fibroblast states",
    subtitle = "Each point is one tumor sample–state combination"
  )
ggsave(file.path(figure_dir, "05_programs_by_local_fibroblast_state.png"), p_state, width = 7.5, height = 4.8, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "05_programs_by_local_fibroblast_state.pdf"), p_state, width = 7.5, height = 4.8, device = cairo_pdf, bg = "white")
