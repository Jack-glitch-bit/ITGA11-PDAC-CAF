#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, scipen = 999)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript 02_make_figures.R <module_root>")
}
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
result_dir <- file.path(module_root, "results")
figure_dir <- file.path(module_root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

coverage <- fread(file.path(result_dir, "01_state_coverage_summary.tsv"))
effects <- fread(file.path(result_dir, "02_within_patient_state_effects.tsv"))
meta <- fread(file.path(result_dir, "03_state_meta_summary.tsv"))
two_part <- fread(file.path(result_dir, "04_UCell_two_part_state_summary.tsv"))

state_levels <- c("COL11A1/CTHRC1", "C7/APOD", "C3/IGF1")
state_colors <- c(
  "COL11A1/CTHRC1" = "#B4473D",
  "C7/APOD" = "#4C78A8",
  "C3/IGF1" = "#54A24B"
)
score_labels <- c(
  UCell = "UCell (primary)",
  NMF_absolute = "NMF absolute",
  NMF_fraction = "NMF fraction"
)
theme_set(theme_classic(base_size = 11))

coverage[, state_short := factor(state_short, levels = state_levels)]
coverage_long <- melt(
  coverage,
  id.vars = c("local_audit_label", "state_short"),
  measure.vars = c("primary20_patient_n", "strict30_patient_n", "detected_only_patient_n"),
  variable.name = "criterion",
  value.name = "patient_n"
)
coverage_long[, criterion := factor(
  criterion,
  levels = c("primary20_patient_n", "strict30_patient_n", "detected_only_patient_n"),
  labels = c("Primary ≥20", "Strict ≥30", "ITGA11+ ≥15")
)]
p_coverage <- ggplot(coverage_long, aes(state_short, patient_n, fill = criterion)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7) +
  geom_text(
    aes(label = patient_n),
    position = position_dodge(width = 0.78),
    vjust = -0.3,
    size = 3.3
  ) +
  scale_fill_manual(values = c("#4C78A8", "#F2CF5B", "#B279A2")) +
  scale_y_continuous(limits = c(0, 20), breaks = seq(0, 20, 5), expand = expansion(mult = c(0, 0.03))) +
  labs(
    x = NULL,
    y = "Eligible tumor samples",
    fill = NULL,
    title = "Patient coverage for within-state validation"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1), legend.position = "top")
ggsave(file.path(figure_dir, "01_patient_state_coverage.png"), p_coverage, width = 7.6, height = 4.7, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "01_patient_state_coverage.pdf"), p_coverage, width = 7.6, height = 4.7, device = cairo_pdf, bg = "white")

effects_primary <- effects[
  score_type == "UCell" &
    program %in% c("MP2", "MP3") &
    eligible_primary20 == TRUE &
    is.finite(rho_all_cells)
]
effects_primary[, state_short := factor(state_short, levels = state_levels)]
effects_primary[, program := factor(program, levels = c("MP2", "MP3"))]
meta_primary <- meta[
  threshold == "primary20" &
    score_type == "UCell" &
    program %in% c("MP2", "MP3")
]
meta_primary[, state_short := factor(state_short, levels = state_levels)]
meta_primary[, program := factor(program, levels = c("MP2", "MP3"))]

p_primary <- ggplot(effects_primary, aes(state_short, rho_all_cells, color = state_short)) +
  geom_hline(yintercept = 0, color = "grey65", linetype = 2) +
  geom_jitter(width = 0.12, height = 0, alpha = 0.65, size = 1.9) +
  geom_errorbar(
    data = meta_primary,
    aes(x = state_short, ymin = random_effects_CI_low, ymax = random_effects_CI_high),
    inherit.aes = FALSE,
    width = 0.13,
    linewidth = 0.8,
    color = "black"
  ) +
  geom_point(
    data = meta_primary,
    aes(x = state_short, y = random_effects_rho),
    inherit.aes = FALSE,
    shape = 23,
    fill = "white",
    color = "black",
    size = 3.1,
    stroke = 0.9
  ) +
  facet_wrap(~program, nrow = 1) +
  scale_color_manual(values = state_colors, guide = "none") +
  coord_cartesian(ylim = c(-0.7, 0.7)) +
  labs(
    x = NULL,
    y = "Within-patient/state Spearman rho",
    title = "ITGA11 associations within fibroblast states",
    subtitle = "UCell primary analysis; points are patients, diamonds are random-effects estimates"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
ggsave(file.path(figure_dir, "02_primary_UCell_within_state_MP2_MP3.png"), p_primary, width = 9.2, height = 4.8, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "02_primary_UCell_within_state_MP2_MP3.pdf"), p_primary, width = 9.2, height = 4.8, device = cairo_pdf, bg = "white")

meta_compare <- meta[
  threshold == "primary20" &
    program %in% c("MP2", "MP3") &
    is.finite(random_effects_rho)
]
meta_compare[, state_short := factor(state_short, levels = state_levels)]
meta_compare[, score_type := factor(score_type, levels = names(score_labels), labels = score_labels)]
meta_compare[, program := factor(program, levels = c("MP2", "MP3"))]
p_compare <- ggplot(meta_compare, aes(random_effects_rho, state_short, color = score_type)) +
  geom_vline(xintercept = 0, color = "grey70", linetype = 2) +
  geom_errorbarh(
    aes(xmin = random_effects_CI_low, xmax = random_effects_CI_high),
    position = position_dodge(width = 0.55),
    height = 0.12,
    linewidth = 0.7
  ) +
  geom_point(position = position_dodge(width = 0.55), size = 2.5) +
  facet_wrap(~program, nrow = 1) +
  scale_color_manual(values = c("#111111", "#E45756", "#4C78A8")) +
  coord_cartesian(xlim = c(-0.45, 0.45)) +
  labs(
    x = "Random-effects Spearman rho",
    y = NULL,
    color = NULL,
    title = "Projection-method comparison within fibroblast states"
  ) +
  theme(legend.position = "top")
ggsave(file.path(figure_dir, "03_score_method_comparison_MP2_MP3.png"), p_compare, width = 9.4, height = 4.7, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "03_score_method_comparison_MP2_MP3.pdf"), p_compare, width = 9.4, height = 4.7, device = cairo_pdf, bg = "white")

two_primary <- two_part[
  threshold == "primary20" &
    program %in% c("MP2", "MP3")
]
two_primary[, state_short := factor(state_short, levels = state_levels)]
two_primary[, program := factor(program, levels = c("MP2", "MP3"))]
p_detect <- ggplot(two_primary, aes(state_short, detection_logit_beta_per_1SD, color = state_short)) +
  geom_hline(yintercept = 0, color = "grey65", linetype = 2) +
  geom_errorbar(aes(ymin = detection_logit_CI_low, ymax = detection_logit_CI_high), width = 0.12) +
  geom_point(size = 2.6) +
  facet_wrap(~program, nrow = 1) +
  scale_color_manual(values = state_colors, guide = "none") +
  labs(
    x = NULL,
    y = "Detection logit beta per 1 SD",
    title = "ITGA11 detection component"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
p_positive <- ggplot(
  two_primary[is.finite(detected_only_random_effects_rho)],
  aes(state_short, detected_only_random_effects_rho, color = state_short)
) +
  geom_hline(yintercept = 0, color = "grey65", linetype = 2) +
  geom_errorbar(aes(ymin = detected_only_CI_low, ymax = detected_only_CI_high), width = 0.12) +
  geom_point(size = 2.6) +
  facet_wrap(~program, nrow = 1) +
  scale_color_manual(values = state_colors, guide = "none") +
  labs(
    x = NULL,
    y = "Detected-only Spearman rho",
    title = "ITGA11-positive expression component"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
p_two <- p_detect / p_positive + plot_annotation(
  title = "Two-part ITGA11 analysis within fibroblast states",
  subtitle = "Detected-only estimates are shown only when at least 3 patient strata support meta-analysis"
)
ggsave(file.path(figure_dir, "04_two_part_within_state_MP2_MP3.png"), p_two, width = 9.4, height = 8.2, dpi = 320, bg = "white")
ggsave(file.path(figure_dir, "04_two_part_within_state_MP2_MP3.pdf"), p_two, width = 9.4, height = 8.2, device = cairo_pdf, bg = "white")
