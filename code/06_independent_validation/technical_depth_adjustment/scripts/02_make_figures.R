#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE, scipen = 999)
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript 02_make_figures.R <module_root>")
module_root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
result_dir <- file.path(module_root, "results"); figure_dir <- file.path(module_root, "figures")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
coverage <- fread(file.path(result_dir, "01_state_technical_coverage_summary.tsv"))
effects <- fread(file.path(result_dir, "02_patient_state_adjusted_effects.tsv"))
meta <- fread(file.path(result_dir, "03_adjusted_meta_summary.tsv"))
state_order <- c("COL11A1/CTHRC1", "C7/APOD", "C3/IGF1")
coverage[, state_short := factor(state_short, levels = state_order)]
coverage_long <- melt(coverage, id.vars = c("local_audit_label", "state_short"),
  measure.vars = c("primary20_3_3_patient_n", "strict30_5_5_patient_n"),
  variable.name = "threshold", value.name = "eligible_patients")
p1 <- ggplot(coverage_long, aes(state_short, eligible_patients, fill = threshold)) +
  geom_col(position = "dodge") + theme_classic(base_size = 14) +
  labs(title = "Patient coverage for the prespecified depth-adjusted model", x = NULL, y = "Eligible tumor samples", fill = NULL)
primary <- effects[eligible_primary20_3_3 == TRUE & stable == TRUE]
primary[, state_short := factor(state_short, levels = state_order)]
summary <- meta[threshold == "primary20_3_3"]
summary[, state_short := factor(state_short, levels = state_order)]
p2 <- ggplot(primary, aes(state_short, beta)) + geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
  geom_jitter(width = 0.08, alpha = 0.6) +
  geom_errorbar(data = summary, aes(x = state_short, y = random_effects_beta, ymin = random_effects_CI_low,
    ymax = random_effects_CI_high), inherit.aes = FALSE, width = 0.12) +
  geom_point(data = summary, aes(x = state_short, y = random_effects_beta), inherit.aes = FALSE,
    shape = 23, fill = "white", size = 4) + theme_classic(base_size = 14) +
  labs(title = "MP2 association with ITGA11 detection after sequencing-depth adjustment",
    x = NULL, y = "Logit beta per 1 SD MP2 UCell")
plots <- list("01_technical_adjustment_coverage" = p1, "02_count_adjusted_MP2" = p2)
for (nm in names(plots)) {
  ggsave(file.path(figure_dir, paste0(nm, ".png")), plots[[nm]], width = 9, height = 6, dpi = 240, bg = "white")
  ggsave(file.path(figure_dir, paste0(nm, ".pdf")), plots[[nm]], width = 9, height = 6, device = cairo_pdf, bg = "white")
}
