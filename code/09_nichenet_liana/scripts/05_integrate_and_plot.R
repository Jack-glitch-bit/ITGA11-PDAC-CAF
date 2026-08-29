# Environment: Windows 11 x64; R 4.4.3 (ucrt).
# Packages: data.table 1.16.0; ggplot2 3.5.1; scales 1.3.0.
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
})

module_dir <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
source(file.path(module_dir, "config", "analysis_config.R"), encoding = "UTF-8")
results_dir <- file.path(module_dir, "results")
figures_dir <- file.path(module_dir, "figures")
logs_dir <- file.path(module_dir, "logs")
dir.create(figures_dir, recursive = TRUE, showWarnings = FALSE)

liana_summary <- fread(file.path(
  results_dir,
  "10_liana_to_ecm_caf_patient_consensus.tsv"
))
liana_by_sample <- fread(file.path(
  results_dir,
  "09_liana_to_ecm_caf_by_sample.tsv.gz"
))
nichenet <- fread(file.path(
  results_dir,
  "14_nichenet_ligand_activity_hwm4_mp2.tsv"
))
source_expression <- fread(file.path(
  results_dir,
  "16_focused_ligand_source_expression.tsv"
))
receiver_receptors <- fread(file.path(
  results_dir,
  "17_focused_receptor_expression_in_ecm_caf.tsv"
))

canonical_definitions <- data.table(
  communication = c(
    "TGFB1 -> TGFBR1/TGFBR2",
    "TGFB2 -> TGFBR1/TGFBR2",
    "TGFB3 -> TGFBR1/TGFBR2"
  ),
  ligand_complex = c("TGFB1", "TGFB2", "TGFB3"),
  receptor_complex = c(
    "TGFBR1_TGFBR2",
    "TGFBR1_TGFBR2",
    "TGFBR1_TGFBR2"
  )
)
canonical_liana <- merge(
  liana_summary,
  canonical_definitions,
  by = c("ligand_complex", "receptor_complex")
)
canonical_liana[, liana_strength := -log10(pmax(median_magnitude_rank, 1e-12))]
setorder(
  canonical_liana,
  communication,
  median_magnitude_rank,
  -n_samples_magnitude_rank_lt_0_05
)
fwrite(
  canonical_liana,
  file.path(results_dir, "18_canonical_liana_summary.tsv"),
  sep = "\t"
)

primary_source_summary <- canonical_liana[
  ligand_complex %in% c("TGFB1", "TGFB2")
]
primary_source_summary <- merge(
  primary_source_summary,
  source_expression[, .(
    source_celltype = analysis_celltype,
    ligand_complex = gene,
    ligand_n_samples_pct_ge_10 = n_samples_pct_ge_10,
    ligand_median_pct_detected = median_pct_detected,
    ligand_min_pct_detected = min_pct_detected,
    ligand_max_pct_detected = max_pct_detected
  )],
  by = c("source_celltype", "ligand_complex"),
  all.x = TRUE
)
setorder(
  primary_source_summary,
  ligand_complex,
  median_magnitude_rank,
  -ligand_n_samples_pct_ge_10,
  -ligand_median_pct_detected
)
fwrite(
  primary_source_summary,
  file.path(results_dir, "20_primary_ligand_source_summary.tsv"),
  sep = "\t"
)

get_rank <- function(ligand, outcome_name) {
  nichenet[test_ligand == ligand & outcome == outcome_name, pearson_rank][1]
}
get_pearson <- function(ligand, outcome_name) {
  nichenet[test_ligand == ligand & outcome == outcome_name, pearson][1]
}
candidate_order <- c("TGFB1", "TGFB2", "TGFB3")
verdict <- data.table(
  candidate = candidate_order,
  hwm4_rank_of_436 = vapply(
    candidate_order,
    get_rank,
    integer(1),
    outcome_name = "HWM4"
  ),
  hwm4_pearson = vapply(
    candidate_order,
    get_pearson,
    numeric(1),
    outcome_name = "HWM4"
  ),
  mp2_rank_of_436 = vapply(
    candidate_order,
    get_rank,
    integer(1),
    outcome_name = "MP2"
  ),
  mp2_pearson = vapply(
    candidate_order,
    get_pearson,
    numeric(1),
    outcome_name = "MP2"
  ),
  evidence_tier = c(
    "Primary",
    "Primary",
    "Secondary/expression-supported"
  ),
  interpretation = c(
    "Best MP2 prior match and second-best HWM4 match; canonical TGFB1-TGFBR1/TGFBR2 LIANA support is strong in all six patients but distributed across several sender types.",
    "Best HWM4 prior match and fourth-best MP2 match; transcript-level source evidence is concentrated in iCAF/ECM-CAF and is less consistent than TGFB1.",
    "Fibroblast-source LIANA signal is reproducible, but the ligand-target prior poorly explains HWM4/MP2; retain as a secondary local TGF-beta-family background."
  )
)
fwrite(
  verdict,
  file.path(results_dir, "19_integrated_candidate_verdict.tsv"),
  sep = "\t"
)

focus_nichenet <- nichenet[test_ligand %in% candidate_order]
focus_nichenet[, test_ligand := factor(test_ligand, levels = rev(candidate_order))]
focus_nichenet[, outcome := factor(outcome, levels = c("HWM4", "MP2"))]

p1 <- ggplot(
  focus_nichenet,
  aes(x = pearson, y = test_ligand, fill = outcome)
) +
  geom_col(width = 0.68, position = position_dodge(width = 0.74)) +
  geom_text(
    aes(label = paste0("rank ", pearson_rank, "/436")),
    position = position_dodge(width = 0.74),
    hjust = -0.05,
    size = 3.4
  ) +
  scale_fill_manual(values = c("HWM4" = "#2E6F95", "MP2" = "#C95C54")) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.34)),
    limits = c(0, max(focus_nichenet$pearson) * 1.34)
  ) +
  labs(
    title = "NicheNet ligand activity against frozen ECM-CAF programs",
    subtitle = "Target sets were frozen HWM4 and MP2 genes; ITGA11 was not included",
    x = "Pearson correlation with the NicheNet ligand-target prior",
    y = NULL,
    fill = "Receiver program"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = "top"
  )
ggsave(
  file.path(figures_dir, "Figure_1_nichenet_program_ligand_ranks.png"),
  p1,
  width = 9.2,
  height = 5.4,
  dpi = 320,
  bg = "white"
)

source_order <- canonical_liana[
  ligand_complex == "TGFB1" & receptor_complex == "TGFBR1_TGFBR2"
][order(median_magnitude_rank), source_celltype]
canonical_liana[, source_celltype := factor(source_celltype, levels = rev(source_order))]
canonical_liana[, communication := factor(
  communication,
  levels = canonical_definitions$communication
)]

p2 <- ggplot(
  canonical_liana,
  aes(x = communication, y = source_celltype, fill = liana_strength)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(
    aes(label = paste0(
      n_samples_magnitude_rank_lt_0_05,
      "/6"
    )),
    size = 3.2
  ) +
  scale_fill_viridis_c(option = "C", direction = 1, limits = c(0, NA)) +
  labs(
    title = "Canonical TGF-beta communication to ECM-CAF",
    subtitle = "Cell labels show patients with LIANA magnitude rank < 0.05",
    x = NULL,
    y = NULL,
    fill = "-log10 median\nmagnitude rank"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 28, hjust = 1)
  )
ggsave(
  file.path(figures_dir, "Figure_2_liana_canonical_sources_heatmap.png"),
  p2,
  width = 10.5,
  height = 6.2,
  dpi = 320,
  bg = "white"
)

tgfb1_patient <- liana_by_sample[
  ligand_complex == "TGFB1" &
    receptor_complex == "TGFBR1_TGFBR2"
]
if (!"source_celltype" %in% colnames(tgfb1_patient)) {
  tgfb1_patient <- merge(
    tgfb1_patient,
    unique(liana_summary[, .(source, source_celltype)]),
    by = "source",
    all.x = TRUE
  )
}
tgfb1_patient[, source_celltype := factor(source_celltype, levels = rev(source_order))]
tgfb1_patient[, sample_name := factor(
  sample_name,
  levels = paste0("PDAC", 1:6)
)]
tgfb1_patient[, liana_strength := -log10(pmax(magnitude_rank, 1e-12))]

p3 <- ggplot(
  tgfb1_patient,
  aes(x = sample_name, y = source_celltype, fill = liana_strength)
) +
  geom_tile(color = "white", linewidth = 0.45) +
  geom_text(
    aes(label = number(magnitude_rank, accuracy = 0.001)),
    size = 3.1
  ) +
  scale_fill_viridis_c(option = "C", direction = 1) +
  labs(
    title = "Patient-specific TGFB1 -> TGFBR1/TGFBR2 LIANA ranks",
    subtitle = "Numbers are LIANA magnitude ranks; smaller values indicate stronger consensus support",
    x = NULL,
    y = NULL,
    fill = "-log10\nrank"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold"),
    panel.grid = element_blank()
  )
ggsave(
  file.path(figures_dir, "Figure_3_patient_specific_tgfb1_liana.png"),
  p3,
  width = 8.7,
  height = 6.2,
  dpi = 320,
  bg = "white"
)

checks <- data.table(
  check = c(
    "verdict_has_five_candidates",
    "tgfb1_hwm4_rank_2",
    "tgfb1_mp2_rank_1",
    "tgfb2_hwm4_rank_1",
    "tgfb2_mp2_rank_4",
    "receiver_tgfbr1_all_patients",
    "receiver_tgfbr2_all_patients",
    "three_figures_exist"
  ),
  passed = c(
    nrow(verdict) == 5L,
    verdict[candidate == "TGFB1", hwm4_rank_of_436] == 2L,
    verdict[candidate == "TGFB1", mp2_rank_of_436] == 1L,
    verdict[candidate == "TGFB2", hwm4_rank_of_436] == 1L,
    verdict[candidate == "TGFB2", mp2_rank_of_436] == 4L,
    receiver_receptors[gene == "TGFBR1", n_samples_pct_ge_10] == 6L,
    receiver_receptors[gene == "TGFBR2", n_samples_pct_ge_10] == 6L,
    all(file.exists(file.path(
      figures_dir,
      c(
        "Figure_1_nichenet_program_ligand_ranks.png",
        "Figure_2_liana_canonical_sources_heatmap.png",
        "Figure_3_patient_specific_tgfb1_liana.png"
      )
    )))
  )
)
fwrite(checks, file.path(results_dir, "99_integration_validation_checks.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(logs_dir, "sessionInfo_integration.txt"))

if (!all(checks$passed)) {
  stop("One or more integration validation checks failed.")
}

cat("Integration and figures completed.\n")
print(verdict)
