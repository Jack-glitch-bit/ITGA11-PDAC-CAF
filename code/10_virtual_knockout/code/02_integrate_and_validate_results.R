#!/usr/bin/env Rscript
# Integrate five KO results from two independent networks.
# Distance is perturbation magnitude and does not encode expression direction.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

options(stringsAsFactors = FALSE, width = 180, scipen = 999)
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- sub("^--file=", "", script_arg)
source(file.path(dirname(dirname(script_path)), "config", "analysis_config.R"), encoding = "UTF-8")

message("[1/5] Combining ten KO result tables")
files <- unlist(lapply(names(cohort_inputs), function(cohort) {
  file.path(outputs_dir, cohort, paste0("KO_", target_genes, "_differential_regulation.tsv.gz"))
}))
if (any(!file.exists(files))) stop("Incomplete KO results: ", paste(files[!file.exists(files)], collapse = "; "))
all_dr <- rbindlist(lapply(files, fread), use.names = TRUE)
fwrite(all_dr, file.path(outputs_dir, "01_all_KO_differential_regulation.tsv.gz"), sep = "\t")
fwrite(all_dr[perturbation_rank <= 100], file.path(outputs_dir, "02_all_KO_top100_perturbed_genes.tsv"), sep = "\t")

message("[2/5] Computing cross-cohort concordance")
cross <- dcast(all_dr, KO_target + gene ~ cohort,
               value.var = c("distance", "perturbation_percentile", "p.adj"))
fwrite(cross, file.path(outputs_dir, "03_cross_cohort_gene_level_comparison.tsv.gz"), sep = "\t")

universe_n <- uniqueN(all_dr$gene)
concordance <- rbindlist(lapply(target_genes, function(target) {
  x <- cross[KO_target == target]
  top_g <- x[order(-perturbation_percentile_GSE212966)][1:100, gene]
  top_c <- x[order(-perturbation_percentile_CRA001160)][1:100, gene]
  overlap <- length(intersect(top_g, top_c))
  fisher_p <- fisher.test(matrix(c(overlap, 100 - overlap, 100 - overlap,
                                   universe_n - 200 + overlap), nrow = 2))$p.value
  data.table(
    KO_target = target,
    shared_gene_n = nrow(x),
    distance_spearman_rho = cor(x$distance_GSE212966, x$distance_CRA001160, method = "spearman"),
    percentile_spearman_rho = cor(x$perturbation_percentile_GSE212966,
                                  x$perturbation_percentile_CRA001160, method = "spearman"),
    top100_overlap_n = overlap,
    top100_overlap_fisher_p = fisher_p,
    significant_FDR05_overlap_n = sum(x$p.adj_GSE212966 < .05 & x$p.adj_CRA001160 < .05)
  )
}))
concordance[, top100_overlap_fisher_FDR := p.adjust(top100_overlap_fisher_p, method = "BH")]
fwrite(concordance, file.path(outputs_dir, "04_cross_cohort_KO_concordance_summary.tsv"), sep = "\t")

message("[3/5] Summarizing predefined program perturbation")
programs <- fread(file.path(derived_dir, "02_frozen_program_gene_sets.tsv"))[eligible_in_both == TRUE]
programs <- unique(programs[, .(program, gene)])
program_summary <- rbindlist(lapply(split(all_dr, by = c("cohort", "KO_target"), keep.by = TRUE), function(x) {
  rbindlist(lapply(unique(programs$program), function(p) {
    pg <- intersect(programs[program == p, gene], x$gene)
    inside <- x[gene %in% pg]
    outside <- x[!gene %in% pg]
    wt <- wilcox.test(inside$perturbation_percentile, outside$perturbation_percentile,
                      alternative = "greater", exact = FALSE)
    data.table(
      cohort = x$cohort[[1]], KO_target = x$KO_target[[1]], program = p,
      network_program_gene_n = length(pg),
      median_perturbation_percentile = median(inside$perturbation_percentile),
      mean_perturbation_percentile = mean(inside$perturbation_percentile),
      FDR05_gene_fraction = mean(inside$p.adj < .05),
      enrichment_wilcoxon_p = wt$p.value
    )
  }))
}))
program_summary[, enrichment_wilcoxon_FDR := p.adjust(enrichment_wilcoxon_p, method = "BH")]
fwrite(program_summary, file.path(outputs_dir, "05_predefined_program_perturbation_summary.tsv"), sep = "\t")

message("[4/5] Rendering review-ready figures")
p1 <- ggplot(program_summary, aes(KO_target, program, fill = median_perturbation_percentile)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", median_perturbation_percentile)), size = 3) +
  facet_wrap(~cohort, ncol = 1) +
  scale_fill_gradient2(low = "#3B6FB6", mid = "white", high = "#B33A3A", midpoint = .5,
                       limits = c(0, 1), name = "Median\npercentile") +
  labs(x = "Virtual KO target", y = "Predefined program",
       title = "Program-level perturbation after virtual knockout",
       subtitle = "Magnitude percentile only; it does not encode expression direction") +
  theme_bw(base_size = 11) + theme(panel.grid = element_blank())
ggsave(file.path(figures_dir, "01_program_perturbation_heatmap.png"), p1,
       width = 8.5, height = 6.8, dpi = 320, device = grDevices::png)

p2 <- ggplot(concordance, aes(KO_target, top100_overlap_n, fill = KO_target)) +
  geom_col(width = .7, show.legend = FALSE) +
  geom_text(aes(label = top100_overlap_n), vjust = -0.3) +
  scale_y_continuous(limits = c(0, max(5, max(concordance$top100_overlap_n) * 1.15))) +
  labs(x = "Virtual KO target", y = "Shared genes among each cohort's top 100",
       title = "Cross-cohort overlap of strongest virtual-KO perturbations") +
  theme_bw(base_size = 11) + theme(panel.grid.major.x = element_blank())
ggsave(file.path(figures_dir, "02_cross_cohort_top100_overlap.png"), p2,
       width = 8.2, height = 5.2, dpi = 320, device = grDevices::png)

message("[5/5] Independent QA")
checks <- rbindlist(list(
  data.table(check = "ten_KO_tables_present", observed = length(files), expected = 10, pass = length(files) == 10),
  data.table(check = "all_result_rows", observed = nrow(all_dr), expected = 2 * 5 * network_gene_cap,
             pass = nrow(all_dr) == 2 * 5 * network_gene_cap),
  data.table(check = "two_cohorts", observed = uniqueN(all_dr$cohort), expected = 2,
             pass = uniqueN(all_dr$cohort) == 2),
  data.table(check = "five_targets", observed = uniqueN(all_dr$KO_target), expected = 5,
             pass = uniqueN(all_dr$KO_target) == 5),
  data.table(check = "same_gene_set_all_runs", observed = uniqueN(all_dr$gene), expected = network_gene_cap,
             pass = uniqueN(all_dr$gene) == network_gene_cap),
  data.table(check = "no_missing_distance", observed = sum(!is.finite(all_dr$distance)), expected = 0,
             pass = all(is.finite(all_dr$distance))),
  data.table(check = "all_targets_have_both_cohorts",
             observed = min(all_dr[, uniqueN(cohort), by = KO_target]$V1), expected = 2,
             pass = all(all_dr[, uniqueN(cohort), by = KO_target]$V1 == 2)),
  data.table(check = "program_summary_rows", observed = nrow(program_summary), expected = 30,
             pass = nrow(program_summary) == 30)
))
fwrite(checks, file.path(qa_dir, "03_reproduction_validation.tsv"), sep = "\t")
if (!all(checks$pass)) stop("Result QA failed; see qa/03_reproduction_validation.tsv")

writeLines(c(
  "Interpretation boundary:",
  "1. distance/percentile is network perturbation magnitude, not expression direction.",
  "2. Cohorts are networked and knocked out independently; CRA001160 is computational validation.",
  "3. No patient balancing, target-positive cell restriction, or sensitivity analysis was used.",
  "4. Each of ten networks bootstraps 500 cells with replacement from the full eligible CAF pool."
), file.path(outputs_dir, "00_RESULT_INTERPRETATION_BOUNDARY.txt"), useBytes = TRUE)
message("Integration and QA complete")
