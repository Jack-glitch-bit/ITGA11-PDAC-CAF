suppressPackageStartupMessages({
  library(data.table)
  library(nichenetr)
})

# CRA001160 frozen-MP2 NicheNet add-on run.
# Algorithm: nichenetr::predict_ligand_activities, same as the GSE/CRA HWM4 runs.
# Key parameters encoded by the input files:
# - receiver background: CRA001160 Matrix CAF genes detected in >=10% of cells in >=7/10 eligible tumor patients
# - testable ligands: the same 329 ligands reported in CRA_NicheNet_HWM4_all_ligands.tsv
# - target sets: GSE-frozen HWM4 (50 genes, ITGA11 excluded) and GSE-frozen MP2 (116 genes, ITGA11 excluded)

script_file <- normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)
module_root <- dirname(dirname(script_file))
input_dir <- file.path(module_root, "CRA_validation", "CRA_MP2_inputs")
ligand_target_path <- Sys.getenv("ITGA11_NICHENET_PRIOR_RDS", unset = "")
if (!nzchar(ligand_target_path) || !file.exists(ligand_target_path)) {
  stop("Set ITGA11_NICHENET_PRIOR_RDS to ligand_target_matrix_nsga2r_final.rds")
}
existing_hwm4_path <- file.path(module_root, "CRA_validation", "CRA_NicheNet_HWM4_all_ligands.tsv")
out_dir <- file.path(module_root, "CRA_validation")

read_lines <- function(path) {
  x <- readLines(path, warn = FALSE, encoding = "UTF-8")
  x <- trimws(x)
  x[nzchar(x)]
}

background <- read_lines(file.path(input_dir, "cra_background_6841.txt"))
hwm4 <- read_lines(file.path(input_dir, "gse_frozen_hwm4_50.txt"))
mp2 <- read_lines(file.path(input_dir, "gse_frozen_mp2_116.txt"))
potential_ligands <- read_lines(file.path(input_dir, "cra_testable_ligands_329.txt"))
ligand_target_matrix <- readRDS(ligand_target_path)

stopifnot(length(background) == 6841)
stopifnot(length(hwm4) == 50)
stopifnot(length(mp2) == 116)
stopifnot(length(potential_ligands) == 329)
stopifnot(!"ITGA11" %in% hwm4, !"ITGA11" %in% mp2)

run_activity <- function(geneset, outcome) {
  geneset <- intersect(geneset, background)
  res <- as.data.table(predict_ligand_activities(
    geneset = geneset,
    background_expressed_genes = background,
    ligand_target_matrix = ligand_target_matrix,
    potential_ligands = potential_ligands
  ))
  res[, outcome := outcome]
  setorder(res, -pearson)
  res[, pearson_rank := frank(-pearson, ties.method = "min")]
  res[, pearson_percentile := pearson_rank / .N]
  res[]
}

hwm4_res <- run_activity(hwm4, "Frozen HWM4 in CRA Matrix CAF")
mp2_res <- run_activity(mp2, "Frozen MP2 in CRA Matrix CAF")

# Validation: recomputed HWM4 must match the archived CRA HWM4 file exactly.
arch <- fread(existing_hwm4_path)
chk <- merge(
  arch[, .(test_ligand, pearson_arch = pearson, rank_arch = pearson_rank)],
  hwm4_res[, .(test_ligand, pearson_new = pearson, rank_new = pearson_rank)],
  by = "test_ligand",
  all = TRUE
)
max_abs_diff <- max(abs(chk$pearson_arch - chk$pearson_new), na.rm = TRUE)
rank_match <- all(chk$rank_arch == chk$rank_new, na.rm = TRUE)
stopifnot(nrow(chk) == 329, max_abs_diff < 1e-12, rank_match)

fwrite(hwm4_res, file.path(out_dir, "CRA_NicheNet_HWM4_recomputed_check.tsv"), sep = "\t")
fwrite(mp2_res, file.path(out_dir, "CRA_NicheNet_MP2_all_ligands.tsv"), sep = "\t")

run_info <- data.table(
  item = c(
    "algorithm", "receiver", "receiver_background_rule", "n_receiver_background_genes",
    "eligible_patients", "patient_rule", "testable_ligands", "target_set_hwm4",
    "target_set_mp2", "itga11_excluded", "rank_metric", "validation_against_archived_hwm4"
  ),
  value = c(
    "nichenetr::predict_ligand_activities",
    "CRA001160 Matrix CAF",
    "gene detected in >=10% of Matrix CAF cells in >=7/10 eligible tumor patients",
    as.character(length(background)),
    "T11,T15,T16,T17,T18,T21,T23,T24,T4,T9",
    "Matrix CAF >=20 cells",
    as.character(length(potential_ligands)),
    paste0("GSE-frozen HWM4; n=", length(hwm4), "; in CRA background=", length(intersect(hwm4, background))),
    paste0("GSE-frozen MP2; n=", length(mp2), "; in CRA background=", length(intersect(mp2, background))),
    "TRUE",
    "pearson; pearson_rank = frank(-pearson, ties.method='min')",
    paste0("max_abs_pearson_diff=", signif(max_abs_diff, 6), "; rank_match=", rank_match)
  )
)
fwrite(run_info, file.path(out_dir, "CRA_NicheNet_MP2_run_info.tsv"), sep = "\t")

cat("HWM4 recomputation matched archived CRA HWM4.\n")
cat("MP2 target genes in CRA background:", length(intersect(mp2, background)), "\n")
cat("Top MP2 ligands:\n")
print(mp2_res[1:10, .(test_ligand, pearson, pearson_rank, auroc, aupr_corrected)])
