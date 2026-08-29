options(stringsAsFactors = FALSE)

script_file <- normalizePath(sys.frame(1)$ofile, winslash = "/", mustWork = TRUE)
code_dir <- dirname(script_file)
root <- dirname(code_dir)
source(file.path(code_dir, "00_helpers_v2.R"))

for (d in c("inputs", "objects", "results", "figures", "logs", "qa", "docs")) {
  dir.create(file.path(root, d), recursive = TRUE, showWarnings = FALSE)
}

input_root <- Sys.getenv("ITGA11_INPUT_ROOT", unset = "")
if (!nzchar(input_root)) stop("Set ITGA11_INPUT_ROOT to the frozen input bundle")
paths <- list(
  gse = file.path(input_root, "GSE212966_merged_CAF_subclusters.qs"),
  cra_raw = file.path(input_root, "CRA001160_raw_counts_metadata.qs"),
  cra_stromal = file.path(input_root, "CRA001160_clean_stromal_with_frozen_MP_scores.qs"),
  nichenet = file.path(input_root, "14_nichenet_ligand_activity_hwm4_mp2.tsv"),
  receptor_expression = file.path(input_root, "17_focused_receptor_expression_in_ecm_caf.tsv"),
  integrated_verdict = file.path(input_root, "19_integrated_candidate_verdict.tsv"),
  source_summary = file.path(input_root, "20_primary_ligand_source_summary.tsv")
)
stopifnot(all(file.exists(unlist(paths))))

file_manifest <- data.table(
  role = names(paths),
  path = unlist(paths),
  bytes = file.info(unlist(paths))$size,
  modified = as.character(file.info(unlist(paths))$mtime),
  sha256 = unname(tools::md5sum(unlist(paths)))
)
setnames(file_manifest, "sha256", "md5")
fwrite(file_manifest, file.path(root, "inputs", "00_source_file_manifest.tsv"), sep = "\t")

db_interaction <- as.data.table(
  CellChatDB.human$interaction,
  keep.rownames = "db_row"
)
db_complex <- CellChatDB.human$complex

complex_rows <- rbindlist(lapply(rownames(db_complex), function(complex_name) {
  genes <- expand_receptor_subunits(complex_name, db_complex)
  data.table(complex_name = complex_name, subunit = genes)
}))
itga11_complexes <- unique(complex_rows[subunit == "ITGA11", complex_name])
itga11_db <- db_interaction[
  ligand == "ITGA11" |
    receptor == "ITGA11" |
    receptor %in% itga11_complexes |
    grepl("ITGA11", interaction_name, fixed = TRUE)
]
if (nrow(itga11_db) == 0L) {
  itga11_db <- data.table(
    database_support = FALSE,
    note = "CellChatDB.human contains no interaction whose ligand/receptor/complex includes ITGA11."
  )
} else {
  itga11_db[, database_support := TRUE]
}
fwrite(
  itga11_db,
  file.path(root, "results", "00_CellChatDB_ITGA11_direct_context_audit.tsv"),
  sep = "\t"
)

nichenet <- fread(paths$nichenet)
stopifnot(
  all(c("test_ligand", "outcome", "pearson_rank") %in% names(nichenet)),
  all(c("HWM4", "MP2") %in% unique(nichenet$outcome))
)
forced <- c("TGFB1", "TGFB2", "TGFB3")
direct_itga11_ligands <- if (
  "ligand" %in% names(itga11_db) &&
    any(itga11_db$database_support %in% TRUE)
) {
  unique(itga11_db[database_support == TRUE, ligand])
} else {
  character()
}
frozen_ligands <- unique(c(
  nichenet[
    outcome %in% c("HWM4", "MP2") & pearson_rank <= 25,
    test_ligand
  ],
  forced,
  direct_itga11_ligands
))
ligand_freeze <- merge(
  CJ(test_ligand = frozen_ligands, outcome = c("HWM4", "MP2")),
  nichenet[
    test_ligand %in% frozen_ligands & outcome %in% c("HWM4", "MP2")
  ],
  by = c("test_ligand", "outcome"),
  all.x = TRUE
)
ligand_freeze[, forced_focus := test_ligand %in% forced]
ligand_freeze[, direct_ITGA11_DB := test_ligand %in% direct_itga11_ligands]
ligand_freeze[, selected_reason := fifelse(
  direct_ITGA11_DB & (is.na(pearson_rank) | pearson_rank > 25),
  "direct_ITGA11_receptor_context",
  fifelse(
    forced_focus & (is.na(pearson_rank) | pearson_rank > 25),
    "forced_TGFB",
    fifelse(
      !is.na(pearson_rank) & pearson_rank <= 25,
      "NicheNet_top25",
      "not_selected_in_this_outcome"
    )
  )
)]
fwrite(
  ligand_freeze[order(outcome, pearson_rank, test_ligand)],
  file.path(root, "inputs", "01_frozen_candidate_ligands.tsv"),
  sep = "\t"
)

frozen_db <- db_interaction[ligand %in% frozen_ligands]
if (
  "interaction_name" %in% names(itga11_db) &&
    any(itga11_db$database_support %in% TRUE)
) {
  frozen_db <- unique(rbindlist(list(
    frozen_db,
    db_interaction[interaction_name %in% itga11_db$interaction_name]
  ), use.names = TRUE, fill = TRUE))
}
stopifnot(nrow(frozen_db) > 0)
frozen_db[, receptor_subunits := vapply(
  receptor,
  function(x) paste(expand_receptor_subunits(x, db_complex), collapse = ";"),
  character(1)
)]
frozen_db[, evidence_tier := mapply(
  classify_frozen_interaction,
  ligand,
  receptor,
  MoreArgs = list(complex_table = db_complex)
)]
fwrite(
  frozen_db[order(evidence_tier, ligand, receptor)],
  file.path(root, "inputs", "02_frozen_CellChat_interactions.tsv"),
  sep = "\t"
)

frozen_database <- CellChatDB.human
frozen_database$interaction <- CellChatDB.human$interaction[
  CellChatDB.human$interaction$interaction_name %in%
    frozen_db$interaction_name,
  ,
  drop = FALSE
]

message("Loading GSE212966 full-cell object.")
gse <- qread(paths$gse)
gse_md <- as.data.table(gse@meta.data, keep.rownames = "cell_id")
gse_md[, analysis_celltype := fifelse(
  celltype_major_res0.05 == "CAF",
  as.character(celltype_merged),
  as.character(celltype_major_res0.05)
)]
gse_counts <- gse_md[group == "PDAC", .N, by = .(
  pair_id, sample_name, analysis_celltype
)]
gse_coverage <- gse_counts[, .(
  n_samples_any = uniqueN(sample_name),
  n_samples_ge20 = uniqueN(sample_name[N >= 20]),
  total_cells = sum(N),
  median_cells = as.numeric(median(N))
), by = analysis_celltype]
gse_types <- sort(gse_coverage[
  n_samples_ge20 == 6,
  analysis_celltype
])
gse_targets <- c(
  "ECM-CAF (cCAF)",
  "iCAF (inflammatory)",
  "apCAF (antigen-presenting)"
)
stopifnot(all(gse_targets %in% gse_types))
gse_selected <- gse_md[
  group == "PDAC" & analysis_celltype %in% gse_types
]

message("Loading CRA001160 objects for label audit.")
cra <- qread(paths$cra_raw)
cra_md <- as.data.table(cra@meta.data, keep.rownames = "barcode")
stopifnot(all(cra_md$barcode == cra_md$cell_id))
cra_md[, barcode := NULL]
cra_stromal <- qread(paths$cra_stromal)
stromal_md <- as.data.table(cra_stromal@meta.data, keep.rownames = "cell_id")
cra_md <- merge(
  cra_md,
  stromal_md[, .(cell_id, local_audit_label = as.character(local_audit_label))],
  by = "cell_id",
  all.x = TRUE,
  sort = FALSE
)
cra_md <- cra_md[
  condition == "T" &
    scDblFinder_class == "singlet" &
    low_quality_flag == FALSE
]
cra_md[, analysis_celltype := fcase(
  local_audit_label == "COL11A1-CTHRC1 matrix CAF", "Matrix CAF",
  local_audit_label %chin% c(
    "RGS5 vascular stellate",
    "MYH11 contractile stellate"
  ), "Mural/Pericyte",
  !is.na(local_audit_label), "Other fibroblast",
  published_broad_type == "ductal", "Ductal/Epithelial",
  published_broad_type == "endothelial", "Endothelial",
  published_celltype2 == "macrophage", "Macrophage",
  published_celltype2 == "myeloid dendritic cell", "Dendritic",
  published_broad_type == "T_cell", "T cell",
  published_broad_type == "B_cell", "B cell",
  published_broad_type == "acinar", "Acinar",
  default = NA_character_
)]
cra_receiver <- "Matrix CAF"
cra_samples <- cra_md[
  analysis_celltype == cra_receiver,
  .(receiver_cells = .N),
  by = sample_name
][receiver_cells >= 20, sample_name]
cra_selected <- cra_md[
  sample_name %in% cra_samples & !is.na(analysis_celltype)
]
cra_counts <- cra_selected[, .N, by = .(sample_name, analysis_celltype)]

gse_eligibility <- gse_counts[
  analysis_celltype %in% gse_types & N >= 20,
  .(
    cohort = "GSE212966",
    sample_name,
    source = analysis_celltype,
    cells_available = N
  )
]
cra_eligibility <- cra_counts[
  N >= 20,
  .(
    cohort = "CRA001160",
    sample_name,
    source = analysis_celltype,
    cells_available = N
  )
]
eligibility <- rbindlist(list(gse_eligibility, cra_eligibility))

fwrite(
  gse_counts[order(sample_name, analysis_celltype)],
  file.path(root, "results", "01_GSE_cell_counts.tsv"),
  sep = "\t"
)
fwrite(
  gse_coverage[order(-n_samples_ge20, -total_cells)],
  file.path(root, "results", "02_GSE_celltype_coverage.tsv"),
  sep = "\t"
)
fwrite(
  cra_counts[order(sample_name, analysis_celltype)],
  file.path(root, "results", "03_CRA_cell_counts.tsv"),
  sep = "\t"
)
fwrite(
  eligibility,
  file.path(root, "inputs", "03_sender_sample_eligibility.tsv"),
  sep = "\t"
)
fwrite(
  gse_selected[, .(
    cell_id, sample_name, pair_id, group, analysis_celltype
  )],
  file.path(root, "inputs", "04_GSE_selected_cells.tsv.gz"),
  sep = "\t"
)
fwrite(
  cra_selected[, .(
    cell_id, sample_name, condition, analysis_celltype, local_audit_label
  )],
  file.path(root, "inputs", "05_CRA_selected_cells.tsv.gz"),
  sep = "\t"
)

parameters <- data.table(
  parameter = c(
    "seed", "cap_per_celltype", "min_cells", "primary_estimator",
    "population_size", "distance_use", "raw_use", "nboot", "gse_primary_receiver",
    "gse_receiver_controls", "cra_receiver", "candidate_rule"
  ),
  value = c(
    as.character(v2_seed), "500", "20", "triMean",
    "FALSE", "FALSE", "TRUE", "100",
    "ECM-CAF (cCAF)",
    "iCAF (inflammatory);apCAF (antigen-presenting)",
    "Matrix CAF",
    paste0(
      "NicheNet HWM4/MP2 top25 union plus TGFB1/2/3; ",
      "all CellChatDB receptor complexes containing ITGA11"
    )
  )
)
fwrite(
  parameters,
  file.path(root, "inputs", "06_frozen_design_parameters.tsv"),
  sep = "\t"
)

qsave(
  list(
    paths = paths,
    gse_metadata = gse_selected,
    gse_types = gse_types,
    gse_targets = gse_targets,
    cra_metadata = cra_selected,
    cra_receiver = cra_receiver,
    eligibility = eligibility,
    frozen_ligands = frozen_ligands,
    frozen_interactions = frozen_db,
    frozen_database = frozen_database,
    parameters = parameters,
    seed = v2_seed
  ),
  file.path(root, "objects", "01_frozen_input_audit_v2.qs"),
  preset = "high"
)

checks <- data.table(
  check = c(
    "all_source_files_exist",
    "GSE_six_tumor_patients",
    "GSE_all_three_CAF_targets_ge20_in_all_patients",
    "GSE_formal_types_ge20_in_all_patients",
    "CRA_receiver_eligible_patients",
    "candidate_ligands_frozen",
    "candidate_interactions_present",
    "canonical_TGFB_interaction_present",
    "no_missing_selected_celltype"
  ),
  passed = c(
    all(file.exists(unlist(paths))),
    uniqueN(gse_selected$sample_name) == 6,
    all(gse_counts[
      analysis_celltype %in% gse_targets,
      .(ok = all(N >= 20), n = uniqueN(sample_name)),
      by = analysis_celltype
    ][, ok & n == 6]),
    length(gse_types) >= 3,
    length(cra_samples) >= 1,
    length(frozen_ligands) >= 25,
    nrow(frozen_db) >= 50,
    any(frozen_db$evidence_tier == "primary_canonical_TGFB"),
    !anyNA(gse_selected$analysis_celltype) &&
      !anyNA(cra_selected$analysis_celltype)
  )
)
fwrite(
  checks,
  file.path(root, "qa", "01_input_and_design_checks.tsv"),
  sep = "\t"
)
capture.output(
  sessionInfo(),
  file = file.path(root, "logs", "sessionInfo_01_audit.txt")
)
if (!all(checks$passed)) {
  print(checks[passed == FALSE])
  stop("Input/design audit failed.")
}
message("CellChat v2 audit and candidate freeze completed.")
