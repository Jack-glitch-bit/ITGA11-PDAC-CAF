suppressPackageStartupMessages({
  library(UCell)
})

ucell_add_original <- UCell::AddModuleScore_UCell

ucell_add_with_explicit_suffix <- function(
  obj,
  features,
  maxRank = 1500,
  chunk.size = 100,
  BPPARAM = NULL,
  ncores = 1,
  storeRanks = FALSE,
  w_neg = 1,
  assay = NULL,
  slot = "counts",
  ties.method = "average",
  force.gc = FALSE,
  name = "_UCell"
) {
  result <- ucell_add_original(
    obj = obj,
    features = features,
    maxRank = maxRank,
    chunk.size = chunk.size,
    BPPARAM = BPPARAM,
    ncores = ncores,
    storeRanks = storeRanks,
    w_neg = w_neg,
    assay = assay,
    slot = slot,
    ties.method = ties.method,
    force.gc = force.gc,
    name = name
  )
  if (is.null(name)) {
    old_names <- names(features)
    new_names <- paste0(old_names, "_UCell")
    for (i in seq_along(old_names)) {
      if (old_names[i] %in% colnames(result@meta.data)) {
        colnames(result@meta.data)[
          colnames(result@meta.data) == old_names[i]
        ] <- new_names[i]
      }
    }
  }
  result
}

assignInNamespace(
  "AddModuleScore_UCell",
  ucell_add_with_explicit_suffix,
  ns = "UCell"
)

entry_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
entry_path <- normalizePath(sub("^--file=","",entry_arg),winslash="/",mustWork=TRUE)
source(file.path(dirname(entry_path),"04_discovery_module_annotation.R"),local=FALSE)
