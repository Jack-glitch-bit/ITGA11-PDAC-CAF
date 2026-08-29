suppressPackageStartupMessages({
  library(hdWGCNA)
  library(patchwork)
})

hdwgcna_plot_dendrogram <- hdWGCNA::PlotDendrogram

PlotDendrogram <- function(...) {
  patchwork::wrap_elements(
    full = ~hdwgcna_plot_dendrogram(...)
  )
}

entry_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
entry_path <- normalizePath(sub("^--file=","",entry_arg),winslash="/",mustWork=TRUE)
source(file.path(dirname(entry_path),"03_construct_discovery_network.R"),local=FALSE)
