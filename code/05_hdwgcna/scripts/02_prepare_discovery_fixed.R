suppressPackageStartupMessages({
  library(patchwork)
})

ggsave <- function(filename, plot = last_plot(), ...) {
  if (is.list(plot) && all(vapply(plot, inherits, logical(1), what = "ggplot"))) {
    plot <- patchwork::wrap_plots(plot, ncol = 2)
  }
  ggplot2::ggsave(filename = filename, plot = plot, ...)
}

entry_arg <- grep("^--file=",commandArgs(FALSE),value=TRUE)
entry_path <- normalizePath(sub("^--file=","",entry_arg),winslash="/",mustWork=TRUE)
source(file.path(dirname(entry_path),"02_prepare_discovery.R"),local=FALSE)
