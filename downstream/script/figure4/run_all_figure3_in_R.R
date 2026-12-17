# Source this file in R/RStudio, or run it with Rscript, to refresh Figure 3.
source_paths <- vapply(sys.frames(), function(frame)
  if (exists("ofile", envir = frame, inherits = FALSE))
    as.character(get("ofile", envir = frame)) else "", character(1))
source_paths <- source_paths[nzchar(source_paths)]
script_file <- if (length(source_paths)) tail(source_paths, 1L) else
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
stopifnot(length(script_file) == 1L, nzchar(script_file), file.exists(script_file))
script_dir <- dirname(normalizePath(script_file))

source(file.path(script_dir, "plot_189_sgb_logtpm_5_diet_groups_in_R.R"))
source(file.path(script_dir, "plot_93_genus_logtpm_5_diet_groups_in_R.R"))
source(file.path(script_dir, "plot_figure3_schemeA_in_R.R"))
