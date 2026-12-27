#!/usr/bin/env Rscript
# Reproduce the official, unadjusted Figure 5 main image from the project root.
args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args, value = TRUE)
if (length(script_arg)) {
  script_file <- sub("^--file=", "", script_arg[[1L]])
  root <- normalizePath(file.path(dirname(script_file), "../.."), mustWork = TRUE)
} else {
  root <- normalizePath(getwd(), mustWork = TRUE)
}
stopifnot(file.exists(file.path(root,
  "data/figure5/derived/KO_three_pair_limma_all_7592_annotated.csv")))
options(figure4.project_root = root,
        figure4.output_suffix = "_484", figure4.preserve_manual_main = FALSE)
script_dir <- file.path(root, "script/figure5")
source(file.path(script_dir, "prepare_unadjusted_ab.R"), local = TRUE)
source(file.path(script_dir, "plot_main_unadjusted.R"), local = TRUE)
message("Official Figure 5 (unadjusted) reproduced in ", file.path(root, "Figure5"))
