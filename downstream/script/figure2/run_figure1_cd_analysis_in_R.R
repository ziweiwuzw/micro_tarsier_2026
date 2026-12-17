local({
# Rebuild Figure 1 c/d statistical tables from the project-local full-depth inputs.
# Run in R: source("script/figure2/run_figure1_cd_analysis_in_R.R")
source_paths <- vapply(sys.frames(), function(frame) {
  if (is.null(frame$ofile)) NA_character_ else as.character(frame$ofile)
}, character(1))
source_paths <- source_paths[!is.na(source_paths)]
if (length(source_paths)) {
  script_path <- tail(source_paths, 1L)
} else {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) != 1L) stop("Cannot locate run_figure1_cd_analysis_in_R.R")
  script_path <- sub("^--file=", "", file_arg)
}
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
project_root <- normalizePath(file.path(script_dir, "../.."), mustWork = TRUE)
data_dir <- file.path(project_root, "data", "figure2")
meta_dir <- file.path(project_root, "data", "meta")
stat_dir <- file.path(project_root, "data", "statiscal")
# Use a temporary workspace so duplicate intermediate exports are not retained.
results_dir <- tempfile("figure1_cd_statistics_")
primary_dir <- file.path(results_dir, "primary")
inputs <- c(file.path(meta_dir, "sample_x_sgb_tpm.tsv"),
            file.path(meta_dir, "analysis_metadata.tsv"),
            file.path(meta_dir, "sgb_taxonomy_gtdbtk.tsv"))
if (!all(file.exists(inputs)))
  stop("Missing project-local analysis input: ",
       paste(inputs[!file.exists(inputs)], collapse = ", "))
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
rscript <- file.path(R.home("bin"), "Rscript")
run_step <- function(name, args) {
  script <- file.path(script_dir, name)
  if (!file.exists(script)) stop("Missing analysis script: ", script)
  message("Running ", name)
  inherited_libs <- paste(.libPaths(), collapse = .Platform$path.sep)
  status <- system2(rscript, c(shQuote(script), vapply(args, shQuote, character(1))),
                    env = paste0("R_LIBS=", shQuote(inherited_libs)))
  if (!identical(as.integer(status), 0L)) stop(name, " exited with status ", status)
}
run_step("run_primary_limma.R", c(inputs, primary_dir))
run_step("run_species_followup.R", primary_dir)
run_step("refine_dunnett_boundary.R", primary_dir)
run_step("validate_and_export.R", results_dir)
source(file.path(script_dir, "export_figure1_statistical_results.R"))
export_figure1_statistical_results(results_dir, inputs[[3L]], stat_dir)
unlink(results_dir, recursive = TRUE)
message("Published Figure 1 statistical results: ", stat_dir)

})
