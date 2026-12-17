# Main Figure 1c examples: three retained named species and three chitin candidates.
# Data remain the full-depth SGB TPMs for all 547 samples.
prepare_figure1c_candidates <- function(stat_dir, values) {
  ids <- c("SGB_001298", "SGB_002161", "SGB_002489",
           "SGB_002168", "SGB_002394", "SGB_002198")
  expected_names <- c("Akkermansia biwaensis", "Bacteroides fragilis",
                      "Lactococcus lactis", "Odoribacter massiliensis",
                      "Serratia surfactantfaciens", "Tidjanibacter inops")
  q1 <- data.table::fread(file.path(stat_dir, "sgb_Q1_focal_higher_summary.tsv"))
  stopifnot(nrow(q1) == 173L, all(ids %in% q1[["Feature ID"]]))
  info <- data.table::copy(q1[match(ids, q1[["Feature ID"]])])
  info[, `:=`(feature_type = "sgb", species_name = species,
               plot_label = sub("^s__", "", species),
               has_species_name = TRUE, example_panel = TRUE,
               selection_reason = c("Retained named species", "Chitin-related candidate",
                                    "Chitin-related candidate", "Retained named species",
                                    "Chitin-related candidate", "Retained named species"),
               display_order = match(ids, q1[["Feature ID"]]))]
  stopifnot(identical(info$plot_label, expected_names),
            all(info[["limma adjusted P"]] < .05))
  raw <- readRDS(file.path(stat_dir, "aligned_raw_matrices.rds"))
  meta <- data.table::as.data.table(raw$meta)
  stopifnot(nrow(meta) == 547L, all(ids %in% colnames(raw$sgb)),
            sum(meta$host_species == "Cephalopachus_bancanus") == 4L)
  additional <- data.table::as.data.table(raw$sgb[, ids, drop = FALSE])
  additional[, `:=`(sample_id = meta$sample_id, host_species = meta$host_species,
                    display_group = ifelse(meta$host_species == "Cephalopachus_bancanus",
                                            "C. bancanus", "Other primates"))]
  additional <- data.table::melt(additional,
    id.vars = c("sample_id", "host_species", "display_group"),
    variable.name = "feature_id", value.name = "TPM", variable.factor = FALSE)
  additional[, `:=`(feature_type = "sgb", ln_tpm_plus_1 = log1p(TPM))]
  stopifnot(nrow(additional) == 6L * 547L,
            all(is.finite(additional$ln_tpm_plus_1)), all(additional$TPM >= 0))
  # Replace only the six main-example rows, preserving all other plotting data.
  preserved <- data.table::copy(values[!(feature_type == "sgb" & feature_id %in% ids)])
  combined <- data.table::rbindlist(list(preserved, additional), use.names = TRUE, fill = TRUE)
  derived_dir <- file.path(dirname(stat_dir), "figure2", "derived", "main_panel_c")
  dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
  data.table::fwrite(info, file.path(derived_dir, "selected_SGBs.tsv"), sep = "\t")
  data.table::fwrite(additional, file.path(derived_dir, "sample_values.tsv.gz"),
                    sep = "\t", compress = "gzip")
  list(info = info, values = combined, sample_values = additional)
}
