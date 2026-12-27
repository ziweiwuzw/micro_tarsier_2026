# Select the leading fully named SGBs and genera from the Q1 limma test only.
# Plot values are taken from the 484 selected samples in the original TPM matrix.
prepare_figure2_limma_examples <- function(project, output_dir = NULL) {
  stopifnot(requireNamespace("data.table", quietly = TRUE))
  stat <- file.path(project, "data", "statiscal")
  sgb_tests <- data.table::fread(file.path(stat, "limma/sgb/q1_all_features.tsv"))
  genus_tests <- data.table::fread(file.path(stat, "limma/genus/q1_all_features.tsv"))
  taxonomy <- data.table::fread(file.path(stat, "sgb_taxonomy_map.tsv"))
  stopifnot(nrow(sgb_tests) == 2978L, nrow(genus_tests) == 708L,
            !anyDuplicated(sgb_tests$feature_id), !anyDuplicated(genus_tests$feature_id),
            !anyDuplicated(taxonomy$sgb_id))

  sgb <- sgb_tests[q1_focal_higher == TRUE & q_bonferroni < .05 & ln_mean_difference > 0]
  genus <- genus_tests[q1_focal_higher == TRUE & q_bonferroni < .05 & ln_mean_difference > 0]
  stopifnot(nrow(sgb) == 176L, nrow(genus) == 93L)
  data.table::setorder(sgb, q_bonferroni, p_value, feature_id)
  data.table::setorder(genus, q_bonferroni, p_value, feature_id)
  sgb[, overall_limma_rank := seq_len(.N)]
  genus[, overall_limma_rank := seq_len(.N)]
  sgb <- merge(sgb, taxonomy, by.x = "feature_id", by.y = "sgb_id", sort = FALSE)
  data.table::setorder(sgb, overall_limma_rank)

  # A full binomial is interpretable at manuscript size; GTDB 'sp' codes
  # remain in the complete limma table but are not shown as named examples.
  named <- sgb[grepl("^s__[A-Z][A-Za-z_]+ [a-z][a-z-]+$", species)]
  named[, named_species_rank := seq_len(.N)]
  c_info <- data.table::copy(named[1:8])
  # Genus codes (for example MGBC120929) are not formal genus names.
  named_genera <- genus[grepl("^[A-Z][a-z]+$", feature_id)]
  named_genera[, named_genus_rank := seq_len(.N)]
  d_info <- data.table::copy(named_genera[1:4])
  c_info[, `:=`(feature_type = "sgb", `Feature ID` = feature_id,
                plot_label = sub("^s__", "", species),
                selection_reason = "Top eight fully named species by Q1 limma Bonferroni P")]
  d_info[, `:=`(feature_type = "genus", `Feature ID` = feature_id,
                plot_label = feature_id,
                selection_reason = "Top four formally named genera by Q1 limma Bonferroni P")]
  stopifnot(nrow(c_info) == 8L, nrow(d_info) == 4L,
            !anyDuplicated(c_info$feature_id), !anyDuplicated(d_info$feature_id),
            all(c_info$q_bonferroni < .05), all(d_info$q_bonferroni < .05))

  raw <- readRDS(file.path(stat, "aligned_raw_matrices.rds"))
  meta <- data.table::as.data.table(raw$meta)
  stopifnot(nrow(meta) == 484L, !anyDuplicated(meta$sample_id),
            nrow(raw$sgb) == 484L, nrow(raw$genus) == 484L,
            all(c_info$feature_id %in% colnames(raw$sgb)),
            all(d_info$feature_id %in% colnames(raw$genus)),
            sum(meta$host_species == "Cephalopachus_bancanus") == 4L)
  make_long <- function(matrix, info, type) {
    dat <- data.table::as.data.table(matrix[, info$feature_id, drop = FALSE])
    dat[, sample_id := meta$sample_id]
    dat <- data.table::melt(dat, id.vars = "sample_id", variable.name = "feature_id",
                            value.name = "TPM", variable.factor = FALSE)
    dat[, `:=`(feature_type = type,
               host_species = meta$host_species[match(sample_id, meta$sample_id)],
               display_group = ifelse(meta$host_species[match(sample_id, meta$sample_id)] ==
                                      "Cephalopachus_bancanus", "C. bancanus", "Other primates"),
               ln_tpm_plus_1 = log1p(TPM))]
    dat
  }
  values <- data.table::rbindlist(list(make_long(raw$sgb, c_info, "sgb"),
                                      make_long(raw$genus, d_info, "genus")),
                                 use.names = TRUE)
  stopifnot(nrow(values) == 12L * 484L, all(values$TPM >= 0),
            all(is.finite(values$ln_tpm_plus_1)),
            all(values[, .N, by = .(feature_type, feature_id)]$N == 484L))

  keep <- c("feature_type", "Feature ID", "plot_label", "q_bonferroni",
            "ln_mean_difference", "overall_limma_rank", "selection_reason")
  selected <- data.table::rbindlist(list(c_info[, ..keep], d_info[, ..keep]))
  data.table::setnames(selected, "q_bonferroni", "limma_bonferroni_adjusted_P")
  # fwrite can alter subnormal doubles (the leading genus has P < 2e-308).
  selected[, limma_bonferroni_adjusted_P := sprintf("%.15e", limma_bonferroni_adjusted_P)]
  if (!is.null(output_dir)) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    data.table::fwrite(selected, file.path(output_dir, "Figure2_limma_top_selected.tsv"), sep = "\t")
    data.table::fwrite(values, file.path(output_dir, "Figure2_limma_top_sample_values.tsv.gz"),
                       sep = "\t", compress = "gzip")
  }
  list(c_info = c_info, d_info = d_info, values = values, selected = selected)
}
