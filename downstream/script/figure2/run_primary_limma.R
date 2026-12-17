#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Usage: Rscript run_primary_limma.R sample_x_sgb_tpm.tsv metadata.tsv taxonomy.tsv output_dir")
}
tpm_path <- args[[1L]]
metadata_path <- args[[2L]]
taxonomy_path <- args[[3L]]
out_dir <- args[[4L]]
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

meta <- fread(metadata_path)
tpm <- fread(tpm_path)
tax <- fread(taxonomy_path, select = c("sgb_id", "genus", "species"))
stopifnot(!anyDuplicated(meta$sample_id), !anyDuplicated(tpm$sample_id),
          !anyDuplicated(tax$sgb_id), setequal(meta$sample_id, tpm$sample_id))
meta <- meta[match(tpm$sample_id, sample_id)]
stopifnot(identical(meta$sample_id, tpm$sample_id))

sgb_ids <- setdiff(names(tpm), "sample_id")
sgb <- as.matrix(tpm[, ..sgb_ids])
storage.mode(sgb) <- "double"
stopifnot(nrow(sgb) == 547L, ncol(sgb) == 2978L, !anyNA(sgb),
          all(is.finite(sgb)), all(sgb >= 0),
          all(abs(rowSums(sgb) - 1e6) < 1))

tax <- tax[match(sgb_ids, sgb_id)]
stopifnot(identical(tax$sgb_id, sgb_ids))
named <- !is.na(tax$genus) & nzchar(tax$genus) & tax$genus != "g__"
genus_indices <- split(which(named), sub("^g__", "", tax$genus[named]))
genus <- vapply(genus_indices, function(idx) rowSums(sgb[, idx, drop = FALSE]),
                numeric(nrow(sgb)))
stopifnot(nrow(genus) == nrow(sgb), ncol(genus) == 708L,
          !anyDuplicated(colnames(genus)), !anyNA(genus))

meta[, analysis_group := fcase(
  host_species == "Cephalopachus_bancanus", "Focal",
  diet == "Omnivore", "Omnivores",
  diet %in% c("Folivore", "Frugivore",
              "Other herbivores (Frug/Fol or Frug/Gum)"), "Herbivores",
  default = NA_character_
)]
stopifnot(!anyNA(meta$analysis_group), uniqueN(meta$host_species) == 32L)
group_counts <- meta[, .(n_samples = .N, n_species = uniqueN(host_species)),
                     by = analysis_group][order(analysis_group)]
fwrite(group_counts, file.path(out_dir, "group_counts.tsv"), sep = "\t")
fwrite(tax[, .(sgb_id, genus, species)],
       file.path(out_dir, "sgb_taxonomy_map.tsv"), sep = "\t")

write_test <- function(fit, coefficient, feature_ids) {
  tab <- topTable(fit, coef = coefficient, number = Inf,
                  adjust.method = "bonferroni", sort.by = "none")
  stopifnot(nrow(tab) == length(feature_ids),
            identical(rownames(tab), feature_ids))
  data.table(feature_id = feature_ids,
             ln_mean_difference = tab$logFC,
             average_log_abundance = tab$AveExpr,
             moderated_t = tab$t,
             p_value = tab$P.Value,
             q_bonferroni = tab$adj.P.Val,
             significant_q05 = !is.na(tab$adj.P.Val) & tab$adj.P.Val < 0.05,
             higher_side = fifelse(tab$logFC > 0, "Focal",
                                  fifelse(tab$logFC < 0, "Comparator", "Equal")))
}

run_type <- function(raw_matrix, type_name) {
  feature_ids <- colnames(raw_matrix)
  y <- t(log1p(raw_matrix))
  rownames(y) <- feature_ids
  colnames(y) <- meta$sample_id

  q1_group <- factor(ifelse(meta$analysis_group == "Focal", "Focal", "Others"),
                     levels = c("Focal", "Others"))
  q1_design <- model.matrix(~0 + q1_group)
  colnames(q1_design) <- levels(q1_group)
  q1_fit <- lmFit(y, q1_design)
  q1_fit <- contrasts.fit(q1_fit,
                          makeContrasts(Focal - Others, levels = q1_design))
  q1_fit <- eBayes(q1_fit, trend = FALSE, robust = FALSE)
  q1 <- write_test(q1_fit, 1L, feature_ids)
  q1[, comparison := "Focal vs Others"]

  q2_group <- factor(meta$analysis_group,
                     levels = c("Focal", "Herbivores", "Omnivores"))
  q2_design <- model.matrix(~0 + q2_group)
  colnames(q2_design) <- levels(q2_group)
  q2_contrasts <- makeContrasts(
    Focal_vs_Herbivores = Focal - Herbivores,
    Focal_vs_Omnivores = Focal - Omnivores,
    levels = q2_design
  )
  q2_fit <- lmFit(y, q2_design)
  q2_fit <- contrasts.fit(q2_fit, q2_contrasts)
  q2_fit <- eBayes(q2_fit, trend = FALSE, robust = FALSE)
  q2_herb <- write_test(q2_fit, "Focal_vs_Herbivores", feature_ids)
  q2_omni <- write_test(q2_fit, "Focal_vs_Omnivores", feature_ids)
  setnames(q2_herb, names(q2_herb)[-1L],
           paste0(names(q2_herb)[-1L], "_vs_herbivores"))
  setnames(q2_omni, names(q2_omni)[-1L],
           paste0(names(q2_omni)[-1L], "_vs_omnivores"))
  q2 <- merge(q2_herb, q2_omni, by = "feature_id", sort = FALSE)
  q2[, q2_focal_higher := significant_q05_vs_herbivores &
       significant_q05_vs_omnivores &
       ln_mean_difference_vs_herbivores > 0 &
       ln_mean_difference_vs_omnivores > 0]
  q1[, q1_focal_higher := significant_q05 & ln_mean_difference > 0]

  type_dir <- file.path(out_dir, type_name)
  dir.create(type_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(q1, file.path(type_dir, "q1_all_features.tsv"), sep = "\t")
  fwrite(q2, file.path(type_dir, "q2_all_features.tsv"), sep = "\t")
  fwrite(q1[q1_focal_higher == TRUE],
         file.path(type_dir, "q1_primary_focal_higher.tsv"), sep = "\t")
  fwrite(q2[q2_focal_higher == TRUE],
         file.path(type_dir, "q2_primary_focal_higher_both.tsv"), sep = "\t")
  data.table(data_type = type_name, n_features = length(feature_ids),
             q1_focal_higher = sum(q1$q1_focal_higher, na.rm = TRUE),
             q1_others_higher = sum(q1$significant_q05 &
                                    q1$ln_mean_difference < 0, na.rm = TRUE),
             q2_focal_higher_both = sum(q2$q2_focal_higher, na.rm = TRUE),
             q2_focal_higher_vs_herbivores =
               sum(q2$significant_q05_vs_herbivores &
                   q2$ln_mean_difference_vs_herbivores > 0, na.rm = TRUE),
             q2_focal_higher_vs_omnivores =
               sum(q2$significant_q05_vs_omnivores &
                   q2$ln_mean_difference_vs_omnivores > 0, na.rm = TRUE))
}

counts <- rbind(run_type(sgb, "sgb"), run_type(genus, "genus"))
fwrite(counts, file.path(out_dir, "primary_counts.tsv"), sep = "\t")
saveRDS(list(meta = meta, sgb = sgb, genus = genus),
        file.path(out_dir, "aligned_raw_matrices.rds"), compress = "xz")
fwrite(data.table(input = c("SGB TPM", "metadata", "taxonomy"),
                  path = c(tpm_path, metadata_path, taxonomy_path),
                  md5 = unname(tools::md5sum(c(tpm_path, metadata_path,
                                                taxonomy_path)))),
       file.path(out_dir, "input_manifest.tsv"), sep = "\t")
message("Completed limma analyses for 2,978 SGBs and 708 genera.")
