# Source in R/RStudio to compare pooled Western tarsier + omnivore samples
# with herbivores, and contrast this with separate-group significance.
local({
  limma_library <- Sys.getenv("LIMMA_LIBRARY", "")
  if (nzchar(limma_library)) .libPaths(c(limma_library, .libPaths()))
  suppressPackageStartupMessages({
    library(data.table)
    library(limma)
  })
  source_paths <- vapply(sys.frames(), function(f)
    if (is.null(f$ofile)) NA_character_ else as.character(f$ofile), character(1))
  source_paths <- source_paths[!is.na(source_paths)]
  if (!length(source_paths)) stop("Source this file in R/RStudio")
  project <- normalizePath(file.path(dirname(normalizePath(tail(source_paths, 1L))), "../.."))
  data_dir <- file.path(project, "data/statiscal")
  previous_dir <- file.path(data_dir, "three_group_limma")
  out <- file.path(data_dir, "pooled_western_omnivore_vs_herbivores")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  x <- readRDS(file.path(data_dir, "aligned_raw_matrices.rds"))
  meta <- as.data.table(x$meta)
  stopifnot(nrow(meta) == 547L, !anyDuplicated(meta$sample_id),
            nrow(x$sgb) == 547L, ncol(x$sgb) == 2978L,
            nrow(x$genus) == 547L, ncol(x$genus) == 708L)
  meta[, pooled_group := fcase(
    host_species == "Cephalopachus_bancanus", "WesternOmnivores",
    diet == "Omnivore", "WesternOmnivores",
    diet %in% c("Folivore", "Frugivore",
                "Other herbivores (Frug/Fol or Frug/Gum)"), "Herbivores",
    default = NA_character_)]
  stopifnot(!anyNA(meta$pooled_group),
            meta[pooled_group == "WesternOmnivores", .N] == 28L,
            meta[pooled_group == "Herbivores", .N] == 519L,
            meta[host_species == "Cephalopachus_bancanus", .N] == 4L,
            meta[diet == "Omnivore", .N] == 24L)
  group <- factor(meta$pooled_group, levels = c("Herbivores", "WesternOmnivores"))
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  contrast <- limma::makeContrasts(WesternOmnivores - Herbivores, levels = design)

  summaries <- list()
  for (kind in c("sgb", "genus")) {
    raw <- x[[kind]]
    ids <- colnames(raw)
    expected <- if (kind == "sgb") 2978L else 708L
    stopifnot(length(ids) == expected, !anyDuplicated(ids),
              !anyNA(raw), all(is.finite(raw)), all(raw >= 0))
    if (kind == "sgb") stopifnot(max(abs(rowSums(raw) - 1e6)) < 1)
    y <- t(log1p(raw))
    rownames(y) <- ids
    colnames(y) <- meta$sample_id
    fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, design), contrast),
                         trend = FALSE, robust = FALSE)
    tab <- limma::topTable(fit, number = Inf, sort.by = "none",
                           adjust.method = "bonferroni")
    stopifnot(identical(rownames(tab), ids),
              isTRUE(all.equal(tab$adj.P.Val,
                               p.adjust(tab$P.Value, "bonferroni"))))

    old_file <- if (kind == "sgb")
      file.path(previous_dir, "sgb_three_pairwise_tests.csv") else
      file.path(previous_dir, "genus", "genus_three_pairwise_tests.csv")
    old_assign_file <- if (kind == "sgb")
      file.path(previous_dir, "sgb_all_2978_group_assignments.csv") else
      file.path(previous_dir, "genus", "genus_all_708_group_assignments.csv")
    old <- fread(old_file)
    old_assign <- fread(old_assign_file)
    key <- if (kind == "sgb") "sgb_id" else "genus_id"
    west <- old[comparison == "Focal_vs_Herbivores"]
    omni <- old[comparison == "Omnivores_vs_Herbivores"]
    stopifnot(nrow(west) == expected, nrow(omni) == expected,
              setequal(west[[key]], ids), setequal(omni[[key]], ids),
              setequal(old_assign[[key]], ids))
    iw <- match(ids, west[[key]])
    io <- match(ids, omni[[key]])
    ia <- match(ids, old_assign[[key]])
    independent <- west$q_bonferroni[iw] < 0.05 &
                   west$ln_mean_difference[iw] > 0 &
                   omni$q_bonferroni[io] < 0.05 &
                   omni$ln_mean_difference[io] > 0
    pooled_high <- tab$adj.P.Val < 0.05 & tab$logFC > 0
    herb_high <- tab$adj.P.Val < 0.05 & tab$logFC < 0
    result <- data.table(
      feature_id = ids,
      pooled_ln_mean_difference = tab$logFC,
      pooled_moderated_t = tab$t,
      pooled_p_value = tab$P.Value,
      pooled_q_bonferroni = tab$adj.P.Val,
      pooled_higher = pooled_high,
      herbivores_higher = herb_high,
      western_vs_herb_ln_difference = west$ln_mean_difference[iw],
      western_vs_herb_q_bonferroni = west$q_bonferroni[iw],
      omnivores_vs_herb_ln_difference = omni$ln_mean_difference[io],
      omnivores_vs_herb_q_bonferroni = omni$q_bonferroni[io],
      independently_higher_in_both = independent,
      old_three_group_assignment = old_assign$significant_group[ia])
    if (kind == "sgb") {
      result[, `:=`(genus = old_assign$genus[ia],
                    species = old_assign$species[ia])]
    } else {
      result[, `:=`(genus = old_assign$genus[ia],
                    family = old_assign$family[ia])]
    }
    stopifnot(!anyNA(result$pooled_q_bonferroni),
              sum(independent & pooled_high) == sum(independent))
    fwrite(result, file.path(out, paste0(kind, "_all_tests.csv")))
    fwrite(result[pooled_higher == TRUE][order(feature_id)],
           file.path(out, paste0(kind, "_pooled_higher.csv")))
    fwrite(result[independently_higher_in_both == TRUE][order(feature_id)],
           file.path(out, paste0(kind, "_independently_higher_in_both.csv")))
    summaries[[kind]] <- data.table(
      feature_type = kind, tested = expected,
      pooled_higher = sum(pooled_high), herbivores_higher = sum(herb_high),
      western_vs_herb_higher = sum(west$q_bonferroni[iw] < 0.05 &
                                  west$ln_mean_difference[iw] > 0),
      omnivores_vs_herb_higher = sum(omni$q_bonferroni[io] < 0.05 &
                                    omni$ln_mean_difference[io] > 0),
      independently_higher_in_both = sum(independent),
      both_independent_and_pooled = sum(independent & pooled_high),
      pooled_only = sum(pooled_high & !independent))
  }
  summary <- rbindlist(summaries)
  fwrite(summary, file.path(out, "comparison_counts.csv"))
  fwrite(meta[, .(samples = .N, host_species = uniqueN(host_species)), by = pooled_group],
         file.path(out, "sample_group_counts.csv"))
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
  print(summary)
  message("Saved pooled and independent-comparison results to: ", out)
})
