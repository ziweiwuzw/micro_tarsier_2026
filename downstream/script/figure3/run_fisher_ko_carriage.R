#!/usr/bin/env Rscript
# KO prevalence in representative MAGs of 173 western tarsier-enriched SGBs.
suppressPackageStartupMessages({
  library(data.table)
  library(Matrix)
})

script_args <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source_frames <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names=FALSE)
script_path <- tail(c(script_args, source_frames), 1L)
if (!length(script_path) || !file.exists(script_path))
  stop("Run this file with Rscript or source() the file from R/RStudio.")
root <- normalizePath(file.path(dirname(normalizePath(script_path)), "../.."), mustWork=TRUE)
inputs <- file.path(root, "data/figure3/inputs")
out <- file.path(root, "data/figure3/derived")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
sgb_file <- file.path(root, "data/statiscal/sgb_Q1_focal_higher_summary.tsv")
matrix_file <- file.path(inputs, "SGB_x_KO_representative_binary_sparse.rds")
stopifnot(file.exists(sgb_file), file.exists(matrix_file))

sgb <- fread(sgb_file)
carriage <- readRDS(matrix_file)
stopifnot(inherits(carriage, "sparseMatrix"),
          all(carriage@x == 1), !anyDuplicated(rownames(carriage)),
          !anyDuplicated(colnames(carriage)),
          !anyDuplicated(sgb[["Feature ID"]]),
          all(sgb[["Feature ID"]] %in% rownames(carriage)))
q1 <- sgb[["Feature ID"]]
stopifnot(length(q1) == 173L, nrow(carriage) == 2978L,
          ncol(carriage) == 7592L)

mod <- readRDS(file.path(inputs, "kegg_module_mapping_20261018.rds"))
map <- readRDS(file.path(inputs, "kegg_pathway_mapping_20261019.rds"))
mod_names <- unique(as.data.table(mod$links))[
  unique(as.data.table(mod$names)), on = "module_id"]
map_names <- unique(as.data.table(map$links))[
  unique(as.data.table(map$names)), on = "category_id"]
setnames(map_names, c("category_id", "category_name"),
         c("pathway_id", "pathway_name"))
setnames(mod_names, "module_id", "annotation_id")
setnames(map_names, "pathway_id", "annotation_id")

collapse_ids <- function(dt) {
  dt[, .(annotation_ids = paste(sort(unique(annotation_id)), collapse = ";")),
     by = ko_id]
}
mod_ids <- collapse_ids(mod_names)
map_ids <- collapse_ids(map_names)
setnames(mod_ids, "annotation_ids", "KEGG_module")
setnames(map_ids, "annotation_ids", "KEGG_pathway_map")

total_carriers <- as.integer(Matrix::colSums(carriage))
names(total_carriers) <- colnames(carriage)
results <- list()
for (set_name in "Q1_173") {
  focal_ids <- q1
  remaining_ids <- setdiff(rownames(carriage), focal_ids)
  n_focal <- length(focal_ids)
  n_remaining <- length(remaining_ids)
  focal_yes <- as.integer(Matrix::colSums(carriage[focal_ids, , drop = FALSE]))
  remaining_yes <- total_carriers - focal_yes
  focal_no <- n_focal - focal_yes
  remaining_no <- n_remaining - remaining_yes
  stopifnot(all(focal_yes >= 0), all(remaining_yes >= 0),
            all(focal_no >= 0), all(remaining_no >= 0))

  # Two-sided Fisher tests; BH is applied to all 7,592 KOs in each comparison.
  fit <- lapply(seq_along(total_carriers), function(i) {
    tab <- matrix(c(focal_yes[i], focal_no[i],
                    remaining_yes[i], remaining_no[i]), nrow = 2L,
                  byrow = TRUE)
    test <- stats::fisher.test(tab, alternative = "two.sided")
    c(p = test$p.value, odds_ratio = unname(test$estimate))
  })
  fit <- do.call(rbind, fit)
  result <- data.table(
    SGB_set = set_name,
    KO = colnames(carriage),
    focal_carriers = focal_yes,
    focal_total = n_focal,
    focal_prevalence = focal_yes / n_focal,
    remaining_carriers = remaining_yes,
    remaining_total = n_remaining,
    remaining_prevalence = remaining_yes / n_remaining,
    prevalence_difference = focal_yes / n_focal - remaining_yes / n_remaining,
    fisher_odds_ratio = fit[, "odds_ratio"],
    fisher_P = fit[, "p"],
    BH_FDR = p.adjust(fit[, "p"], method = "BH")
  )
  result[, direction := fifelse(prevalence_difference > 0,
                                "Focal-higher",
                                fifelse(prevalence_difference < 0,
                                        "Remaining-higher", "Equal"))]
  result <- merge(result, mod_ids, by.x = "KO", by.y = "ko_id",
                  all.x = TRUE, sort = FALSE)
  result <- merge(result, map_ids, by.x = "KO", by.y = "ko_id",
                  all.x = TRUE, sort = FALSE)
  setcolorder(result, c("SGB_set", "KO", "focal_carriers", "focal_total",
                        "focal_prevalence", "remaining_carriers",
                        "remaining_total", "remaining_prevalence",
                        "prevalence_difference", "fisher_odds_ratio",
                        "fisher_P", "BH_FDR", "direction",
                        "KEGG_module", "KEGG_pathway_map"))
  setorder(result, BH_FDR, -prevalence_difference, KO)
  focal_hits <- result[BH_FDR < 0.05 & direction == "Focal-higher"]
  other_hits <- result[BH_FDR < 0.05 & direction == "Remaining-higher"]
  fwrite(result, file.path(out, paste0(set_name, "_all_KO_Fisher_BH.tsv")),
         sep = "\t")
  fwrite(focal_hits,
         file.path(out, paste0(set_name, "_focal_enriched_KO.csv")))
  results[[set_name]] <- result

  for (type in c("Module", "Pathway")) {
    annot <- if (type == "Module") mod_names else map_names
    annot <- unique(annot[, .(ko_id, annotation_id,
                              annotation_name = if (type == "Module")
                                module_name else pathway_name)])
    summary <- merge(annot, focal_hits[, .(KO)], by.x = "ko_id",
                     by.y = "KO", sort = FALSE)
    summary <- summary[, .(focal_enriched_KOs = uniqueN(ko_id),
                            KO_ids = paste(sort(unique(ko_id)),
                                           collapse = ";")),
                       by = .(annotation_id, annotation_name)]
    setorder(summary, -focal_enriched_KOs, annotation_id)
    fwrite(summary,
           file.path(out, paste0(set_name, "_", tolower(type),
                                 "_descriptive_counts.tsv")), sep = "\t")
  }
  cat(set_name, ": ", n_focal, " vs ", n_remaining,
      "; focal-higher KO=", nrow(focal_hits),
      "; remaining-higher KO=", nrow(other_hits), "\n", sep = "")
}
