#!/usr/bin/env Rscript
# Reproduce the 744 trait tests from the representative-MAG presence matrix.
suppressPackageStartupMessages(library(data.table))
arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- if (length(arg)) normalizePath(file.path(dirname(sub("^--file=", "", arg[[1L]])), "../../..")) else normalizePath(getwd())
input_dir <- file.path(root, "data/figure5/inputs/supplement_sgb_traits")
out_dir <- file.path(root, "data/figure5/derived/supplement_sgb_traits")
catalogue <- fread(file.path(input_dir, "trait_catalogue_744.tsv"))
membership <- fread(file.path(out_dir, "sgb_group_membership_2978.tsv"))
binary <- fread(file.path(out_dir, "sgb_representative_MAG_binary_2978x744.tsv.gz"))
stopifnot(nrow(catalogue) == 744L, nrow(binary) == 2978L,
          !anyDuplicated(catalogue$matrix_column), !anyDuplicated(binary$sgb_id),
          setequal(binary$sgb_id, membership$sgb_id),
          all(catalogue$matrix_column %chin% names(binary)))
group <- membership$binary_limma_group[match(binary$sgb_id, membership$sgb_id)]
animal <- which(group == "Animal-inclusive")
plant <- which(group == "Plant-dominated")
stopifnot(length(animal) == 238L, length(plant) == 512L)
one_trait <- function(j) {
  z <- binary[[catalogue$matrix_column[[j]]]]
  stopifnot(all(z %in% 0:1))
  a <- sum(z[animal] == 1L)
  b <- sum(z[plant] == 1L)
  p <- fisher.test(matrix(c(a, 238L-a, b, 512L-b), nrow=2L, byrow=TRUE),
                   alternative="two.sided")$p.value
  data.table(resource=catalogue$resource[[j]], trait=catalogue$endpoint[[j]],
             trait_label=catalogue$label[[j]],
             matrix_column=catalogue$matrix_column[[j]],
             animal_present=a, animal_absent=238L-a,
             plant_present=b, plant_absent=512L-b,
             animal_prevalence=a/238, plant_prevalence=b/512,
             prevalence_difference_pp=100*(a/238-b/512), fisher_p=p)
}
result <- rbindlist(lapply(seq_len(nrow(catalogue)), one_trait))
result[, bh_q_by_resource := p.adjust(fisher_p, "BH"), by=resource]
result[, bh_q_all_744 := p.adjust(fisher_p, "BH")]
result[, significant_by_resource := bh_q_by_resource < 0.05]
result[, significant_all_744 := bh_q_all_744 < 0.05]
fwrite(result, file.path(out_dir, "sgb_binary_fisher_all_744.tsv"), sep="\t")
message("Recomputed 744 representative-MAG trait tests")
