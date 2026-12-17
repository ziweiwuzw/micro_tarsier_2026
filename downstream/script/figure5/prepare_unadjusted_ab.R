#!/usr/bin/env Rscript
# Figure 5a/b source data from the original limma fits without batch or project covariates.
suppressPackageStartupMessages(library(data.table))
root <- getOption("figure4.project_root", normalizePath(getwd()))
out <- file.path(root, "data/figure5/derived")
three <- fread(file.path(out, "KO_three_pair_limma_all_7592_annotated.csv"))
two <- fread(file.path(out, "KO_animal_food_vs_herbivores_all_7592.csv"))
stopifnot(nrow(three) == 7592L, nrow(two) == 7592L,
          !anyDuplicated(three$KO), !anyDuplicated(two$KO),
          setequal(three$KO, two$KO))
three <- three[match(two$KO, KO)]
stopifnot(identical(three$KO, two$KO))

model <- data.table(
  KO = two$KO,
  effect_CH = three$effect_ln1p_Focal_minus_Herbivores,
  p_CH = three$bonferroni_P_Focal_minus_Herbivores,
  effect_CO = three$effect_ln1p_Focal_minus_Omnivores,
  p_CO = three$bonferroni_P_Focal_minus_Omnivores,
  effect_OH = -three$effect_ln1p_Herbivores_minus_Omnivores,
  p_OH = three$bonferroni_P_Herbivores_minus_Omnivores,
  effect_AH = two[["Effect ln(TPM+1), animal food minus herbivores"]],
  p_AH = two[["limma Bonferroni-adjusted P"]],
  `KO function` = two[["KO function"]],
  `KEGG Level 2 category` = two[["KEGG Level 2 category"]],
  pooled_status = two$Direction,
  pairwise_status = "Other KOs"
)
model[three$Focal_higher_than_both, pairwise_status := "Western tarsier"]
model[three$Omnivores_higher_than_both, pairwise_status := "Omnivores"]
model[three$Herbivores_higher_than_both, pairwise_status := "Herbivores"]
model[p_CH < .05 & effect_CH > 0 & p_OH < .05 & effect_OH > 0 &
        p_CO >= .05,
      pairwise_status := "Western tarsier and omnivores"]
stopifnot(all(is.finite(model$effect_CH)), all(is.finite(model$effect_OH)),
          all(is.finite(model$p_AH)),
          identical(as.integer(table(factor(model$pooled_status,
            levels = c("Animal food higher", "Herbivores higher", "Not significant")))),
            c(3426L, 849L, 3317L)),
          identical(as.integer(table(factor(model$pairwise_status,
            levels = c("Western tarsier", "Omnivores", "Herbivores",
                       "Western tarsier and omnivores", "Other KOs")))),
            c(75L, 81L, 7L, 296L, 7133L)))
fwrite(model, file.path(out, "Figure5_unadjusted_7592_KO_model_source.csv"))

categories <- c(
  "Carbohydrate metabolism", "Glycan biosynthesis and metabolism",
  "Amino acid metabolism", "Metabolism of other amino acids",
  "Lipid metabolism", "Energy metabolism",
  "Metabolism of cofactors and vitamins",
  "Biosynthesis of other secondary metabolites",
  "Xenobiotics biodegradation and metabolism",
  "Membrane transport", "Signal transduction",
  "Drug resistance: antimicrobial")
sets <- c("Western tarsier", "Omnivores", "Tarsier and omnivores",
          "Animal food > Herbivores", "Herbivores > Animal food")
rows <- rbindlist(list(
  model[pairwise_status == "Western tarsier",
    .(KO, category_string = `KEGG Level 2 category`, set = sets[1L])],
  model[pairwise_status == "Omnivores",
    .(KO, category_string = `KEGG Level 2 category`, set = sets[2L])],
  model[pairwise_status == "Western tarsier and omnivores",
    .(KO, category_string = `KEGG Level 2 category`, set = sets[3L])],
  model[pooled_status == "Animal food higher",
    .(KO, category_string = `KEGG Level 2 category`, set = sets[4L])],
  model[pooled_status == "Herbivores higher",
    .(KO, category_string = `KEGG Level 2 category`, set = sets[5L])]
))
denom <- rows[, .(n_set = uniqueN(KO)), by = set]
stopifnot(identical(denom$n_set[match(sets, denom$set)],
                    c(75L, 81L, 296L, 3426L, 849L)))
links <- rbindlist(lapply(seq_len(nrow(rows)), function(i) {
  value <- rows$category_string[i]
  if (is.na(value) || !nzchar(trimws(value))) return(NULL)
  z <- unique(trimws(strsplit(value, ";", fixed = TRUE)[[1L]]))
  z[z == "Glycan metabolism"] <- "Glycan biosynthesis and metabolism"
  z <- unique(z[z %chin% categories])
  if (!length(z)) return(NULL)
  data.table(KO = rows$KO[i], set = rows$set[i], category = z)
}))
links <- unique(links)
counts <- links[, .(n_KOs = uniqueN(KO)), by = .(set, category)]
bars <- CJ(set = sets, category = categories, sorted = FALSE)
bars <- merge(bars, counts, by = c("set", "category"), all.x = TRUE, sort = FALSE)
bars <- merge(bars, denom, by = "set", sort = FALSE)
bars[is.na(n_KOs), n_KOs := 0L]
bars[, `:=`(proportion_pct = 100 * n_KOs / n_set,
             set_order = match(set, sets),
             category_order = match(category, categories))]
# One shared x-axis order: descending Animal-inclusive bar height.
animal_rank <- bars[set == sets[4L], .(category, animal_pct = proportion_pct)]
animal_rank[, original_order := match(category, categories)]
setorder(animal_rank, -animal_pct, original_order)
bars[, category_order := match(category, animal_rank$category)]
setorder(bars, set_order, category_order)
stopifnot(nrow(bars) == 60L, max(bars$proportion_pct) < 30)
fwrite(bars, file.path(out, "Figure5b_12_KEGG_Level2_five_sets_unadjusted.csv"))
message("Figure 5a/b unadjusted source data written to ", out)
