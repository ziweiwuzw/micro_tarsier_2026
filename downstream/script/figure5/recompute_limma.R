#!/usr/bin/env Rscript
# Optional statistical rerun. Run from the project root after installing limma.
suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})
root <- getOption("figure4.project_root", normalizePath(getwd()))
input <- file.path(root, "data/figure5/inputs")
out <- file.path(root, "data/figure5/derived")
ko <- fread(file.path(input, "sample_x_KO_potential.tsv.gz"))
meta <- fread(file.path(root, "data/meta/analysis_metadata.tsv"))
annot <- fread(file.path(input, "KO_function_KEGG_dictionary_7592.csv"))
meta <- meta[match(ko$sample_id, sample_id)]
stopifnot(nrow(ko) == 547L, ncol(ko) == 7593L,
          identical(meta$sample_id, ko$sample_id),
          setequal(annot$KO, names(ko)[-1L]))
Y <- t(log1p(as.matrix(ko[, -1L])))
storage.mode(Y) <- "double"
groups <- fifelse(meta$host_group == "focal", "Focal",
  fifelse(meta$diet %chin% c("Folivore", "Frugivore") |
          grepl("Other herbivores", meta$diet), "Herbivores", "Omnivores"))
stopifnot(identical(as.integer(table(groups)[c("Focal", "Herbivores", "Omnivores")]),
                    c(4L, 519L, 24L)))

# Three pairwise contrasts in one design; Bonferroni within each 7,592-KO contrast.
group <- factor(groups, levels = c("Focal", "Herbivores", "Omnivores"))
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
contrasts <- makeContrasts(
  Focal_minus_Herbivores = Focal - Herbivores,
  Focal_minus_Omnivores = Focal - Omnivores,
  Herbivores_minus_Omnivores = Herbivores - Omnivores,
  levels = design)
fit <- eBayes(contrasts.fit(lmFit(Y, design), contrasts))
res <- data.table(KO = rownames(Y))
for (name in colnames(contrasts)) {
  res[, (paste0("effect_ln1p_", name)) := unname(fit$coefficients[, name])]
  res[, (paste0("raw_P_", name)) := unname(fit$p.value[, name])]
  res[, (paste0("bonferroni_P_", name)) :=
        p.adjust(fit$p.value[, name], method = "bonferroni")]
}
e <- function(name) res[[paste0("effect_ln1p_", name)]]
p <- function(name) res[[paste0("bonferroni_P_", name)]] < .05
FH <- "Focal_minus_Herbivores"
FO <- "Focal_minus_Omnivores"
HO <- "Herbivores_minus_Omnivores"
res[, `:=`(
  Focal_higher_than_both = p(FH) & e(FH) > 0 & p(FO) & e(FO) > 0,
  Herbivores_higher_than_both = p(FH) & e(FH) < 0 & p(HO) & e(HO) > 0,
  Omnivores_higher_than_both = p(FO) & e(FO) < 0 & p(HO) & e(HO) < 0
)]
res <- merge(annot, res, by = "KO", sort = FALSE)
setcolorder(res, c(names(annot), setdiff(names(res), names(annot))))
setorder(res, KO)
stopifnot(nrow(res) == 7592L,
          sum(res$Focal_higher_than_both) == 75L,
          sum(res$Herbivores_higher_than_both) == 7L,
          sum(res$Omnivores_higher_than_both) == 81L)
fwrite(res, file.path(out, "KO_three_pair_limma_all_7592_annotated.csv"), na = "")

# Pooled animal-food contrast: four tarsier plus 24 omnivore samples vs 519 herbivores.
group2 <- factor(ifelse(groups == "Herbivores", "Herbivores", "Animal food"),
                 levels = c("Animal food", "Herbivores"))
design2 <- model.matrix(~ 0 + group2)
colnames(design2) <- c("Animal.food", "Herbivores")
fit2 <- eBayes(contrasts.fit(lmFit(Y, design2),
                            makeContrasts(Animal.food - Herbivores,
                                          levels = design2)))
pooled <- data.table(
  KO = rownames(Y),
  `Mean ln(TPM+1), animal food` = rowMeans(Y[, group2 == "Animal food", drop = FALSE]),
  `Mean ln(TPM+1), herbivores` = rowMeans(Y[, group2 == "Herbivores", drop = FALSE]),
  `Effect ln(TPM+1), animal food minus herbivores` = unname(fit2$coefficients[, 1L]),
  `Effect log2, animal food minus herbivores` = unname(fit2$coefficients[, 1L]) / log(2),
  `limma raw P` = unname(fit2$p.value[, 1L]),
  `limma Bonferroni-adjusted P` = p.adjust(fit2$p.value[, 1L], "bonferroni")
)
pooled[, Direction := fifelse(`limma Bonferroni-adjusted P` >= .05,
  "Not significant", fifelse(`Effect ln(TPM+1), animal food minus herbivores` > 0,
  "Animal food higher", "Herbivores higher"))]
pooled <- merge(annot, pooled, by = "KO", sort = FALSE)
setcolorder(pooled, c(names(annot), setdiff(names(pooled), names(annot))))
setorder(pooled, KO)
stopifnot(pooled[Direction == "Animal food higher", .N] == 3426L,
          pooled[Direction == "Herbivores higher", .N] == 849L)
fwrite(pooled, file.path(out, "KO_animal_food_vs_herbivores_all_7592.csv"), na = "")
message("Recomputed limma tables in ", out)
