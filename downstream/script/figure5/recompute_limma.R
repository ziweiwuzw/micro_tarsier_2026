#!/usr/bin/env Rscript
# Figure 5 unadjusted limma models from TableS1's Include sample list.
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(limma)
})
root <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "../.."))
input <- file.path(root, "data/figure5/inputs")
out <- file.path(root, "data/figure5/derived")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
meta <- fread(file.path(root,"data/meta/analysis_metadata.tsv"))
stopifnot(nrow(meta)==484L,uniqueN(meta$host_species)==32L)
meta[, diet_group := fifelse(host_group == "focal", "Western tarsier",
  fifelse(diet == "Omnivore", "Omnivores",
    fifelse(diet == "Folivore", "Folivores",
      fifelse(diet == "Frugivore", "Frugivores", "Other herbivores"))))]
fwrite(meta[, .(n_samples = .N, diet_group = unique(diet_group)),
            by = host_species],
       file.path(out, "species_diet_and_sample_counts.csv"))

ko <- fread(file.path(input, "sample_x_KO_potential.tsv.gz"))
annot <- fread(file.path(input, "KO_function_KEGG_dictionary_7592.csv"))
stopifnot(nrow(ko) == 484L, ncol(ko) == 7593L,
          setequal(annot$KO, names(ko)[-1L]),
          all(meta$sample_id %chin% ko$sample_id))
ko <- ko[match(meta$sample_id, sample_id)]
stopifnot(identical(ko$sample_id, meta$sample_id), nrow(ko) == 484L)
Y <- t(log1p(as.matrix(ko[, -1L])))
storage.mode(Y) <- "double"
groups <- fifelse(meta$host_group == "focal", "Focal",
  fifelse(meta$diet == "Omnivore", "Omnivores", "Herbivores"))
group_counts <- table(factor(groups,
  levels = c("Focal", "Herbivores", "Omnivores")))
stopifnot(identical(as.integer(group_counts), c(4L, 456L, 24L)))
fwrite(data.table(group = names(group_counts), n_samples = as.integer(group_counts)),
       file.path(out, "Figure5_484_group_counts.csv"))

# Three-group model: each Bonferroni adjustment covers 7,592 KOs per contrast.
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
stopifnot(nrow(res) == 7592L)
fwrite(res, file.path(out, "KO_three_pair_limma_all_7592_annotated.csv"), na = "")

# Separate pooled model: four tarsier and 24 omnivores versus 456 herbivores.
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
stopifnot(nrow(pooled) == 7592L)
fwrite(pooled, file.path(out, "KO_animal_food_vs_herbivores_all_7592.csv"), na = "")

# Retain the selected 25 KOs, recalculate all 32 species means and Z-scores.
spec <- fread(file.path(out, "Figure4c_25_KO_candidate_manifest.csv"))
stopifnot(nrow(spec) == 25L, !anyDuplicated(spec$KO),
          all(spec$KO %chin% rownames(Y)))
species <- fread(file.path(out, "panel_d_species_tree_order_and_diet.csv"))
stopifnot(nrow(species) == 32L,
          setequal(species$host_species, meta$host_species))
model_lookup <- data.table(KO = res$KO,
  p_CH = res$bonferroni_P_Focal_minus_Herbivores,
  effect_CH = res$effect_ln1p_Focal_minus_Herbivores,
  p_CO = res$bonferroni_P_Focal_minus_Omnivores,
  effect_CO = res$effect_ln1p_Focal_minus_Omnivores,
  p_OH = res$bonferroni_P_Herbivores_minus_Omnivores,
  effect_OH = -res$effect_ln1p_Herbivores_minus_Omnivores,
  pooled_status = pooled$Direction)
model_lookup[, pairwise_status := "Other KOs"]
model_lookup[res$Focal_higher_than_both, pairwise_status := "Western tarsier"]
model_lookup[res$Omnivores_higher_than_both, pairwise_status := "Omnivores"]
model_lookup[res$Herbivores_higher_than_both, pairwise_status := "Herbivores"]
model_lookup[p_CH < .05 & effect_CH > 0 & p_OH < .05 & effect_OH > 0 &
               p_CO >= .05,
             pairwise_status := "Western tarsier and omnivores"]
spec[, `:=`(binary_status = model_lookup$pooled_status[match(KO, model_lookup$KO)],
           pairwise_status = model_lookup$pairwise_status[match(KO, model_lookup$KO)])]
fwrite(spec, file.path(out, "Figure4c_25_KO_candidate_manifest.csv"))
Z <- Y[spec$KO, , drop = FALSE]
mean_matrix <- sapply(species$host_species, function(s)
  rowMeans(Z[, meta$host_species == s, drop = FALSE]))
rownames(mean_matrix) <- spec$KO
colnames(mean_matrix) <- species$host_species
row_sd <- apply(mean_matrix, 1L, sd)
stopifnot(all(is.finite(row_sd)), all(row_sd > 0))
row_Z <- sweep(sweep(mean_matrix, 1L, rowMeans(mean_matrix), `-`),
               1L, row_sd, `/`)
heatmap <- data.table(KO = rep(spec$KO, times = 32L),
  host_species = rep(species$host_species, each = 25L),
  row_Z = as.vector(row_Z),
  species_order = rep(seq_len(32L), each = 25L),
  row_order = rep(spec$row_order, times = 32L),
  mean_log1p = as.vector(mean_matrix))
stopifnot(nrow(heatmap) == 800L, !anyNA(heatmap))
fwrite(heatmap, file.path(out, "Figure4c_25_KO_heatmap_source.csv"))
message("Recomputed Figure 5 KO models and heatmap from ", nrow(meta),
        " included samples; 32 species; 7,592 KOs.")
