# Run from R with source("script/figure2/run_genus_three_group_limma_in_R.R").
# Same three-group model and moderation as the existing Q2 analysis.
local({
suppressPackageStartupMessages({library(data.table); library(limma)})
source_paths <- vapply(sys.frames(), function(f) {
  if (is.null(f$ofile)) NA_character_ else as.character(f$ofile)
}, character(1))
source_paths <- source_paths[!is.na(source_paths)]
if (length(source_paths)) {
  script_path <- tail(source_paths, 1L)
} else {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) != 1L) stop("Cannot locate the running script")
  script_path <- sub("^--file=", "", file_arg)
}
script_dir <- dirname(normalizePath(script_path, mustWork = TRUE))
project <- normalizePath(file.path(script_dir, "../.."), mustWork = TRUE)
data_dir <- file.path(project, "data/statiscal")
out <- file.path(data_dir, "three_group_limma", "genus")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(file.path(data_dir, "aligned_raw_matrices.rds"))
meta <- as.data.table(x$meta)
raw <- x$genus
ids <- colnames(raw)
stopifnot(nrow(raw)==547L, length(ids)==708L, !anyNA(raw), all(raw>=0),
          nrow(meta)==nrow(raw), !anyDuplicated(meta$sample_id),
          all(is.finite(raw)))
# The saved RDS stores metadata in the same row order as both matrices.
meta[, group := fcase(host_species=="Cephalopachus_bancanus", "Focal",
 diet=="Omnivore", "Omnivores",
 diet %in% c("Folivore","Frugivore","Other herbivores (Frug/Fol or Frug/Gum)"),
 "Herbivores", default=NA_character_)]
stopifnot(!anyNA(meta$group))
group <- factor(meta$group, levels=c("Focal","Herbivores","Omnivores"))
design <- model.matrix(~0+group)
colnames(design) <- levels(group)
y <- t(log1p(raw)); rownames(y)<-ids; colnames(y)<-meta$sample_id
contrast <- makeContrasts(Focal_vs_Herbivores=Focal-Herbivores,
 Focal_vs_Omnivores=Focal-Omnivores,
 Omnivores_vs_Herbivores=Omnivores-Herbivores, levels=design)
fit <- eBayes(contrasts.fit(lmFit(y,design), contrast), trend=FALSE, robust=FALSE)
wide <- data.table(genus_id=ids)
all_tests <- list()
sides <- list(c("Western","Herbivores"),c("Western","Omnivores"),
              c("Omnivores","Herbivores"))
for (j in seq_len(ncol(contrast))) {
 name <- colnames(contrast)[j]
 tab <- topTable(fit,coef=j,number=Inf,adjust.method="bonferroni",sort.by="none")
 stopifnot(identical(rownames(tab),ids),
  isTRUE(all.equal(tab$adj.P.Val,p.adjust(tab$P.Value,"bonferroni"))))
 tests <- data.table(genus_id=ids,comparison=name,ln_mean_difference=tab$logFC,
 moderated_t=tab$t,p_value=tab$P.Value,q_bonferroni=tab$adj.P.Val)
 tests[, significant_side := fifelse(q_bonferroni<0.05 & ln_mean_difference>0,
 sides[[j]][1], fifelse(q_bonferroni<0.05 & ln_mean_difference<0,
 sides[[j]][2], "Not significant"))]
 all_tests[[name]] <- tests
 wide[, (paste0(name,"_ln_difference")):=tab$logFC]
 wide[, (paste0(name,"_q_bonferroni")):=tab$adj.P.Val]
}
a <- all_tests$Focal_vs_Herbivores
b <- all_tests$Focal_vs_Omnivores
c <- all_tests$Omnivores_vs_Herbivores
western <- a$significant_side=="Western" & b$significant_side=="Western"
omni <- b$significant_side=="Omnivores" & c$significant_side=="Omnivores"
herb <- a$significant_side=="Herbivores" & c$significant_side=="Herbivores"
stopifnot(all(as.integer(western)+as.integer(omni)+as.integer(herb)<=1L))
wide[, significant_group := fcase(western,"Western",omni,"Omnivores",
 herb,"Herbivores",default="Not higher than both")]
tax <- fread(file.path(data_dir,"sgb_taxonomy_map.tsv"))
stopifnot(all(c("genus","family") %in% names(tax)))
tax[, genus_key := sub("^g__","",genus)]
families <- lapply(ids,function(g)unique(tax[genus_key==g,family]))
stopifnot(all(lengths(families)==1L))
wide[, `:=`(genus=paste0("g__",ids),
            family=vapply(families,`[[`,character(1),1L))]
old <- fread(file.path(data_dir,"genus_Q2_focal_higher_both_summary.tsv"))
stopifnot(sum(western)==78L,setequal(ids[western],old[["Feature ID"]]))
# Verify both old contrasts as well as membership, to detect any model change.
old_order <- match(old[["Feature ID"]],ids)
stopifnot(isTRUE(all.equal(a$q_bonferroni[old_order],
 old[["limma adjusted P (vs Herbivores)"]],tolerance=1e-10)),
 isTRUE(all.equal(b$q_bonferroni[old_order],
 old[["limma adjusted P (vs Omnivores)"]],tolerance=1e-10)))
fwrite(rbindlist(all_tests),file.path(out,"genus_three_pairwise_tests.csv"))
fwrite(wide,file.path(out,"genus_all_708_group_assignments.csv"))
for (label in c("Western","Omnivores","Herbivores")) {
 selected <- wide[significant_group==label][order(genus_id)]
 fwrite(selected,file.path(out,paste0(label,"_higher_than_both_genera.csv")))
 fwrite(selected[,.(genus_id)],file.path(out,paste0(label,"_genus_IDs.tsv")),sep="\t")
}
counts <- data.table(group=c("Western","Omnivores","Herbivores","Not higher than both"))
counts[,n_genera:=vapply(group,function(g)sum(wide$significant_group==g),integer(1))]
fwrite(counts,file.path(out,"genus_group_counts.csv"))
fwrite(meta[,.(n_samples=.N,n_host_species=uniqueN(host_species)),by=group],
 file.path(out,"sample_group_counts.csv"))
writeLines(c("Western Q2 78 membership: PASS; both original Q2 q-values: PASS",
 paste("R",getRversion(),"; limma",packageVersion("limma")),
 "All comparisons: one three-group model on ln(TPM+1), no CLR or truncation.",
 "eBayes(trend=FALSE, robust=FALSE); two-sided moderated t-tests.",
 "Bonferroni correction across 708 genera separately for each contrast.",
 "Each assigned group must be significantly higher (q<0.05) than BOTH other groups.",
 "No raw-TPM peak assignment, prevalence or abundance threshold was used.",
 "Genera not higher than both remain unassigned; functional analyses have not been rerun."),
 file.path(out,"validation_and_method.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
print(counts)
message("Saved three-group genus results to: ",out)
})
