#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))
root <- normalizePath(Sys.getenv("TARSIER_ROOT", "."))
for (rel in c("data/meta/sample_x_sgb_tpm", "data/figure5/inputs/sample_x_KO_potential")) {
  x <- as.data.table(readRDS(file.path(root, paste0(rel,".rds"))))
  stopifnot(nrow(x)==484L, !anyDuplicated(x$sample_id))
  suffix <- if (grepl("KO_potential",rel)) ".tsv.gz" else ".tsv"
  fwrite(x,file.path(root,paste0(rel,suffix)),sep="\t")
}
