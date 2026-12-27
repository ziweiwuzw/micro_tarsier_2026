#!/usr/bin/env Rscript
# KO carriage Fisher tests for the 176 SGBs selected by the 484-sample limma analysis.
suppressPackageStartupMessages({library(data.table); library(Matrix)})
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
stopifnot(length(script)==1L)
if (!file.exists(script)) script <- gsub("~+~"," ",script,fixed=TRUE)
root <- normalizePath(file.path(dirname(normalizePath(script)), "../.."))
inp <- file.path(root, "data/figure3/inputs")
out <- file.path(root, "data/figure3/derived")
dir.create(out, recursive=TRUE, showWarnings=FALSE)
selection_file <- file.path(root, "data/statiscal/sgb_Q1_focal_higher_summary_484.tsv")
matrix_file <- file.path(inp, "SGB_x_KO_representative_binary_sparse.rds")
dictionary_file <- file.path(root, "data/figure5/inputs/KO_function_KEGG_dictionary_7592.csv")
focal <- fread(selection_file)$Feature_ID
m <- readRDS(matrix_file)
dict <- fread(dictionary_file)
stopifnot(length(focal)==176L, !anyDuplicated(focal), all(focal %in% rownames(m)),
          nrow(m)==2978L, ncol(m)==7592L, all(m@x==1),
          identical(sort(colnames(m)),sort(dict$KO)))
n1 <- length(focal); n2 <- nrow(m)-n1
a <- as.integer(Matrix::colSums(m[focal,,drop=FALSE]))
b <- as.integer(Matrix::colSums(m))-a
fits <- lapply(seq_along(a),function(i)
  fisher.test(matrix(c(a[i],n1-a[i],b[i],n2-b[i]),2,byrow=TRUE),
              alternative="two.sided",conf.level=.95))
p <- vapply(fits,`[[`,numeric(1),"p.value")
or <- vapply(fits,function(x)unname(x$estimate),numeric(1))
ci <- t(vapply(fits,function(x)unname(x$conf.int),numeric(2)))
ids <- function(file,id){
  z <- unique(as.data.table(readRDS(file)$links)[,.(KO=ko_id,term=get(id))])
  z[,.(ids=paste(sort(unique(term)),collapse=";")),by=KO]
}
mod <- ids(file.path(inp,"kegg_module_mapping_20261018.rds"),"module_id")
map <- ids(file.path(inp,"kegg_pathway_mapping_20261019.rds"),"category_id")
setnames(mod,"ids","KEGG_module");setnames(map,"ids","KEGG_pathway_map")
d <- data.table(SGB_set="Q1_176",KO=colnames(m),
  focal_carriers=a,focal_total=n1,focal_prevalence=a/n1,
  remaining_carriers=b,remaining_total=n2,remaining_prevalence=b/n2,
  prevalence_difference=a/n1-b/n2,fisher_odds_ratio=or,
  fisher_P=p,BH_FDR=p.adjust(p,"BH"))
d[,direction:=fifelse(prevalence_difference>0,"Focal-higher",
                     fifelse(prevalence_difference<0,"Remaining-higher","Equal"))]
d <- merge(d,mod,by="KO",all.x=TRUE,sort=FALSE)
d <- merge(d,map,by="KO",all.x=TRUE,sort=FALSE)
idx <- match(d$KO,colnames(m))
ratio <- ifelse(b>0,(a/n1)/(b/n2),ifelse(a>0,Inf,NA_real_))
d[, `:=`(Feature_ID=KO,Description=dict[["KO function"]][match(KO,dict$KO)],
  Group1_total=n1,Group2_total=n2,Group1_positive=focal_carriers,
  Group2_positive=remaining_carriers,Group1_negative=n1-focal_carriers,
  Group2_negative=n2-remaining_carriers,
  Group1_prevalence_pct=100*focal_prevalence,
  Group2_prevalence_pct=100*remaining_prevalence,
  Prevalence_difference_pp=100*prevalence_difference,
  Prevalence_ratio=ratio[idx],Odds_ratio=fisher_odds_ratio,
  OR_CI95_lower=ci[idx,1],OR_CI95_upper=ci[idx,2],
  P_value=fisher_P,BH_adjusted_P=BH_FDR)]
setorder(d,BH_FDR,-prevalence_difference,KO)
stopifnot(nrow(d)==7592L,!anyNA(d$BH_FDR),
          all(d$focal_total==176L),all(d$remaining_total==2802L))
fwrite(d,file.path(out,"Q1_176_all_KO_Fisher_BH.tsv"),sep="\t",na="NA")
fwrite(d[BH_FDR<.05 & direction=="Focal-higher"],
       file.path(out,"Q1_176_focal_enriched_KO.csv"))
fwrite(data.table(input=c("S4 selection","SGB by KO matrix","KO dictionary"),
  md5=unname(tools::md5sum(c(selection_file,matrix_file,dictionary_file)))),
  file.path(out,"input_manifest.tsv"),sep="\t")
cat("Q1_176:",n1,"vs",n2,"; focal-higher KO=",
    d[BH_FDR<.05 & prevalence_difference>0,.N],
    "; remaining-higher KO=",d[BH_FDR<.05 & prevalence_difference<0,.N],"\n")
