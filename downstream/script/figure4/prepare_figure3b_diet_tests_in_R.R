#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(ape);library(vegan);library(Matrix)})
project <- normalizePath(Sys.getenv("TARSIER_ROOT","."))
out <- file.path(project,"data/figure4/four_distances")
main <- readRDS(file.path(project,"data/figure4/derived/figure_plot_cache.rds"))
meta <- as.data.table(main$meta)
tpm <- fread(file.path(project,"data/meta/sample_x_sgb_tpm.tsv"))
stopifnot(nrow(tpm)==484L, identical(tpm$sample_id,meta$sample_id))
sgb_ab <- as.matrix(tpm[,-"sample_id"])
sgb_pa <- sgb_ab>0
K <- readRDS(file.path(project,"data/figure3/inputs/SGB_x_KO_representative_binary_sparse.rds"))
stopifnot(nrow(K)==2978L,ncol(K)==7592L,all(K@x==1),identical(rownames(K),colnames(sgb_ab)))
ko_ab <- as.matrix(sgb_ab %*% K)
ko_pa <- (as.matrix((sgb_pa*1)%*%K)>0)*1L
matrices <- list(SGB_Jaccard=sgb_pa,KO_abundance_Aitchison=ko_ab,KO_presence_Jaccard=ko_pa)
clr <- function(x) { z<-log1p(x); z-rowMeans(z) }
# Recompute the exact statistic families displayed in S5/S6.
source(file.path(project,'script/figure4/pgls_helper.R'))
species <- unique(meta[,.(host_species,diet)])
species <- species[match(main$host_tree$tip.label,host_species)]
species[,diet5:=fcase(diet=='Insectivore','Western tarsier',diet=='Omnivore','Omnivores',diet=='Folivore','Folivore',diet=='Frugivore','Frugivore',default='Other herbivores')]
rows <- list()
for(metric in c('SGB_Aitchison',names(matrices))) {
  m <- if(metric=='SGB_Aitchison') sgb_ab else matrices[[metric]]
  ids <- main$host_tree$tip.label
  if(grepl('Jaccard$',metric)) {
    sd <- as.matrix(vegdist(m,method='jaccard',binary=TRUE))
    h <- matrix(0,length(ids),nrow(m))
    for(i in seq_along(ids)) h[i,meta$host_species==ids[i]] <- 1/sum(meta$host_species==ids[i])
    d <- h%*%sd%*%t(h); d<-(d+t(d))/2; diag(d)<-0
  } else {
    z <- clr(m)
    means <- t(vapply(ids,function(s)colMeans(z[meta$host_species==s,,drop=FALSE]),numeric(ncol(m))))
    d <- as.matrix(dist(means))
  }
  rownames(d)<-colnames(d)<-ids
  for(dataset in c('all_32_species','without_tarsier_31_species')) {
    tr <- if(dataset=='all_32_species')main$host_tree else drop.tip(main$host_tree,'Cephalopachus_bancanus')
    tips<-tr$tip.label; dd<-d[tips,tips]
    ord<-wcmdscale(as.dist(dd),eig=TRUE,k=length(tips)-1L,add='cailliez')
    tbl<-species[match(tips,host_species)]
    grp<-tbl$diet5
    C<-vcv.phylo(tr,corr=FALSE)[tips,tips]
    set.seed(20261212L)
    fit<-adonis2(as.dist(dd)~grp,data=data.frame(grp),permutations=9999L)
    pgls<-gls_pgls(ord$points[,1],grp,C)
    rows[[length(rows)+1L]]<-data.table(metric=metric,scheme=if(dataset=='all_32_species')'five' else 'four_without_tarsier',n_species=length(tips),n_samples=sum(meta$host_species%in%tips),n_features=ncol(m),PERMANOVA_R2=fit$R2[1],PERMANOVA_P=fit$`Pr(>F)`[1],PCo1_PGLS_R2=pgls['R2'],PCo1_PGLS_P=pgls['P'])
  }
  message('Diet tests ',metric)
}
tests<-rbindlist(rows)
stopifnot(nrow(tests)==8L)
fwrite(tests,file.path(out,'Figure3b_diet_tests_5_4.csv'))
print(tests)
