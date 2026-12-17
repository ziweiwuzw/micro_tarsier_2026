# Rebuild the species-level diet-test labels used in Figure 3b supplements.
# Source in R/RStudio; project paths can be overridden with options below.
suppressPackageStartupMessages({library(data.table);library(vegan)})
project <- getOption('figure3b.project_root',
  '.')
out <- getOption('figure3b.output_dir',file.path(project,'data/figure4/derived'))
meta <- fread(file.path(project,'data/meta/analysis_metadata.tsv'))
sp <- fread(file.path(project,'data/figure5/derived/species_diet_and_sample_counts.csv'))
stopifnot(nrow(sp)==32L,uniqueN(sp$host_species)==32L)
ids <- sp$host_species
schemes <- c(five='all_32_species',four_without_tarsier='without_tarsier_31_species')
rows <- list()
for(kind in c('SGB','KO')){
 path <- if(kind=='SGB')file.path(project,'data/meta/sample_x_sgb_tpm.tsv') else
   file.path(project,'data/figure5/inputs/sample_x_KO_potential.tsv.gz')
 tab <- fread(path)
 md <- meta[match(tab$sample_id,sample_id)]
 stopifnot(nrow(tab)==547L,identical(as.character(tab$sample_id),as.character(md$sample_id)),
           ncol(tab)==if(kind=='SGB')2979L else 7593L)
 m <- as.matrix(tab[, -'sample_id']);storage.mode(m)<-'double'
 z <- log1p(m);z <- z-rowMeans(z)
 species_clr <- t(vapply(ids,function(s)colMeans(z[md$host_species==s,,drop=FALSE]),numeric(ncol(m))))
 d_ait <- as.matrix(dist(species_clr))
 d_sample <- as.matrix(vegdist(m>0,method='jaccard',binary=TRUE))
 h <- matrix(0,length(ids),nrow(m))
 for(i in seq_along(ids))h[i,md$host_species==ids[i]] <- 1/sum(md$host_species==ids[i])
 d_jac <- h%*%d_sample%*%t(h);d_jac <- (d_jac+t(d_jac))/2;diag(d_jac)<-0
 for(distance in c('Aitchison','Jaccard')){
  dm <- if(distance=='Aitchison')d_ait else d_jac
  for(scheme in names(schemes)){
   keep <- if(scheme=='five')seq_along(ids) else which(ids!='Cephalopachus_bancanus')
   g <- factor(sp$diet_group[keep]);set.seed(20261212L)
   fit <- adonis2(as.dist(dm[keep,keep])~g,data=data.frame(g=g),permutations=9999L)
   rows[[length(rows)+1L]] <- data.table(metric=paste(kind,distance,sep='_'),scheme=scheme,
     n_species=length(keep),n_features=ncol(m),PERMANOVA_R2=fit$R2[1],
     PERMANOVA_P=fit$`Pr(>F)`[1])
  }
 }
}
stats <- rbindlist(rows)
# PCo1 PGLS tests use a separate species-level ordination for each distance.
p <- fread(file.path(project,'data/statiscal/PCoA_PGLS_SGB_KO/SGB_KO_Jaccard_Aitchison_PCoA_PGLS_results.csv'))
p <- p[axis_set=='PCo1' & diet_scheme=='five' &
       dataset %in% unname(schemes),.(metric=paste(matrix,distance,sep='_'),
       scheme=ifelse(dataset=='all_32_species','five','four_without_tarsier'),
       PCo1_PGLS_R2=R2,PCo1_PGLS_P=permutation_P)]
stopifnot(nrow(stats)==8L,nrow(p)==8L,!anyDuplicated(stats,by=c('metric','scheme')),
          !anyDuplicated(p,by=c('metric','scheme')))
ans <- merge(stats,p,by=c('metric','scheme'),sort=FALSE)
stopifnot(nrow(ans)==8L,all(is.finite(ans$PERMANOVA_R2)),all(is.finite(ans$PCo1_PGLS_R2)))
# Check the all-SGB Aitchison values against the previously accepted analysis.
a <- ans[metric=='SGB_Aitchison']
stopifnot(isTRUE(all.equal(a[scheme=='five',PERMANOVA_R2],0.211845350923489,tolerance=1e-10)),
          isTRUE(all.equal(a[scheme=='four_without_tarsier',PERMANOVA_R2],0.183152579527167,tolerance=1e-10)))
setorder(ans,metric,scheme)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
fwrite(ans,file.path(out,'Figure3b_diet_tests_5_4.csv'))
print(ans)
