# Figure 5 Supplement: direct accepted annotation hits in one representative MAG
# per SGB. No MAG density, all-member-MAG mean, or TPM calculation is used.
suppressPackageStartupMessages(library(data.table))

find_project_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
  file_dir <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg[1])) else NULL
  source_file <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
  starts <- c(getwd(), file_dir, if (!is.null(source_file)) dirname(source_file))
  for (start in starts) {
    if (is.na(start) || !nzchar(start)) next
    here <- normalizePath(start, mustWork=FALSE)
    repeat {
      if (file.exists(file.path(here, "data/meta/sgb_representatives.tsv")) &&
          file.exists(file.path(here,
            "data/statiscal/pooled_western_omnivore_vs_herbivores/sgb_all_tests.csv"))) return(here)
      parent <- dirname(here)
      if (parent == here) break
      here <- parent
    }
  }
  stop("Cannot find Plot-20261122; open that project in RStudio or run from its root.")
}
root <- find_project_root()
input_dir <- file.path(root, "data/figure5/inputs/supplement_sgb_traits")
out_dir <- file.path(root, "data/figure5/derived/supplement_sgb_traits")
dir.create(out_dir, recursive=TRUE, showWarnings=FALSE)

catalogue <- fread(file.path(input_dir, "trait_catalogue_744.tsv"))
stopifnot(nrow(catalogue)==744L,
          all(c("resource","endpoint","label","matrix_column") %chin% names(catalogue)),
          !anyDuplicated(catalogue$matrix_column),
          identical(catalogue$matrix_column,
                    paste(catalogue$resource,catalogue$endpoint,sep="::")))
rep <- fread(file.path(root,"data/meta/sgb_representatives.tsv"),
             select=c("sgb_id","representative_mag"))
stopifnot(nrow(rep)==2978L,!anyDuplicated(rep$sgb_id),
          !anyDuplicated(rep$representative_mag),!anyNA(rep$representative_mag))
setorder(rep,sgb_id)
groups <- fread(file.path(root,
  "data/statiscal/pooled_western_omnivore_vs_herbivores/sgb_all_tests.csv"))
stopifnot(nrow(groups)==2978L,!anyDuplicated(groups$feature_id),
          setequal(groups$feature_id,rep$sgb_id),
          !anyNA(groups$pooled_higher),!anyNA(groups$herbivores_higher),
          !any(groups$pooled_higher & groups$herbivores_higher))
membership <- groups[,.(sgb_id=feature_id,
  binary_limma_group=fcase(pooled_higher,"Animal-inclusive",
                           herbivores_higher,"Plant-dominated",
                           default="Unassigned"))]
stopifnot(membership[binary_limma_group=="Animal-inclusive",.N]==238L,
          membership[binary_limma_group=="Plant-dominated",.N]==512L)
fwrite(membership,file.path(out_dir,"sgb_group_membership_2978.tsv"),sep="\t")

# Match each raw database table to the single designated representative MAG.
only_representatives <- function(d) {
  stopifnot(all(c("sgb_id","mag_id","orf_count") %chin% names(d)),
            all(is.finite(d$orf_count)),all(d$orf_count>0))
  merge(d,rep[,.(sgb_id,mag_id=representative_mag)],
        by=c("sgb_id","mag_id"),all=FALSE,sort=FALSE)
}
fe <- only_representatives(fread(file.path(input_dir,
  "mag_x_fegenie_category_long.tsv")))[,
    .(sgb_id,resource="fegenie",endpoint=category,hit_count=orf_count)]

dr <- fread(file.path(input_dir,
  "mag_x_merops_metals_sulfur_feature_long.tsv.gz"),
  select=c("sgb_id","mag_id","source","feature_id","orf_count"))
metal <- only_representatives(dr[source=="metals",
  .(sgb_id,mag_id,feature_id,orf_count)])
dict <- fread(file.path(input_dir,"20_metals_feature_dictionary.tsv"))
stopifnot(nrow(dict)==147L,!anyDuplicated(dict$feature_id))
metal <- merge(metal,dict,by="feature_id",all.x=TRUE,sort=FALSE)
stopifnot(!anyNA(metal$system_module))
metal_feature <- metal[,.(sgb_id,resource="metals_feature",
                         endpoint=feature_id,hit_count=orf_count)]
metal_module <- metal[system_module!="Unresolved/broad metal feature",
  .(hit_count=sum(orf_count)),by=.(sgb_id,endpoint=system_module)]
metal_module[,resource:="metals_module"]

vf <- fread(file.path(input_dir,"gene_x_vfdb_setA.tsv.gz"),
            select=c("sgb_id","mag_id","orf_id","vf_id","vfc_id"))
vf <- merge(vf,rep[,.(sgb_id,mag_id=representative_mag)],
            by=c("sgb_id","mag_id"),all=FALSE,sort=FALSE)
stopifnot(!anyDuplicated(vf,by=c("sgb_id","mag_id","orf_id")),
          !anyNA(vf$vf_id),!anyNA(vf$vfc_id))
vf_all <- vf[,.(hit_count=.N),by=.(sgb_id,endpoint=vf_id)]
vf_all[,resource:="vfdb_vf_id_all"]
vf_category <- vf[,.(hit_count=.N),by=.(sgb_id,endpoint=vfc_id)]
vf_category[,resource:="vfdb_category"]
selected_vf_ids <- catalogue[resource=="vfdb_family",endpoint]
stopifnot(length(selected_vf_ids)==24L)
vf_family <- copy(vf_all[endpoint %chin% selected_vf_ids])
vf_family[,resource:="vfdb_family"]

db <- only_representatives(fread(file.path(input_dir,
  "mag_x_selected_cazy_long_nonzero.tsv.gz")))
db_family <- db[,.(sgb_id,resource="dbcan_family",
                  endpoint=family,hit_count=orf_count)]
db[,dbcan_class:=sub("[0-9].*$","",family)]
db_class <- db[,.(hit_count=sum(orf_count)),
               by=.(sgb_id,endpoint=dbcan_class)]
db_class[,resource:="dbcan_class"]

# This is the auditable MAG-level accepted-hit table. It records counts, never
# densities. A trait is present when its representative MAG has >=1 hit.
counts <- rbindlist(list(fe,metal_feature,metal_module,vf_category,
                         vf_family,vf_all,db_family,db_class),use.names=TRUE)
counts <- counts[,.(hit_count=sum(hit_count)),by=.(sgb_id,resource,endpoint)]
counts[,matrix_column:=paste(resource,endpoint,sep="::")]
stopifnot(all(counts$hit_count>0),
          !anyDuplicated(counts,by=c("sgb_id","matrix_column")),
          all(counts$matrix_column %chin% catalogue$matrix_column))
counts <- merge(counts,rep[,.(sgb_id,representative_mag_id=representative_mag)],
                by="sgb_id",all.x=TRUE,sort=FALSE)
setcolorder(counts,c("sgb_id","representative_mag_id","resource",
                     "endpoint","matrix_column","hit_count"))
fwrite(counts,file.path(out_dir,
  "representative_MAG_trait_hit_counts_nonzero.tsv.gz"),sep="\t")

binary <- dcast(counts[,.(sgb_id,matrix_column,present=1L)],
                sgb_id~matrix_column,value.var="present",fill=0L)
binary <- merge(rep[,.(sgb_id,representative_mag_id=representative_mag)],
                binary,by="sgb_id",all.x=TRUE,sort=FALSE)
setorder(binary,sgb_id)
missing_columns <- setdiff(catalogue$matrix_column,names(binary))
for (column in missing_columns) set(binary,j=column,value=0L)
setnafill(binary,type="const",fill=0L,
          cols=catalogue$matrix_column)
setcolorder(binary,c("sgb_id","representative_mag_id",
                     catalogue$matrix_column))
trait_columns <- catalogue$matrix_column
stopifnot(nrow(binary)==2978L,
          ncol(binary)==746L,
          all(vapply(binary[,..trait_columns],
                     function(z) all(z %in% 0:1),logical(1))))
fwrite(binary,file.path(out_dir,
  "sgb_representative_MAG_binary_2978x744.tsv.gz"),sep="\t")

ai <- match(membership[binary_limma_group=="Animal-inclusive",sgb_id],
            binary$sgb_id)
pi <- match(membership[binary_limma_group=="Plant-dominated",sgb_id],
            binary$sgb_id)
one_trait <- function(j) {
  z <- binary[[catalogue$matrix_column[j]]]
  a <- sum(z[ai]==1L)
  b <- sum(z[pi]==1L)
  p <- fisher.test(matrix(c(a,238L-a,b,512L-b),nrow=2L,byrow=TRUE),
                   alternative="two.sided")$p.value
  data.table(resource=catalogue$resource[j],trait=catalogue$endpoint[j],
             trait_label=catalogue$label[j],
             matrix_column=catalogue$matrix_column[j],
             animal_present=a,animal_absent=238L-a,
             plant_present=b,plant_absent=512L-b,
             animal_prevalence=a/238,plant_prevalence=b/512,
             prevalence_difference_pp=100*(a/238-b/512),fisher_p=p)
}
result <- rbindlist(lapply(seq_len(nrow(catalogue)),one_trait))
result[,bh_q_by_resource:=p.adjust(fisher_p,"BH"),by=resource]
result[,bh_q_all_744:=p.adjust(fisher_p,"BH")]
result[,significant_by_resource:=bh_q_by_resource<.05]
result[,significant_all_744:=bh_q_all_744<.05]
fwrite(result,file.path(out_dir,"sgb_binary_fisher_all_744.tsv"),sep="\t")
summary <- result[,.(traits=.N,
  significant_by_resource=sum(significant_by_resource),
  significant_all_744=sum(significant_all_744)),by=resource]
fwrite(summary,file.path(out_dir,"bh_scope_summary.tsv"),sep="\t")
cat("Representative-MAG direct-hit Fisher:",nrow(result),"traits,",
    sum(result$significant_all_744),"global-BH significant.\n")
