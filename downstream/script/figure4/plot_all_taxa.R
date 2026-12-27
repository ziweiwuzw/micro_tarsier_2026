#!/usr/bin/env Rscript
# Figure 4c,d supplement: all taxa enriched over both other diet groups.
# The source is the 484-sample limma run; abundance is ln(TPM + 1).
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggh4x)
  library(ggtext)
  library(grid)
  library(jsonlite)
})

project <- Sys.getenv('FIGURE4_PROJECT_ROOT',
  normalizePath(Sys.getenv("TARSIER_ROOT", ".")))
analysis <- file.path(project, 'data/figure4')
input_dir <- file.path(project, 'data/meta')
limma <- file.path(project,
  'data/statiscal/three_group_limma')
out <- Sys.getenv('FIGURE4_CD_OUT', file.path(project, 'Figure4'))
qa <- Sys.getenv('FIGURE4_CD_QA', file.path(analysis, 'all_taxa'))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
dir.create(qa, recursive=TRUE, showWarnings=FALSE)

group_levels <- c('Western', 'Omnivores', 'Herbivores')
group_labels <- c(Western='Western tarsier', Omnivores='Omnivores',
                  Herbivores='Herbivores')
group_colours <- c(Western='#E64B35', Omnivores='#3C5488',
                   Herbivores='#79B58B')
diet_levels <- c('Focal','Folivore','Other herbivores','Frugivores','Omnivores')
diet_labels <- c(Focal='<i>C. bancanus</i>', Folivore='Fol',
                 'Other herbivores'='Other', Frugivores='Fru', Omnivores='Omni')
point_colours <- c(Focal='#E64B35', Folivore='#79B58B',
                   'Other herbivores'='#79B58B', Frugivores='#79B58B',
                   Omnivores='#3C5488')
axis_labels <- setNames(sprintf("<span style='color:%s'>%s</span>",
                                point_colours[diet_levels],diet_labels[diet_levels]),
                        diet_levels)
width_mm <- 260
full_height_mm <- 285
page_size <- 30L
pdf_only <- identical(Sys.getenv('FIGURE4_CD_PDF_ONLY'),'1')

meta <- fread(file.path(input_dir, 'analysis_metadata.tsv'))
stopifnot(nrow(meta)==484L, uniqueN(meta$sample_id)==484L,
          uniqueN(meta$host_species)==32L,
          sum(meta$host_species=='Cephalopachus_bancanus')==4L)
meta[, plot_group := fcase(
  host_species=='Cephalopachus_bancanus', 'Focal',
  diet=='Folivore', 'Folivore',
  diet=='Other herbivores (Frug/Fol or Frug/Gum)', 'Other herbivores',
  diet=='Frugivore', 'Frugivores',
  diet=='Omnivore', 'Omnivores', default=NA_character_)]
stopifnot(!anyNA(meta$plot_group))

sgb_all <- fread(file.path(limma, 'sgb_all_2978_group_assignments.csv'))
genus_all <- fread(file.path(limma, 'genus/genus_all_708_group_assignments.csv'))
stopifnot(nrow(sgb_all)==2978L, nrow(genus_all)==708L,
          !anyDuplicated(sgb_all$sgb_id), !anyDuplicated(genus_all$genus_id))
sgb_sig <- sgb_all[significant_group %in% group_levels]
genus_sig <- genus_all[significant_group %in% group_levels]
stopifnot(nrow(sgb_sig)==186L, nrow(genus_sig)==93L,
          identical(as.integer(table(factor(sgb_sig$significant_group,
                              levels=group_levels))), c(154L,30L,2L)),
          identical(as.integer(table(factor(genus_sig$significant_group,
                              levels=group_levels))), c(79L,11L,3L)))

# Validate the two Bonferroni-adjusted comparisons defining each group.
valid_sig <- function(z) {
  q <- .05
  w <- z$significant_group=='Western'
  o <- z$significant_group=='Omnivores'
  h <- z$significant_group=='Herbivores'
  all(z$Focal_vs_Herbivores_q_bonferroni[w]<q &
      z$Focal_vs_Omnivores_q_bonferroni[w]<q &
      z$Focal_vs_Herbivores_ln_difference[w]>0 &
      z$Focal_vs_Omnivores_ln_difference[w]>0) &&
  all(z$Focal_vs_Omnivores_q_bonferroni[o]<q &
      z$Omnivores_vs_Herbivores_q_bonferroni[o]<q &
      z$Focal_vs_Omnivores_ln_difference[o]<0 &
      z$Omnivores_vs_Herbivores_ln_difference[o]>0) &&
  all(z$Focal_vs_Herbivores_q_bonferroni[h]<q &
      z$Omnivores_vs_Herbivores_q_bonferroni[h]<q &
      z$Focal_vs_Herbivores_ln_difference[h]<0 &
      z$Omnivores_vs_Herbivores_ln_difference[h]<0)
}
stopifnot(valid_sig(sgb_sig), valid_sig(genus_sig))

sgb_sig[, species_name := trimws(sub('^s__','',species))]
sgb_sig[, genus_name := trimws(sub('^g__','',genus))]
sgb_sig[, display_name := fifelse(nzchar(species_name),species_name,
                            fifelse(nzchar(genus_name),paste0(genus_name,' sp.'),
                                    'Unclassified SGB'))]
genus_sig[, display_name := trimws(sub('^g__','',genus))]
stopifnot(all(nzchar(sgb_sig$display_name)),all(nzchar(genus_sig$display_name)))

make_index <- function(z, kind) {
  id <- if (kind=='genus') z$genus_id else z$sgb_id
  ans <- data.table(feature_id=id, display_name=z$display_name,
                    significant_group=z$significant_group,
                    species_assigned=if (kind=='genus') NA else nzchar(z$species_name))
  ans[, group_order := match(significant_group,group_levels)]
  ans[, sort_name := tolower(display_name)]
  setorder(ans,group_order,sort_name,feature_id)
  ans[, c('group_order','sort_name') := NULL]
  ans[, `:=`(page=(.I-1L)%/%page_size+1L,
            cell=(.I-1L)%%page_size+1L)]
  ans
}
sgb_index <- make_index(sgb_sig,'sgb')
genus_index <- make_index(genus_sig,'genus')
named_index <- copy(sgb_index[species_assigned==TRUE,
  .(feature_id,display_name,significant_group,species_assigned)])
named_index[, `:=`(page=(.I-1L)%/%page_size+1L,
                  cell=(.I-1L)%%page_size+1L)]
stopifnot(nrow(named_index)==57L)

for (spec in list(list(kind='all_SGBs',z=sgb_index),
                  list(kind='all_genera',z=genus_index),
                  list(kind='species_assigned_SGBs',z=named_index))) {
  fwrite(spec$z,file.path(qa,paste0(spec$kind,'_index.tsv')),sep='\t')
}

sgb <- fread(file.path(input_dir,'sample_x_sgb_tpm.tsv'))
stopifnot(nrow(sgb)==484L, ncol(sgb)==2979L,
          identical(as.character(sgb$sample_id),as.character(meta$sample_id)),
          all(sgb_index$feature_id %in% names(sgb)))
sgb_values <- melt(sgb[,c('sample_id',sgb_index$feature_id),with=FALSE],
                   id.vars='sample_id', variable.name='feature_id',value.name='TPM')
rm(sgb)
aligned <- readRDS(file.path(project,
  'data/statiscal/aligned_raw_matrices.rds'))
stopifnot(nrow(aligned$genus)==484L,
          setequal(aligned$meta$sample_id,meta$sample_id),
          all(genus_index$feature_id %in% colnames(aligned$genus)))
genus_matrix <- aligned$genus[match(meta$sample_id,aligned$meta$sample_id),
                              genus_index$feature_id,drop=FALSE]
genus_values <- as.data.table(genus_matrix)
genus_values[, sample_id := meta$sample_id]
genus_values <- melt(genus_values,id.vars='sample_id',
                     variable.name='feature_id',value.name='TPM')
rm(aligned,genus_matrix)
prepare_values <- function(z,index) {
  stopifnot(nrow(z)==nrow(index)*484L,
            all(is.finite(z$TPM)),all(z$TPM>=0))
  z <- merge(z,meta[,.(sample_id,host_species,plot_group)],
             by='sample_id',sort=FALSE)
  z[, `:=`(log_TPM_plus_1=log1p(TPM),
          plot_group=factor(plot_group,levels=diet_levels))]
  stopifnot(nrow(z)==nrow(index)*484L,!anyNA(z$plot_group))
  z
}
sgb_values <- prepare_values(sgb_values,sgb_index)
genus_values <- prepare_values(genus_values,genus_index)

html_escape <- function(x) {
  x <- gsub('&','&amp;',x,fixed=TRUE)
  x <- gsub('<','&lt;',x,fixed=TRUE)
  gsub('>','&gt;',x,fixed=TRUE)
}

# The gtable records the final facet plot-area rectangles on a device at export size.
audit_facets <- function(p,stem,expected_panels,page_height_mm) {
  probe <- tempfile(fileext='.pdf')
  grDevices::pdf(probe,width=width_mm/25.4,height=page_height_mm/25.4,
                 useDingbats=FALSE)
  on.exit({grDevices::dev.off();unlink(probe)},add=TRUE)
  gt <- p
  grid.newpage(); grid.draw(gt); grid.force()
  panels <- gt$layout[grepl('^panel-[0-9]+$',gt$layout$name),,
                      drop=FALSE]
  panels <- panels[order(panels$t,panels$l),,drop=FALSE]
  if (nrow(panels)!=expected_panels) {
    stop('Facet geometry: expected ',expected_panels,' panels, found ',
         nrow(panels),'; names: ',
         paste(gt$layout$name[grepl('panel',gt$layout$name)],collapse=', '))
  }
  # ggplot facet tracks are null units; resolve their share of the device.
  widths <- convertWidth(gt$widths,'pt',valueOnly=TRUE)
  heights <- convertHeight(gt$heights,'pt',valueOnly=TRUE)
  wt <- unitType(gt$widths)=='null'
  ht <- unitType(gt$heights)=='null'
  if (any(wt)) widths[wt] <-
    (width_mm/25.4*72-sum(widths[!wt]))*
    as.numeric(gt$widths[wt])/sum(as.numeric(gt$widths[wt]))
  if (any(ht)) heights[ht] <-
    (page_height_mm/25.4*72-sum(heights[!ht]))*
    as.numeric(gt$heights[ht])/sum(as.numeric(gt$heights[ht]))
  stopifnot(all(is.finite(widths)),all(is.finite(heights)))
  xe <- c(0,cumsum(widths)); ye <- c(0,cumsum(heights))
  total_h <- sum(heights)
  boxes <- lapply(seq_len(nrow(panels)),function(i) {
    v <- panels[i,]
    list(id=paste0('facet-',i),
         bbox_pt=unname(c(xe[v$l],total_h-ye[v$b+1L],
                         xe[v$r+1L],total_h-ye[v$t])),
         grid_id='facet-grid',row_start=as.integer(v$t-1L),
         row_stop=as.integer(v$b),col_start=as.integer(v$l-1L),
         col_stop=as.integer(v$r))
  })
  exemptions <- lapply(seq_along(boxes),function(i)
    list(panels=list(boxes[[i]]$id),checks=list('panel-label'),
         reason='Facet strip names the taxon; no alphabetic panel tags are used.'))
  manifest <- list(schema_version=1L,backend='r-ggplot2',
    figure=list(width_pt=width_mm/25.4*72,height_pt=page_height_mm/25.4*72),
    panels=boxes,exemptions=exemptions)
  path <- file.path(qa,paste0(stem,'.alignment-layout.json'))
  write_json(manifest,path,auto_unbox=TRUE,pretty=TRUE,digits=NA)
  grDevices::dev.off(); unlink(probe); on.exit(NULL,add=FALSE)
  args <- c(file.path(Sys.getenv("TARSIER_ROOT", "."), "script/audit_panel_alignment.py"),
            path,'--json-out',file.path(qa,paste0(stem,'.alignment.json')),
            '--strict')
  status <- system2(Sys.which('python3'),args)
  stopifnot(status==0L)
}

# Resolve the page height from the gtable's fixed tracks so that every facet
# plot area has the same physical height as on a full six-row page.
panel_tracks <- function(gt) {
  probe <- tempfile(fileext='.pdf')
  grDevices::pdf(probe,width=width_mm/25.4,height=full_height_mm/25.4,
                 useDingbats=FALSE)
  on.exit({grDevices::dev.off();unlink(probe)},add=TRUE)
  grid.newpage(); grid.draw(gt); grid.force()
  heights <- convertHeight(gt$heights,'pt',valueOnly=TRUE)
  is_null <- unitType(gt$heights)=='null'
  panels <- gt$layout[grepl('^panel-[0-9]+$',gt$layout$name),,
                      drop=FALSE]
  track <- seq.int(panels$t[1],panels$b[1])
  list(fixed_total=sum(heights[!is_null]),
       null_total=sum(as.numeric(gt$heights[is_null])),
       panel_fixed=sum(heights[track[!is_null[track]]]),
       panel_null=sum(as.numeric(gt$heights[track[is_null[track]]])))
}

panel_height_at <- function(tracks,page_height_mm) {
  tracks$panel_fixed +
    (page_height_mm/25.4*72-tracks$fixed_total)*
    tracks$panel_null/tracks$null_total
}

height_for_panel <- function(tracks,target_panel_pt) {
  pt <- tracks$fixed_total +
    (target_panel_pt-tracks$panel_fixed)*
    tracks$null_total/tracks$panel_null
  pt/72*25.4
}

make_page <- function(values,index,kind,page_number,n_pages) {
  ix <- index[page==page_number]
  ids <- ix$feature_id
  z <- copy(values[feature_id %in% ids])
  z[, feature := factor(feature_id,levels=ids)]
  stopifnot(nrow(z)==length(ids)*484L,
            identical(as.character(ix$feature_id),ids))
  stopifnot(max(z$log_TPM_plus_1)<100)
  facet_cols <- 5L
  facet_rows <- as.integer(ceiling(length(ids)/facet_cols))
  ink <- unname(group_colours[ix$significant_group])
  strip_labels <- vapply(seq_len(nrow(ix)),function(i) {
    name <- gsub(' ','&nbsp;',html_escape(ix$display_name[i]),fixed=TRUE)
    taxon <- if (kind=='all_genera' || isTRUE(ix$species_assigned[i])) {
      paste0('<i>',name,'</i>')
    } else if (ix$display_name[i]=='Unclassified SGB') {
      name
    } else {
      paste0('<i>',name,'</i>')
    }
    if (kind!='all_genera') {
      paste0('<span style="color:',ink[i],'">',taxon,'</span><br>',
             '<span style="color:#777777;font-style:normal">',
             ix$feature_id[i],'</span>')
    } else {
      paste0('<span style="color:',ink[i],'">',taxon,'</span>')
    }
  },character(1))
  labels <- setNames(strip_labels,ids)
  p <- ggplot(z,aes(plot_group,log_TPM_plus_1)) +
    geom_boxplot(aes(fill=plot_group),width=.56,outlier.shape=NA,
                 linewidth=.22,alpha=.24,colour='#363636') +
    geom_point(data=function(x) x[x$host_species!='Cephalopachus_bancanus',],
               aes(fill=plot_group,colour=plot_group),
               position=position_jitter(width=.13,height=0,seed=220702),
               shape=21,stroke=.05,size=.42,alpha=.42,show.legend=FALSE) +
    geom_point(data=function(x) x[x$host_species=='Cephalopachus_bancanus',],
               position=position_jitter(width=.11,height=0,seed=220702),
               shape=21,fill='white',colour=point_colours[['Focal']],
               stroke=.30,size=.84,show.legend=FALSE) +
    scale_fill_manual(values=point_colours,guide='none') +
    scale_colour_manual(values=point_colours,guide='none') +
    scale_x_discrete(labels=axis_labels,expand=expansion(add=.45)) +
    scale_y_continuous(labels=function(x) sprintf('%4.1f',x),
                       expand=expansion(mult=c(.02,.10))) +
    ggh4x::facet_wrap2(~feature,ncol=facet_cols,nrow=facet_rows,
      scales='free_y',
      axes='y',remove_labels='none',labeller=as_labeller(labels)) +
    labs(x=NULL,y='ln(TPM + 1)') +
    theme_classic(base_size=6.5,base_family='Helvetica') +
    theme(strip.background=element_blank(),
          strip.text.x=ggtext::element_markdown(size=6.2,lineheight=1.10,
                               margin=margin(0,0,2.3,0,'mm')),
          axis.text.x=ggtext::element_markdown(size=6.0,angle=25,
                             hjust=1,vjust=1,colour='#333333'),
          axis.text.y=element_text(size=5.3,colour='#333333',
                                   family='Courier'),
          axis.title.y=element_text(size=7),
          axis.line=element_line(linewidth=.22,colour='#333333'),
          axis.ticks=element_line(linewidth=.18,colour='#333333'),
          panel.spacing.x=unit(2.3,'mm'),
          panel.spacing.y=unit(4.0,'mm'),
          plot.margin=margin(5,6,17,8,'mm'))
  gt <- ggplotGrob(p)
  # facet_wrap2 uses only three columns when fewer than five facets exist.
  # Reserve the two empty columns at the right to retain full-page panel width.
  if (length(ids)<facet_cols) {
    panel_cells <- gt$layout[grepl('^panel-[0-9]+$',gt$layout$name),,
                             drop=FALSE]
    insertion <- max(panel_cells$r)
    for (j in seq_len(facet_cols-length(ids))) {
      # The full-page gap also contains the repeated y-axis track.
      gt <- gtable::gtable_add_cols(gt,unit(7.5613,'mm'),pos=insertion)
      insertion <- insertion+1L
      gt <- gtable::gtable_add_cols(gt,unit(1,'null'),pos=insertion)
      insertion <- insertion+1L
    }
  }
  bottom <- gt$layout[grepl('^panel-[0-9]+$',gt$layout$name),,
                      drop=FALSE]
  bottom <- bottom[bottom$t==max(bottom$t),,drop=FALSE]
  herbivore_brace <- grobTree(
    xsplineGrob(
      x=unit(c(.205,.214,.245,.43,.48,.5,.52,.57,.755,.786,.795),'npc'),
      y=unit(c(-4.6,-5.0,-5.4,-5.4,-5.9,-7.3,
               -5.9,-5.4,-5.4,-5.0,-4.6),'mm'),
      shape=.5,open=TRUE,gp=gpar(col='#777777',lwd=.65)),
    textGrob('Herbivores',x=.5,y=unit(-9.2,'mm'),
             gp=gpar(col=group_colours[['Herbivores']],fontsize=5.3,
                     fontfamily='Helvetica')))
  for (j in seq_len(nrow(bottom))) {
    loc <- bottom[j,]
    gt <- gtable::gtable_add_grob(gt,herbivore_brace,
      t=loc$t,b=loc$b,l=loc$l,r=loc$r,z=Inf,clip='off',
      name=paste0('herbivore_brace_',j))
  }
  gt
}

render_collection <- function(values,index,kind) {
  n_pages <- max(index$page)
  stem <- paste0('Figure4cdsupplement_',kind)
  pdf_path <- file.path(out,paste0(stem,'.pdf'))
  full_plot <- make_page(values,index,kind,1L,n_pages)
  target_panel_pt <- panel_height_at(panel_tracks(full_plot),full_height_mm)
  page_pdfs <- character(n_pages)
  on.exit(unlink(page_pdfs[nzchar(page_pdfs)]),add=TRUE)
  for (pg in seq_len(n_pages)) {
    page_plot <- if (pg==1L) full_plot else
      make_page(values,index,kind,pg,n_pages)
    page_stem <- sprintf('%s_p%02d',stem,pg)
    page_height_mm <- if (pg==1L) full_height_mm else
      height_for_panel(panel_tracks(page_plot),target_panel_pt)
    stopifnot(is.finite(page_height_mm),page_height_mm>30,
              page_height_mm<=full_height_mm+0.01)
    audit_facets(page_plot,page_stem,nrow(index[page==pg]),page_height_mm)
    page_pdfs[pg] <- tempfile(pattern=paste0(page_stem,'_'),fileext='.pdf')
    grDevices::pdf(page_pdfs[pg],width=width_mm/25.4,
                   height=page_height_mm/25.4,onefile=FALSE,
                   family='Helvetica',useDingbats=FALSE)
    grid.draw(page_plot)
    grDevices::dev.off()
    if (!pdf_only) {
      svglite::svglite(file.path(qa,paste0(page_stem,'.svg')),
                       width=width_mm/25.4,height=page_height_mm/25.4)
      grid.newpage(); grid.draw(page_plot)
      grDevices::dev.off()
      ragg::agg_png(file.path(qa,paste0(page_stem,'.png')),
                    width=width_mm/25.4,height=page_height_mm/25.4,
                    units='in',res=300)
      grid.newpage(); grid.draw(page_plot)
      grDevices::dev.off()
    }
    message(stem,' page ',pg,'/',n_pages,' (',
            round(page_height_mm,2),' mm high)')
  }
  merge_code <- paste(
    'import fitz,sys',
    'out=fitz.open()',
    'for path in sys.argv[2:]:',
    '    with fitz.open(path) as page_pdf: out.insert_pdf(page_pdf)',
    'out.save(sys.argv[1],garbage=4,deflate=True)',sep='\n')
  merge_script <- tempfile(fileext='.py')
  writeLines(merge_code,merge_script)
  on.exit(unlink(merge_script),add=TRUE)
  status <- system2(Sys.which('python3'),
                    shQuote(c(merge_script,pdf_path,page_pdfs)))
  stopifnot(status==0L)
  stopifnot(file.info(pdf_path)$size>0)
}

render_collection(sgb_values,sgb_index,'all_SGBs')
render_collection(genus_values,genus_index,'all_genera')
render_collection(sgb_values,named_index,'species_assigned_SGBs')
cat('Complete: 186 SGBs (7 pages), 93 genera (4 pages),',
    '57 species-assigned SGBs (2 pages).\n')
