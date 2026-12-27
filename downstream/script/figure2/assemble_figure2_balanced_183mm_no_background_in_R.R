# Alternate Figure 2: source this file directly in R.
# Main figure: a = composition (left), b = phylogeny/PD (right).
# Set option figure2_pd_as_panel_a=TRUE for the retained original layout:
# a = phylogeny/PD on the left; b = composition on the right.
local({
  # All sizes below refer to the FINAL exported figure, not an enlarged canvas.
  add_family_donut <- isTRUE(getOption("figure2_add_family_donut", FALSE))
  pd_as_panel_a <- isTRUE(getOption("figure2_pd_as_panel_a", FALSE))
  point_colour <- "#BDBDBD"  # Other primates: hollow grey points; preserve point sizes
  focal_point_colour <- "#E64B35"  # restore C. bancanus point outlines
  family_top_n <- 8L
  family_height_mm <- 30  # smaller Family donut above the full-height Genus block
  genus_top_n <- 15L  # genus categories shown in the family-donut alternate
  genus_family_gap_mm <- 3.5
  stacked_plot_height_fraction <- 6 / 7  # shorten the complete four-sample plot by one seventh
  # C: Modern scientific; Top8 families followed by Other families.
  family_colours <- c(
    "Lachnospiraceae" = "#80A1BE",
    "Bacteroidaceae" = "#77AEAE",
    "Sphaerochaetaceae" = "#9EBA9A",
    "Rikenellaceae" = "#D6A07B",
    "Tannerellaceae" = "#E6CB92",
    "Erysipelotrichaceae" = "#B0B8C8",
    "Acutalibacteraceae" = "#C79EB2",
    "Gastranaerophilaceae" = "#ACB6C6",
    "Other families" = "#DDDEE1")
  layout <- list(width_mm = 183, height_mm = 160, outer_mm = 1.5,
                 top_height_mm = 90.5,
                 a_width_mm = 114, column_gap_mm = 3,
                 lower_height_mm = 66, c_width_mm = 117, tag_band_mm = 3,
                 row_gap_mm = 0.5)
  genus_full_height_mm <- layout$top_height_mm - layout$tag_band_mm -
    family_height_mm - genus_family_gap_mm
  genus_height_mm <- genus_full_height_mm * stacked_plot_height_fraction
  fonts <- list(family = "Helvetica", panel = 8, species = 6.0, group = 5.1,
                axis_text = 5.2, axis_title = 6,
                genus_legend = 5.1, feature_title = 5.4, feature_axis = 5.2)
  source_paths <- vapply(sys.frames(), function(f) {
    if (is.null(f$ofile)) NA_character_ else as.character(f$ofile)
  }, character(1))
  source_paths <- source_paths[!is.na(source_paths)]
  source_dir <- if (length(source_paths)) dirname(normalizePath(tail(source_paths, 1))) else getwd()
  project <- Sys.getenv("FIGURE1_PROJECT_ROOT", normalizePath(file.path(source_dir, "../..")))
  scripts <- Sys.getenv("FIGURE2_BALANCED_SCRIPT_DIR", file.path(project, "script/figure2"))
  data_dir <- file.path(project, "data/figure2")
  output <- Sys.getenv("FIGURE2_BALANCED_OUTPUT_DIR", file.path(project, "Figure2"))
  dir.create(output, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(output, if (add_family_donut) {
    if (pd_as_panel_a) "Figure2_a_PD_previous" else "Figure2"
  } else "Figure2_genus_only")
  for (pkg in c("ggplot2", "ggh4x", "data.table", "grid", "ragg", "svglite", "jsonlite"))
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing package: ", pkg)

  # Build a in its original coordinate system, then scale all typography and
  # marks together to the final physical width. Geometry is remeasured first.
  a_scale <- layout$a_width_mm / (16.25 * 25.4)
  a_fonts <- lapply(list(species_text_pt = fonts$species, group_text_pt = fonts$group,
    axis_text_pt = fonts$axis_text, tree_axis_text_pt = fonts$axis_text,
    tree_axis_title_pt = fonts$axis_title, pd_axis_title_pt = fonts$axis_title,
    base_text_pt = fonts$axis_text), function(x) x/a_scale)
  a_fonts$silhouette_scale <- 1
  a_fonts$silhouette_scale_by_group <- c(Cercopithecinae=1, Colobinae=1, Hominidae=.9,
    Hylobatidae=1, Cebidae=1, Tarsiidae=.8, Indriidae=.9, Lemuridae=.9,
    Cheirogaleidae=1.2, Lorisidae=.8)
  scratch <- tempfile("figure2-a-"); dir.create(scratch)
  previous_options <- options(figure1_font_settings = list(font_family=fonts$family, a=a_fonts),
    figure1_a_layout = list(group_label_right=2.90, group_strip_left=3.05,
      group_strip_width=.30, tree_left=3.60, tree_right=6.20))
  old_out <- Sys.getenv("FIGURE1_PLOT_DIR", unset=NA_character_)
  Sys.setenv(FIGURE1_PLOT_DIR=scratch)
  tryCatch(source(file.path(scripts, "plot_figure1a_tree_faith_pd_in_R.R"), local=TRUE), finally={
    options(previous_options)
    if (is.na(old_out)) Sys.unsetenv("FIGURE1_PLOT_DIR") else Sys.setenv(FIGURE1_PLOT_DIR=old_out)
  })
  a <- readRDS(file.path(scratch, "Panel_a_background_plot.rds"))
  unlink(scratch, recursive=TRUE)
  stopifnot(inherits(a$layers[[1]]$geom, "GeomRect"))
  a$layers <- a$layers[-1] # remove only the broad group background
  for (i in seq_along(a$layers)) {
    for (field in c("size", "linewidth", "stroke")) {
      val <- a$layers[[i]]$aes_params[[field]]
      if (is.numeric(val)) a$layers[[i]]$aes_params[[field]] <- val*a_scale
    }
  }
  # Reserve physical space for the two axis titles.
  for (i in seq_along(a$layers)) {
    dat <- a$layers[[i]]$data
    if (is.data.frame(dat) && "y" %in% names(dat) && is.numeric(dat$y)) {
      dat$y[abs(dat$y + .72) < 1e-8] <- -1.30
      a$layers[[i]]$data <- dat
    }
  }
  a$coordinates$limits$y[1] <- -4.00
  a <- a + ggplot2::theme_void(base_family=fonts$family, base_size=fonts$axis_text) +
    ggplot2::theme(plot.margin=ggplot2::margin(1, 1, 1, 1, unit="mm"))

  b <- readRDS(file.path(project, "Figure2/Panel_b_genus25_plot.rds")) +
    ggplot2::theme(axis.text=ggplot2::element_text(size=fonts$axis_text),
      axis.title=ggplot2::element_text(size=fonts$axis_title),
      legend.text=ggplot2::element_text(size=fonts$genus_legend),
      legend.title=ggplot2::element_text(size=5.6, face="bold"),
      legend.key.size=grid::unit(1.9,"mm"), legend.key.height=grid::unit(1.9,"mm"),
      legend.spacing.x=grid::unit(.4,"mm"), legend.spacing.y=grid::unit(0,"mm"),
      legend.margin=ggplot2::margin(0,0,0,0),
      legend.box.spacing=grid::unit(.8,"mm"),
      plot.margin=ggplot2::margin(1, .5, 1, .5,unit="mm"))

  if (add_family_donut) {
    # Use Top15 in this alternate only; retain full-community percentages.
    displayed <- b$scales$get_scales("fill")$breaks
    keep_genera <- head(setdiff(displayed,"Other genera"),genus_top_n)
    genus_colours <- b$scales$get_scales("fill")$palette(length(displayed))
    b_data <- data.table::as.data.table(data.table::copy(b$data))
    b_data[,taxon:=as.character(taxon)]
    b_data[!taxon %in% keep_genera,taxon:="Other genera"]
    b_data <- b_data[,.(tpm=sum(tpm),percent=sum(percent)),by=.(sample_id,taxon)]
    b_order <- c(keep_genera,"Other genera")
    b_data[,taxon:=factor(taxon,levels=rev(b_order))]
    stopifnot(length(keep_genera)==15L,
      "Genus unclassified" %in% keep_genera,
      all(abs(b_data[,sum(percent),by=sample_id]$V1-100)<1e-8))
    b$data <- b_data
    b$scales$scales <- Filter(function(scale)!"fill" %in% scale$aesthetics,b$scales$scales)
    b <- b + ggplot2::scale_fill_manual(values=genus_colours[b_order],breaks=b_order,name="Genus",
      guide=ggplot2::guide_legend(ncol=1,override.aes=list(colour=NA)))
    data.table::fwrite(b_data,file.path(output,"Figure2b_top15_family_layout_values.tsv"),sep="\t")
    # Family proportions are computed per sample on the full TPM denominator,
    # then averaged with equal weight across the four C. bancanus samples.
    tpm <- data.table::fread(file.path(project,"data/meta/sample_x_sgb_tpm.tsv"))
    taxonomy <- data.table::fread(file=file.path(project,"data/statiscal/sgb_taxonomy_map.tsv"),
                                  select=c("sgb_id","family"))
    samples <- c("FBGK1J","FBGK2B","FBGK7J","FBGK8J")
    focal <- tpm[sample_id %in% samples]
    stopifnot(nrow(focal)==4L)
    long <- data.table::melt(focal,id.vars="sample_id",variable.name="sgb_id",value.name="TPM")
    long[, family:=sub("^f__","",taxonomy$family[match(sgb_id,taxonomy$sgb_id)])]
    long[is.na(family)|family=="",family:="Family unclassified"]
    family_sample <- long[,.(TPM=sum(TPM)),by=.(sample_id,family)]
    family_sample[,percent:=100*TPM/sum(TPM),by=sample_id]
    stopifnot(all(abs(family_sample[,sum(percent),by=sample_id]$V1-100)<1e-8))
    family_mean <- family_sample[,.(mean_percent=sum(percent)/length(samples)),by=family]
    data.table::setorder(family_mean,-mean_percent,family)
    keep <- head(family_mean$family,family_top_n)
    family_mean[, display_family:=ifelse(family %in% keep,family,"Other families")]
    family_plot_data <- family_mean[,.(mean_percent=sum(mean_percent)),by=display_family]
    family_order <- c(keep,"Other families")
    family_plot_data[,display_family:=factor(display_family,levels=family_order)]
    data.table::setorder(family_plot_data,display_family)
    stopifnot(abs(sum(family_plot_data$mean_percent)-100)<1e-8,
              all(family_order %in% names(family_colours)))
    family_legend_labels <- paste0(family_order,"  ",sprintf("%.1f%%",family_plot_data$mean_percent))
    family_plot <- ggplot2::ggplot(family_plot_data,
        ggplot2::aes(x=2,y=mean_percent,fill=display_family)) +
      ggplot2::geom_col(width=1,colour="white",linewidth=.18,position=ggplot2::position_stack(reverse=TRUE)) +
      ggplot2::coord_polar(theta="y",start=0,clip="off") +
      ggplot2::scale_x_continuous(limits=c(.5,2.55),expand=c(0,0)) +
      ggplot2::scale_y_continuous(limits=c(0,100),expand=c(0,0)) +
      ggplot2::scale_fill_manual(values=family_colours,breaks=family_order,
        labels=family_legend_labels,name="Family") +
      ggplot2::theme_void(base_family=fonts$family) +
      ggplot2::theme(legend.position="right",legend.title=ggplot2::element_text(size=5.3,face="bold"),
        legend.text=ggplot2::element_text(size=5),legend.key.size=grid::unit(1.9,"mm"),
        legend.spacing.y=grid::unit(0,"mm"),legend.margin=ggplot2::margin(0,0,0,0),
        legend.box.spacing=grid::unit(.5,"mm"),plot.margin=ggplot2::margin(0,0,0,0))
    family_plot_data[,colour:=unname(family_colours[as.character(display_family)])]
    family_table_dir <- Sys.getenv("FIGURE2_FAMILY_TABLE_DIR", data_dir)
    dir.create(family_table_dir, recursive=TRUE, showWarnings=FALSE)
    data.table::fwrite(family_sample,file.path(family_table_dir,"Figure2b_family_sample_proportions.tsv"),sep="\t")
    data.table::fwrite(family_plot_data,file.path(family_table_dir,"Figure2b_family_mean_donut_proportions.tsv"),sep="\t")
    # Standalone family figure for closer inspection.
    family_stem <- file.path(output,"Panel_b_family")
    grDevices::cairo_pdf(paste0(family_stem,".pdf"),width=90/25.4,height=50/25.4,
      family=fonts$family);print(family_plot);grDevices::dev.off()
    svglite::svglite(paste0(family_stem,".svg"),width=90/25.4,height=50/25.4,
      system_fonts=list(sans=fonts$family));print(family_plot);grDevices::dev.off()
    ragg::agg_png(paste0(family_stem,".png"),width=90,height=50,units="mm",res=600)
    print(family_plot);grDevices::dev.off()
  }

  source(file.path(scripts,"prepare_figure2_limma_examples.R"),local=TRUE)
  selection_output <- Sys.getenv("FIGURE2_SELECTION_TABLE_DIR",
    file.path(data_dir,"derived","main_panel_cd_limma"))
  examples <- prepare_figure2_limma_examples(project,selection_output)
  c_info <- examples$c_info
  d_info <- examples$d_info
  values <- examples$values
  stopifnot(nrow(c_info)==8L, nrow(d_info)==4L)
  # Select by limma rank, then display names alphabetically within each panel.
  # Facets fill left to right and then top to bottom.
  c_info <- c_info[base::order(tolower(c_info$plot_label), c_info[["Feature ID"]], method="radix")]
  d_info <- d_info[base::order(tolower(d_info$plot_label), d_info[["Feature ID"]], method="radix")]
  c_info[, `:=`(panel="c", panel_order=seq_len(.N))]
  d_info[, `:=`(panel="d", panel_order=seq_len(.N))]
  selected <- data.table::copy(examples$selected)
  selected[, panel_display_order := ifelse(feature_type == "sgb",
    match(`Feature ID`, c_info[["Feature ID"]]), match(`Feature ID`, d_info[["Feature ID"]]))]
  stopifnot(!anyNA(selected$panel_display_order))
  data.table::fwrite(selected,paste0(stem,"_selected_features.tsv"),sep="\t")
  meta <- readRDS(file.path(project,"data/statiscal/aligned_raw_matrices.rds"))$meta
  diet_key <- c(Folivore="Folivore",Frugivore="Frugivore",Omnivore="Omnivore",
    Insectivore="C. bancanus",`Other herbivores (Frug/Fol or Frug/Gum)`="Other herbivores")
  diet_cols <- c(`C. bancanus`="#E64B35",Folivore="#00A087",`Other herbivores`="#7E6148",
    Frugivore="#8491B4",Omnivore="#3C5488")
  make_features <- function(type, info) {
    ids <- info[["Feature ID"]]
    dat <- data.table::copy(values[feature_type==type & feature_id %in% ids])
    stopifnot(nrow(dat)==length(ids)*484L,
              max(abs(dat$ln_tpm_plus_1-log1p(dat$TPM)))<1e-9)
    # Full species/genus titles stay on one line in both rows.
    titles <- info$plot_label
    dat[, label:=factor(titles[match(feature_id,ids)],levels=titles)]
    dat[, display_group:=factor(display_group,levels=c("C. bancanus","Other primates"))]
    dat[, diet:=unname(diet_key[meta$diet[match(sample_id,meta$sample_id)]])]
    stopifnot(!anyNA(dat$diet),all(table(dat$feature_id)==484))
    ggplot2::ggplot(dat,ggplot2::aes(display_group,ln_tpm_plus_1,fill=display_group)) +
      ggplot2::geom_boxplot(width=.34,outlier.shape=NA,linewidth=.25,alpha=.23,
        colour="#3B4045",show.legend=FALSE) +
      ggplot2::geom_point(data=dat[display_group=="Other primates"],colour=point_colour,
        position=ggplot2::position_jitter(width=.13,height=0,seed=20261204),
        shape=1,size=.16,stroke=.04,alpha=1,show.legend=FALSE) +
      ggplot2::geom_point(data=dat[display_group=="C. bancanus"],
        position=ggplot2::position_jitter(width=.09,height=0,seed=20261205),
        shape=21,fill="white",colour=focal_point_colour,stroke=.3,size=.75,show.legend=FALSE) +
      ggh4x::facet_wrap2(~label,ncol=if(type=="sgb") 4L else 2L,
        scales="free_y",axes="all",remove_labels="none",
        strip=ggh4x::strip_themed(clip="off",
          text_x=ggh4x::elem_list_text(face=if(type=="sgb") rep("italic",length(ids))
            else ifelse(grepl("^[A-Z][a-z]+$",titles),"italic","plain")))) +
      ggplot2::scale_fill_manual(values=c(`C. bancanus`="#E64B35",`Other primates`="#B9BFC5")) +
      ggplot2::scale_x_discrete(labels=expression(italic("C. bancanus"),"Other primates"),drop=FALSE) +
      ggplot2::scale_y_continuous(n.breaks=3,labels=scales::label_number(),
        expand=ggplot2::expansion(mult=c(.02,.12))) +
      ggplot2::labs(x=NULL,y="ln(TPM + 1)") +
      ggplot2::theme_classic(base_family=fonts$family,base_size=fonts$feature_axis) +
      ggplot2::theme(strip.background=ggplot2::element_blank(),
        strip.text=ggplot2::element_text(size=fonts$feature_title,lineheight=.95,
          margin=ggplot2::margin(0,0,.6,0,unit="mm")),
        axis.text.x=ggplot2::element_text(size=fonts$feature_axis,angle=30,hjust=1,vjust=1),
        axis.text.y=ggplot2::element_text(size=fonts$feature_axis),
        axis.title.y=ggplot2::element_text(size=5.6,margin=ggplot2::margin(r=1,unit="mm")),
        axis.ticks=ggplot2::element_line(linewidth=.22),axis.line=ggplot2::element_line(linewidth=.22),
        axis.ticks.length=grid::unit(.6,"mm"), panel.spacing.x=grid::unit(1.3,"mm"),
        plot.margin=ggplot2::margin(.5,.5,.5,.5,unit="mm"),legend.position="none")
  }
  c <- make_features("sgb",c_info); d <- make_features("genus",d_info)
  ga <- ggplot2::ggplotGrob(a); gb <- ggplot2::ggplotGrob(b)
  gc <- ggplot2::ggplotGrob(c); gd <- ggplot2::ggplotGrob(d)

  # Equalize y-axis columns between all twelve facets before measuring/export.
  axis_columns <- function(g) unique(g$layout$l[grepl("^axis-l",g$layout$name)])
  ac <- axis_columns(gc); ad <- axis_columns(gd)
  units <- c(lapply(ac,function(i)gc$widths[i]),lapply(ad,function(i)gd$widths[i]))
  shared_axis_width <- do.call(grid::unit.pmax,units)
  for (i in ac) gc$widths[i] <- shared_axis_width
  for (i in ad) gd$widths[i] <- shared_axis_width
  mm_to_pt <- 72/25.4
  lower_y <- layout$outer_mm
  top_y <- lower_y + layout$lower_height_mm + layout$row_gap_mm
  content_width <- layout$width_mm - 2*layout$outer_mm
  stopifnot(top_y + layout$top_height_mm <= layout$height_mm-layout$outer_mm+1e-6)
  b_width_mm <- content_width-layout$a_width_mm-layout$column_gap_mm
  a_x_mm <- if (pd_as_panel_a) layout$outer_mm else
    layout$outer_mm+b_width_mm+layout$column_gap_mm
  b_x_mm <- if (pd_as_panel_a)
    layout$outer_mm+layout$a_width_mm+layout$column_gap_mm else layout$outer_mm
  rects <- list(
    a=c(a_x_mm, top_y, layout$a_width_mm,
        layout$top_height_mm-layout$tag_band_mm),
    b=c(b_x_mm, top_y, b_width_mm,
        layout$top_height_mm-layout$tag_band_mm),
    c=c(layout$outer_mm, lower_y, layout$c_width_mm,
        layout$lower_height_mm-layout$tag_band_mm),
    d=c(layout$outer_mm+layout$c_width_mm+layout$column_gap_mm, lower_y,
        content_width-layout$c_width_mm-layout$column_gap_mm,
        layout$lower_height_mm-layout$tag_band_mm))
  grobs <- list(a=ga,b=gb,c=gc,d=gd)
  if (add_family_donut) {
    old_b <- rects$b
    family_height <- family_height_mm
    genus_bottom_space_mm <- old_b[4]-family_height-genus_height_mm-genus_family_gap_mm
    stopifnot(family_height>=25, genus_bottom_space_mm>=0,
              abs(genus_bottom_space_mm - genus_full_height_mm / 7) < 1e-8)
    # Keep the stacked plot's upper edge below the donut; shorten from the bottom.
    rects$b <- c(old_b[1],old_b[2]+genus_bottom_space_mm,old_b[3],genus_height_mm)
    rects$family <- c(old_b[1],old_b[2]+genus_bottom_space_mm+genus_height_mm+genus_family_gap_mm,old_b[3],family_height)
    grobs$family <- ggplot2::ggplotGrob(family_plot)
  }
  resolve_units <- function(u,total,axis) {
    vals <- if(axis=="x")grid::convertWidth(u,"mm",valueOnly=TRUE) else grid::convertHeight(u,"mm",valueOnly=TRUE)
    types <- vapply(seq_along(u),function(i)grid::unitType(u[i]),character(1)); n <- types=="null"
    if(any(n)) {
      weights <- vapply(which(n),function(i)as.numeric(u[i]),numeric(1))
      vals[n] <- (total-sum(vals[!n]))*weights/sum(weights)
    }
    if(any(vals < -1e-5))stop("Figure content exceeds allocated panel size")
    vals
  }
  draw <- function(measure=FALSE) {
    grid::grid.newpage(); boxes <- list()
    for (id in names(rects)) {
      r <- rects[[id]];g <- grobs[[id]]
      grid::pushViewport(grid::viewport(x=grid::unit(r[1],"mm"),y=grid::unit(r[2],"mm"),
        width=grid::unit(r[3],"mm"),height=grid::unit(r[4],"mm"),just=c("left","bottom")))
      grid::grid.draw(g)
      if(measure && id %in% c("c","d")) {
        w <- resolve_units(g$widths,r[3],"x");h <- resolve_units(g$heights,r[4],"y")
        x <- c(0,cumsum(w));y <- c(0,cumsum(h));cells <- g$layout[grepl("^panel-[0-9]",g$layout$name),]
        cells <- cells[order(cells$t,cells$l),]
        for(i in seq_len(nrow(cells))) {
          z <- cells[i,]; ncol <- if(id=="c") 4L else 2L
          boxes[[paste0(id,i)]] <- list(id=paste0(id,i),
            bbox_pt=c(r[1]+x[z$l],r[2]+r[4]-y[z$b+1],r[1]+x[z$r+1],r[2]+r[4]-y[z$t])*mm_to_pt,
            grid_id=paste0("taxa-",id),row_start=as.integer((i-1L)%/%ncol),
            row_stop=as.integer((i-1L)%/%ncol+1L),
            col_start=as.integer((i-1L)%%ncol),col_stop=as.integer((i-1L)%%ncol+1L))
        }
      }
      grid::popViewport()
      # Keep the composition tag above the complete Family/Genus block.
      tag_top <- if (id == "b" && add_family_donut)
        rects$family[2]+rects$family[4] else r[2]+r[4]
      panel_tag <- if (pd_as_panel_a) c(a="a", b="b", c="c", d="d")
        else c(a="b", b="a", c="c", d="d")
      if (id != "family") grid::grid.text(panel_tag[[id]],x=grid::unit(r[1],"mm"),
        y=grid::unit(tag_top+3.0,"mm"),
        just=c("left","top"),gp=grid::gpar(fontfamily=fonts$family,fontsize=fonts$panel,fontface="bold"))
    }
    boxes
  }
  probe <- tempfile(fileext=".pdf")
  grDevices::pdf(probe,width=layout$width_mm/25.4,height=layout$height_mm/25.4,
    family=fonts$family,useDingbats=FALSE)
  boxes <- draw(TRUE); grDevices::dev.off();unlink(probe)
  stopifnot(length(boxes)==12L)
  manifest <- list(schema_version=1L,backend="r-grid",
    figure=list(width_pt=layout$width_mm*mm_to_pt,height_pt=layout$height_mm*mm_to_pt),
    panels=unname(boxes),
    row_groups=list(paste0("c",1:4),paste0("c",5:8),paste0("d",1:2),paste0("d",3:4)),
    column_groups=list(c("c1","c5"),c("c2","c6"),c("c3","c7"),c("c4","c8"),
                       c("d1","d3"),c("d2","d4")))
  jsonlite::write_json(manifest,paste0(stem,"_alignment_layout.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA)
  audit <- system2(Sys.which("python3"),c(shQuote(file.path(scripts,"audit_panel_alignment.py")),
    shQuote(paste0(stem,"_alignment_layout.json")),"--json-out",shQuote(paste0(stem,"_alignment_report.json")),"--strict"),
    stdout=TRUE,stderr=TRUE)
  if(!is.null(attr(audit,"status")) && attr(audit,"status")!=0)stop(paste(audit,collapse="\n"))
  message(paste(audit,collapse="\n"))
  grDevices::pdf(paste0(stem,".pdf"),width=layout$width_mm/25.4,height=layout$height_mm/25.4,
    family=fonts$family,useDingbats=FALSE);draw();grDevices::dev.off()
  svglite::svglite(paste0(stem,".svg"),width=layout$width_mm/25.4,height=layout$height_mm/25.4,
    system_fonts=list(sans=fonts$family));draw();grDevices::dev.off()
  ragg::agg_png(paste0(stem,".png"),width=layout$width_mm,height=layout$height_mm,units="mm",res=600)
  draw();grDevices::dev.off()
  message("Saved balanced no-background figure at ",stem)
})
