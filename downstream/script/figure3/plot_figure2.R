## Figure 3: six-panel Fisher KO carriage for the 176-SGB selection.
## All tests and BH adjustments are read from the published source tables.
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(svglite)
})

## Edit these parameters for typography, colors, spacing and output size.
figure2_style <- list(
  font = "sans", pdf_font = "Helvetica",
  red = "#E64B35", slate = "#507A83", neutral = "#929A9E", ink = "#24292D",
  width_in = 12.8, height_in = 13.88,
  left_crop_in = 0.88, right_pad_in = 0.08,
  b_panel_height_in = 4.58, b_panel_top_in = 13.73,
  lower_shift_in = 0.30,
  top_crop_in = 0.10, bottom_crop_in = 0.18,
  a_ko_label_mm = 3.55, a_header_mm = 5.0,
  a_axis_y_pt = 13.3, a_axis_x_pt = 13.3, a_axis_title_pt = 12.5,
  b_category_mm = 4.56, b_count_mm = 3.35,
  b_percent_mm = 3.82,
  b_tick_mm = 3.25, b_heading_mm = 3.00, b_count_heading_mm = 2.8,
  detail_ko_pt = 11.4, detail_axis_x_pt = 11.5,
  detail_heading_mm = 3.80, detail_point_mm = 2.8,
  legend_text_mm = 3.80, panel_letter_pt = 14.4,
  detail_pair_offset = 0.24, detail_c_pair_offset = 0.16,
  a_label_padding_lines = 0.17,
  a_point_mm = 0.8, a_nonsignificant_point_mm = 0.62,
  a_highlight_point_mm = 3.5, a_highlight_stroke_mm = 1.05,
  a_base_pt = 13.5, b_base_pt = 13.2, detail_base_pt = 14.0,
  b_axis_title_mm = 4.3, b_axis_title_x = 1.2, b_axis_title_y = -0.55,
  detail_axis_title_pt = 13.5,
  legend_marker_mm = 3.80,
  top_left_width = 0.48, lower_left_width = 0.49,
  a_plot_x = 0.14, a_plot_y_in = 1.07,
  a_plot_width = 0.72, a_plot_height_in = 4.20
)
## Locate the project for Rscript, source(), or RStudio's Run/Run All.
## The last mode has no --file argument or source() frame, so use the open editor
## path and then the working directory as fallbacks. No machine-specific path.
find_figure2_root <- function(path) {
  if (!length(path) || is.na(path) || !nzchar(path)) return(NULL)
  if (!file.exists(path) && grepl("~+~", path, fixed=TRUE))
    path <- gsub("~+~", " ", path, fixed=TRUE)
  dir <- normalizePath(path, mustWork=FALSE)
  if (!dir.exists(dir)) dir <- dirname(dir)
  repeat {
    if (file.exists(file.path(dir,"script/figure3/plot_figure2.R")) &&
        dir.exists(file.path(dir,"data/figure3/derived"))) return(dir)
    parent <- dirname(dir)
    if (identical(parent,dir)) return(NULL)
    dir <- parent
  }
}
script_args <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
source_frames <- unlist(lapply(sys.frames(), function(x) x$ofile), use.names=FALSE)
editor_paths <- character()
if (requireNamespace("rstudioapi",quietly=TRUE) && rstudioapi::isAvailable()) {
  editor_paths <- c(
    tryCatch(rstudioapi::getSourceEditorContext()$path,error=function(e) character()),
    tryCatch(rstudioapi::getActiveDocumentContext()$path,error=function(e) character()))
}
candidates <- c(rev(source_frames),editor_paths,script_args,getwd())
root <- NULL
for (candidate in candidates) {
  root <- find_figure2_root(candidate)
  if (!is.null(root)) break
}
if (is.null(root))
  stop("Cannot locate the Figure 3 project. Open this script in RStudio and click Source, or set the working directory to the project root.")
out <- file.path(root, "Figure3")
derived_dir <- file.path(root, "data/figure3/derived")
stopifnot(dir.exists(file.path(root, "data/figure3/inputs")), dir.exists(derived_dir))
dir.create(out, recursive=TRUE, showWarnings=FALSE)
input_files <- c(`Tarsier-enriched SGBs` = file.path(derived_dir, "Q1_176_all_KO_Fisher_BH.tsv"))
stopifnot(all(file.exists(input_files)))

red <- figure2_style$red
slate <- figure2_style$slate
neutral <- figure2_style$neutral
ink <- figure2_style$ink
comp_levels <- names(input_files)
font <- figure2_style$font

tested <- do.call(rbind, lapply(seq_along(input_files), function(i) {
  z <- read.delim(input_files[[i]], check.names = FALSE, stringsAsFactors = FALSE)
  stopifnot(nrow(z) == 7592L, !anyDuplicated(z$KO))
  z$comparison <- comp_levels[i]
  z
}))
tested$comparison <- factor(tested$comparison, levels = comp_levels)
tested$selected <- 100 * tested$focal_prevalence
tested$other <- 100 * tested$remaining_prevalence
tested$sig_focal <- tested$BH_FDR < 0.05 & tested$selected > tested$other
tested$sig_other <- tested$BH_FDR < 0.05 & tested$selected < tested$other
tested$status <- factor(ifelse(tested$sig_focal,"Tarsier-higher",
                        ifelse(tested$sig_other,"Remaining-higher","Not significant")),
                        levels=c("Tarsier-higher","Remaining-higher","Not significant"))
stopifnot(sum(tested$sig_focal) == 1226L,
          sum(tested$sig_other) == 137L,
          all(tested$focal_total == 176L),
          all(tested$remaining_total == 2802L))

## One comparison is displayed. Keep the full 7,592-KO statistical table.
ko_labels <- c(
  K02217="Ferritin (K02217)",
  K01183="Chitinase (K01183)",
  K10202="NgcG (K10202)",
  K00259="Alanine dehydrogenase (K00259)",
  K01186="Sialidase (K01186)",
  K01179="Endoglucanase (K01179)"
)
highlights <- tested[tested$KO %in% names(ko_labels), ]
stopifnot(nrow(highlights)==length(ko_labels))
highlights$label <- unname(ko_labels[highlights$KO])
label_nudge_x <- c(K02217=13,K01183=25,K10202=22,
                   K00259=22,K01186=23,K01179=27)
label_nudge_y <- c(K02217=3,K01183=3,K10202=-3,
                   K00259=4,K01186=3,K01179=3)
write.csv(highlights[,c("KO","selected","other","BH_FDR","status","label")],
          file.path(derived_dir,"Figure3a_highlighted_KOs.csv"),row.names=FALSE)

p_a <- ggplot(tested,aes(other,selected)) +
  geom_abline(slope=1,intercept=0,linetype="dashed",colour="#C5CBCD",linewidth=0.32) +
  geom_point(data=subset(tested,status=="Not significant"),
             colour=neutral,size=figure2_style$a_nonsignificant_point_mm,alpha=0.18) +
  geom_point(data=subset(tested,status=="Remaining-higher"),
             colour=slate,size=figure2_style$a_point_mm,alpha=0.63) +
  geom_point(data=subset(tested,status=="Tarsier-higher"),
             colour=red,size=figure2_style$a_point_mm,alpha=0.68) +
  geom_point(data=highlights,shape=21,aes(fill=status),colour="white",
             size=figure2_style$a_highlight_point_mm,
             stroke=figure2_style$a_highlight_stroke_mm,show.legend=FALSE) +
  ggrepel::geom_text_repel(data=highlights,aes(label=label),
             family=font,size=figure2_style$a_ko_label_mm,colour=ink,
             nudge_x=unname(label_nudge_x[highlights$KO]),
             nudge_y=unname(label_nudge_y[highlights$KO]),
             direction="y",hjust=0,force=2,
             box.padding=0.30,point.padding=0.22,
             segment.colour="#68747A",segment.size=0.30,segment.alpha=0.75,
             min.segment.length=0,max.overlaps=Inf,seed=3,show.legend=FALSE) +
  scale_fill_manual(values=c("Tarsier-higher"=red,"Remaining-higher"=slate,
                             "Not significant"=neutral),guide="none") +
  scale_colour_manual(values=c("Tarsier-higher"=red,"Remaining-higher"=slate,
                               "Not significant"=neutral),guide="none") +
  scale_x_continuous(limits=c(0,100),breaks=seq(0,100,25),expand=expansion(mult=0)) +
  scale_y_continuous(limits=c(0,100),breaks=seq(0,100,25),expand=expansion(mult=0)) +
  coord_fixed(ratio=1,clip="off") +
  labs(tag="a",x="Other SGBs carrying KO (%)",
       y="Tarsier-enriched SGBs carrying KO (%)") +
  theme_classic(base_size=figure2_style$a_base_pt,base_family=font) +
  theme(axis.text.y=element_text(size=figure2_style$a_axis_y_pt,colour=ink),
        axis.text.x=element_text(size=figure2_style$a_axis_x_pt,colour=ink),
        axis.title=element_text(size=figure2_style$a_axis_title_pt),
        legend.position="none",plot.tag=element_text(size=figure2_style$panel_letter_pt,face="bold"),
        plot.margin=margin(10,8,10,12))

## Panel b: among all tested, category-annotated KOs, show the number and
## percentage that are significantly more prevalent in the 176 SGBs.
## Category labels are descriptive; no category-level enrichment test is implied.
suppressPackageStartupMessages(library(data.table))
input_dir <- file.path(root,"data/figure3/inputs")
pathway_map <- readRDS(file.path(input_dir,"kegg_pathway_mapping_20261019.rds"))
term_counts <- unique(fread(file=file.path(input_dir,
  "kegg_pathway_level2_current.tsv"))[,.(annotation_id,Level2)])
## A single KEGG pathway hierarchy prevents module-only labels (for example
## "Glycan metabolism") from duplicating pathway Level 2 categories.
links <- unique(as.data.table(pathway_map$links)[
  ,.(KO=ko_id,annotation_id=category_id)])
class_links <- unique(merge(links,term_counts,by="annotation_id",sort=FALSE)[
  KO %in% tested$KO,.(KO,category=Level2)])
class_links <- merge(class_links,
  as.data.table(tested[,c("KO","selected","other","BH_FDR","sig_focal")]),
  by="KO",sort=FALSE)
class_all <- class_links[,.(tested_KOs=uniqueN(KO),
  enriched_KOs=uniqueN(KO[sig_focal]),
  selected_median=if (any(sig_focal)) median(selected[sig_focal]) else NA_real_,
  other_median=if (any(sig_focal)) median(other[sig_focal]) else NA_real_,
  median_diff_pp=if (any(sig_focal)) median((selected-other)[sig_focal]) else NA_real_,
  diff_q1_pp=if (any(sig_focal)) unname(quantile((selected-other)[sig_focal],0.25)) else NA_real_,
  diff_q3_pp=if (any(sig_focal)) unname(quantile((selected-other)[sig_focal],0.75)) else NA_real_),
  by=category]
class_all[,enriched_pct:=100*enriched_KOs/tested_KOs]
setorder(class_all,-enriched_KOs,category)
write.csv(as.data.frame(class_all),file.path(derived_dir,
  "Figure3b_all_category_source.csv"),row.names=FALSE)
class_display <- class_all[!category %in% c("Global and overview maps","Gene set")]
class_summary <- head(class_display,10L)
stopifnot(nrow(class_summary)==10L,!anyDuplicated(class_summary$category),
          !"Glycan metabolism" %in% class_summary$category,
          all(diff(class_summary$enriched_KOs)<=0),
          all(class_summary$tested_KOs>=class_summary$enriched_KOs))
## Select the ten categories by enriched-KO count, then display those ten
## by their median within-KO carriage difference.
setorder(class_summary,-median_diff_pp,-enriched_KOs,category)
stopifnot(all(diff(class_summary$median_diff_pp)<=0))
class_summary[,plot_rank:=seq_len(.N)]
write.csv(as.data.frame(class_summary),file.path(derived_dir,
  "Figure3b_category_source.csv"),row.names=FALSE)
write.csv(as.data.frame(class_summary),file.path(out,
  "Figure3b_category_source.csv"),row.names=FALSE)
write.csv(as.data.frame(class_links[category %in% class_summary$category]),
  file.path(derived_dir,"Figure3b_KO_category_links.csv"),row.names=FALSE)
class_summary[,y:=rev(seq_len(.N))+1]
class_summary[,selected_label:=sprintf("%.1f%%",selected_median)]
class_summary[,other_label:=sprintf("%.1f%%",other_median)]
class_summary[,diff_label:=sprintf("%+.1f",median_diff_pp)]
bar_origin <- 62
bar_scale <- 0.20
diff_origin <- 88
diff_scale <- 1.10
class_summary[,focal_bar_end:=bar_origin+bar_scale*selected_median]
class_summary[,other_bar_end:=bar_origin+bar_scale*other_median]
class_summary[,diff_x:=diff_origin+diff_scale*median_diff_pp]
class_summary[,diff_q1_x:=diff_origin+diff_scale*diff_q1_pp]
class_summary[,diff_q3_x:=diff_origin+diff_scale*diff_q3_pp]
stopifnot(all(class_summary$diff_q1_pp>=0),
          all(class_summary$diff_q3_x<115))
bar_ticks <- data.frame(value=c(0,50,100))
bar_ticks$x <- bar_origin+bar_scale*bar_ticks$value
diff_ticks <- data.frame(value=c(0,10,20))
diff_ticks$x <- diff_origin+diff_scale*diff_ticks$value
p_b <- ggplot(class_summary,aes(y=y)) +
  geom_text(aes(x=0,label=category),hjust=0,size=figure2_style$b_category_mm,
            colour=ink,family=font) +
  geom_segment(aes(x=bar_origin,xend=focal_bar_end,y=y+0.16,yend=y+0.16),
               linewidth=2.0,lineend="butt",colour=red) +
  geom_segment(aes(x=bar_origin,xend=other_bar_end,y=y-0.16,yend=y-0.16),
               linewidth=2.0,lineend="butt",colour=slate) +
  geom_text(aes(x=focal_bar_end+1.0,y=y+0.16,label=selected_label),
            hjust=0,size=figure2_style$b_percent_mm,colour=ink,family=font) +
  geom_text(aes(x=other_bar_end+1.0,y=y-0.16,label=other_label),
            hjust=0,size=figure2_style$b_percent_mm,colour=ink,family=font) +
  geom_segment(aes(x=diff_q1_x,xend=diff_q3_x,yend=y),
               linewidth=0.8,colour="#829199") +
  geom_point(aes(x=diff_x),size=2.4,shape=21,fill=red,
             colour="white",stroke=0.45) +
  geom_text(aes(x=diff_x,y=y+0.28,label=diff_label),
            size=figure2_style$b_percent_mm,colour=ink,family=font) +
  annotate("text",x=70,y=12.1,label="Median KO carriage (%)",size=figure2_style$b_heading_mm,
           fontface="bold",colour=ink,family=font) +
  annotate("text",x=107,y=12.1,label="Median carriage difference (pp)",
           size=figure2_style$b_heading_mm,
           fontface="bold",colour=ink,family=font) +
  geom_segment(data=bar_ticks,aes(x=x,xend=x,y=1.00,yend=1.15),
               inherit.aes=FALSE,linewidth=0.3,colour=ink) +
  geom_text(data=bar_ticks,aes(x=x,y=0.67,label=value),inherit.aes=FALSE,
            size=figure2_style$b_tick_mm,colour=ink,family=font) +
  geom_segment(data=diff_ticks,aes(x=x,xend=x,y=1.00,yend=1.15),
               inherit.aes=FALSE,linewidth=0.3,colour=ink) +
  geom_text(data=diff_ticks,aes(x=x,y=0.67,label=value),inherit.aes=FALSE,
            size=figure2_style$b_tick_mm,colour=ink,family=font) +
  annotate("segment",x=bar_origin,xend=bar_origin+bar_scale*100,
           y=1.15,yend=1.15,linewidth=0.32,colour=ink) +
  annotate("segment",x=diff_origin,xend=diff_origin+diff_scale*25,
           y=1.15,yend=1.15,linewidth=0.32,colour=ink) +
  scale_x_continuous(limits=c(-2,124),expand=expansion(mult=0)) +
  scale_y_continuous(limits=c(0.25,12.75),expand=expansion(mult=0)) +
  labs(tag="b",x=NULL,y=NULL) +
  theme_void(base_size=figure2_style$b_base_pt,base_family=font) +
  theme(plot.tag=element_text(size=figure2_style$panel_letter_pt,face="bold"),
        plot.margin=margin(5,12,5,5))

## Direct KO annotations and measured results from the displayed comparison.
KO_groups <- list(
  c=data.frame(KO=c("K01183","K01207","K02804","K10200","K10201","K10202","K01443","K02564"),
    name=c("Chitinase","β-N-acetylhexosaminidase","GlcNAc PTS transporter",
           "GlcNAc-binding protein NgcE","GlcNAc permease NgcF","GlcNAc permease NgcG",
           "GlcNAc-6P deacetylase","Glucosamine-6P deaminase"),
    group=c(rep("Chitin breakdown",2),rep("GlcNAc transport",4),
            rep("Amino sugar metabolism",2))),
  d=data.frame(KO=c("K01262","K01745","K01712","K01468","K00259","K01425",
                    "K01667","K23121","K10670","K10796"),
    name=c("Xaa-Pro aminopeptidase","Histidine ammonia-lyase",
           "Urocanate hydratase","Imidazolonepropionase","Alanine dehydrogenase",
           "Glutaminase","Tryptophanase","Hydroxyproline dehydratase",
           "Glycine/sarcosine/betaine reductase subunit A","D-proline reductase PrdE"),
    group=c("Peptide breakdown",rep("Histidine catabolism",3),
            rep("Other amino acid catabolism",6))),
  e=data.frame(KO=c("K02217","K03594","K04047","K02013","K03711",
                    "K25282","K16091"),
    name=c("Ferritin","Bacterioferritin","Dps",
           "Iron-complex transport ATPase","Ferric uptake regulator",
           "Iron-siderophore-binding protein","Fe(III)-dicitrate transport protein"),
    group=c(rep("Iron storage",3),rep("Iron uptake and regulation",4))),
  f=data.frame(KO=c("K01186","K17624","K01227","K01197","K19050",
                    "K00702","K01224","K01179"),
    name=c("Sialidase","Endo-α-N-acetylgalactosaminidase","N-glycan endo-GlcNAcase",
           "Hyaluronoglucosaminidase","Heparin lyase",
           "Cellobiose phosphorylase","Arabinogalactan endo-1,4-β-galactosidase",
           "Endoglucanase"),
    group=c(rep("Glycoconjugate degradation",3),
            rep("Glycosaminoglycan degradation",2),
            rep("Plant polysaccharide utilization",3)))
)
all_ko <- unlist(lapply(KO_groups, `[[`, "KO"),use.names=FALSE)
stopifnot(length(all_ko)==33L, !anyDuplicated(all_ko), all(all_ko %in% tested$KO))
detail_catalog <- do.call(rbind,lapply(names(KO_groups),function(letter)
  data.frame(panel=letter,KO_groups[[letter]],stringsAsFactors=FALSE)))
detail <- merge(detail_catalog,
                tested[,c("KO","comparison","selected","other","BH_FDR")],
                by="KO",sort=FALSE)
stopifnot(nrow(detail)==length(all_ko), all(is.finite(detail$selected)),
          all(is.finite(detail$other)),all(is.finite(detail$BH_FDR)))
detail$comparison <- factor(detail$comparison,levels=comp_levels)
detail$adjusted_significant <- detail$BH_FDR < 0.05
detail$label <- paste0(detail$name," (",detail$KO,")")
write.csv(detail,file.path(derived_dir,"Figure3c-f_complete_Fisher_values.csv"),row.names=FALSE)

## This plot displays only the 176-SGB comparison.

make_detail <- function(letter) {
  cata <- KO_groups[[letter]]
  z <- detail[detail$panel==letter, ]
  z <- z[order(match(z$KO,cata$KO),match(z$comparison,comp_levels)), ]
  ## A heading row separates each functional step.
  group_starts <- which(!duplicated(cata$group))
  row_names <- character(); row_types <- character(); row_KO <- character()
  for(i in seq_len(nrow(cata))) {
    if(i %in% group_starts) {
      row_names <- c(row_names,"")
      row_types <- c(row_types,"header"); row_KO <- c(row_KO,NA_character_)
    }
    row_names <- c(row_names,paste0(cata$name[i]," (",cata$KO[i],")"))
    row_types <- c(row_types,"KO"); row_KO <- c(row_KO,cata$KO[i])
  }
  n_rows <- length(row_names)
  y_positions <- rev(seq_len(n_rows))
  ## Each row uses the same physical pitch in c–f. Shorter panels gain
  ## symmetric empty rows rather than stretching the KO-to-KO intervals.
  target_rows <- if (letter %in% c("c","d")) 13L else 11L
  stopifnot(n_rows <= target_rows)
  empty_rows_each_side <- (target_rows-n_rows)/2
  z$base_y <- y_positions[match(z$KO,row_KO)]
  z$y <- z$base_y
  z$delta_pp <- z$selected-z$other
  z$delta_label <- gsub("-","−",sprintf("%+.1f",z$delta_pp),fixed=TRUE)
  stopifnot(all(z$adjusted_significant))
  z$line_type <- "Adjusted P < 0.05"
  sig <- z
  headers <- data.frame(y=y_positions[row_types=="header"],
                        label=unique(cata$group))
  ggplot(z,aes(y=y)) +
    geom_text(data=headers,aes(x=0,y=y,label=label),inherit.aes=FALSE,
              nudge_x=-1.2,hjust=1,fontface="bold",family=font,
              size=figure2_style$detail_heading_mm,colour=ink) +
    geom_segment(aes(x=other,xend=selected,yend=y,linetype=line_type),
                 linewidth=0.46,colour="#77848A") +
    geom_point(data=sig,aes(x=other,shape=comparison),colour=slate,fill=slate,
               size=figure2_style$detail_point_mm,stroke=0.7) +
    geom_point(data=sig,aes(x=selected,shape=comparison),colour=red,fill=red,
               size=figure2_style$detail_point_mm,stroke=0.7) +
    geom_text(aes(x=120,label=delta_label),hjust=1,
              size=figure2_style$detail_ko_pt/ggplot2::.pt,
              family=font,colour=ink) +
    annotate("text",x=120,y=max(y_positions)+0.34,label="Δ pp",hjust=1,
             size=figure2_style$detail_heading_mm,fontface="bold",
             family=font,colour=ink) +
    scale_shape_manual(values=setNames(21,comp_levels),guide="none") +
    scale_linetype_manual(values=c("Adjusted P < 0.05"="solid"),guide="none") +
    scale_x_continuous(breaks=c(0,25,50,75,100),
                       expand=expansion(mult=0)) +
    scale_y_continuous(breaks=rev(y_positions),labels=rev(row_names),
                       limits=c(min(y_positions)-0.6-empty_rows_each_side,
                                max(y_positions)+0.6+empty_rows_each_side),
                       expand=expansion(mult=0)) +
    coord_cartesian(xlim=c(0,100),clip="off") +
    labs(tag=letter,x=NULL,y=NULL) +
    theme_classic(base_size=figure2_style$detail_base_pt,base_family=font) +
    theme(
          plot.tag=element_text(size=figure2_style$panel_letter_pt,face="bold"),
          axis.text.y=element_text(size=figure2_style$detail_ko_pt,colour=ink,hjust=1,
                                   margin=margin(r=7),lineheight=1.0),
          axis.text.x=element_text(size=figure2_style$detail_axis_x_pt,colour=ink),
          axis.line.y=element_blank(),axis.ticks.y=element_blank(),
          plot.margin=margin(6,40,5,9))
}

p_c <- make_detail("c")
p_d <- make_detail("d")
p_e <- make_detail("e")
p_f <- make_detail("f")
p_c <- p_c + theme(plot.tag.position=c(0.21,1))
p_e <- p_e + theme(plot.tag.position=c(0.19,1))

p_e <- p_e + labs(x="SGBs carrying KO (%)") +
  theme(axis.title.x=element_text(size=figure2_style$detail_axis_title_pt,margin=margin(t=5)))
p_f <- p_f + labs(x="SGBs carrying KO (%)") +
  theme(axis.title.x=element_text(size=figure2_style$detail_axis_title_pt,margin=margin(t=5)))
detail_aligned <- cowplot::align_plots(p_c,p_d,p_e,p_f,align="h",axis="lr")
names(detail_aligned) <- c("c","d","e","f")
## Use one gtable width vector, including the shared label column, so the
## 0–100 data regions have exactly the same physical width in each slot.
shared_widths <- Reduce(grid::unit.pmax,lapply(detail_aligned,`[[`,"widths"))
detail_aligned <- lapply(detail_aligned,function(g) {g$widths <- shared_widths; g})

p_a_legend <- ggplot() +
  annotate("point",x=7,y=0.5,shape=16,
           size=figure2_style$legend_marker_mm,colour=red) +
  annotate("text",x=12,y=0.5,label="Tarsier-higher",hjust=0,
           size=figure2_style$legend_text_mm,colour=ink) +
  annotate("point",x=54,y=0.5,shape=16,
           size=figure2_style$legend_marker_mm,colour=slate) +
  annotate("text",x=59,y=0.5,label="Other-higher",hjust=0,
           size=figure2_style$legend_text_mm,colour=ink) +
  coord_cartesian(xlim=c(0,100),ylim=c(0,1),clip="off") +
  theme_void(base_family=font) + theme(plot.margin=margin(0,0,0,0))
p_group_legend <- ggplot() +
  annotate("point",x=7,y=0.5,shape=16,
           size=figure2_style$legend_marker_mm,colour=red) +
  annotate("text",x=12,y=0.5,label="Tarsier-enriched SGBs",hjust=0,
           size=figure2_style$legend_text_mm,colour=ink) +
  annotate("point",x=54,y=0.5,shape=16,
           size=figure2_style$legend_marker_mm,colour=slate) +
  annotate("text",x=59,y=0.5,label="Other SGBs",hjust=0,
           size=figure2_style$legend_text_mm,colour=ink) +
  coord_cartesian(xlim=c(0,100),ylim=c(0,1),clip="off") +
  theme_void(base_family=font) + theme(plot.margin=margin(0,0,0,0))
save_plot <- function(plot,name,width,height) {
  draw <- function() {
    if (inherits(plot,"gtable")) grid::grid.draw(plot) else print(plot)
  }
  grDevices::cairo_pdf(file.path(out,paste0(name,".pdf")),width=width,height=height,
                       family=figure2_style$pdf_font)
  draw(); grDevices::dev.off()
  svglite::svglite(file.path(out,paste0(name,".svg")),width=width,height=height)
  draw(); grDevices::dev.off()
  ggplot2::ggsave(file.path(out,paste0(name,".png")),plot,
                  width=width,height=height,dpi=600,bg="white",device=ragg::agg_png)
}

## Panel a preserves equal physical lengths for the 0–100 x and y axes.
## The lower slots follow their KO row counts.
fig_width <- figure2_style$width_in
fig_height <- figure2_style$height_in
slot <- function(inches) inches / fig_height
p_a_plot_only <- cowplot::ggdraw() +
  cowplot::draw_plot(p_a + theme(plot.tag=element_blank()),
                     x=figure2_style$a_plot_x,
                     y=figure2_style$a_plot_y_in/6.0,
                     width=figure2_style$a_plot_width,
                     height=figure2_style$a_plot_height_in/6.0)
p_a_with_legend <- p_a_plot_only +
  cowplot::draw_plot(p_a_legend,x=0,y=0.05/6.0,width=1,height=0.42/6.0)
p_a_export <- p_a_with_legend +
  cowplot::draw_label("a",x=0.170,y=0.955,hjust=0,vjust=1,
                      size=figure2_style$panel_letter_pt,fontface="bold",
                      fontfamily=font,colour=ink)
p_b_export <- p_b + theme(plot.tag.position=c(0.025,0.95))
figure_full <- cowplot::ggdraw() +
  cowplot::draw_plot(p_a_plot_only,x=0,y=slot(7.88),
                     width=figure2_style$top_left_width,height=slot(6.0)) +
  cowplot::draw_plot(p_b + theme(plot.tag=element_blank()),
                     x=figure2_style$top_left_width,
                     y=slot(figure2_style$b_panel_top_in-figure2_style$b_panel_height_in),
                     width=1-figure2_style$top_left_width,
                     height=slot(figure2_style$b_panel_height_in)) +
  cowplot::draw_plot(detail_aligned$c,x=0,y=slot(4.18+figure2_style$lower_shift_in),
                     width=0.50,height=slot(4.00)) +
  cowplot::draw_plot(detail_aligned$d,x=0.50,y=slot(4.18+figure2_style$lower_shift_in),
                     width=0.50,height=slot(4.00)) +
  cowplot::draw_plot(detail_aligned$e,x=0,y=slot(0.95),
                     width=0.50,height=slot(3.53)) +
  cowplot::draw_plot(detail_aligned$f,x=0.50,y=slot(0.95),
                     width=0.50,height=slot(3.53)) +
  cowplot::draw_plot(p_a_legend,x=0.10,y=slot(8.49),
                     width=0.35,height=slot(0.30)) +
  cowplot::draw_plot(p_group_legend,x=0.52,y=slot(8.49),
                     width=0.46,height=slot(0.30)) +
  cowplot::draw_label("a",x=0.083,y=0.972,hjust=0,vjust=1,
                      size=figure2_style$panel_letter_pt,fontface="bold",fontfamily=font,colour=ink) +
  cowplot::draw_label("b",x=figure2_style$top_left_width+0.010,y=0.972,hjust=0,vjust=1,
                      size=figure2_style$panel_letter_pt,fontface="bold",fontfamily=font,colour=ink)
## Crop the unused left and bottom whitespace without rescaling panel marks.
final_width <- fig_width - figure2_style$left_crop_in + figure2_style$right_pad_in
final_height <- fig_height - figure2_style$lower_shift_in -
  figure2_style$top_crop_in - figure2_style$bottom_crop_in
figure <- cowplot::ggdraw() +
  cowplot::draw_plot(figure_full,
                     x=-figure2_style$left_crop_in/final_width,
                     y=-(figure2_style$lower_shift_in +
                         figure2_style$bottom_crop_in)/final_height,
                     width=fig_width/final_width,height=fig_height/final_height)
save_plot(figure,"Figure3_Fisher_six_panel",final_width,final_height)
for(letter in c("a","b","c","d","e","f")) {
  dims <- switch(letter,a=c(6.1,6.0),b=c(5.8,figure2_style$b_panel_height_in),c=c(6.4,4.00),
                 d=c(6.4,4.00),e=c(6.4,3.53),f=c(6.4,3.53))
  panel_plot <- if(letter=="a") p_a_export else if(letter=="b") p_b_export
                else detail_aligned[[letter]]
  save_plot(panel_plot,paste0("Figure3",letter,"_Fisher_panel"),dims[1],dims[2])
}
## Topics displaced from the main figure are retained as a descriptive supplement.
supp_groups <- list(
  a=data.frame(KO=c("K13542","K01599","K03394","K05936","K02224","K19221","K02233"),
    name=c("CobA–HemD","Uroporphyrinogen decarboxylase",
           "CobI/CbiL methyltransferase","CobM methyltransferase",
           "Cobyrinate diamide synthase","Cob(I)alamin adenosyltransferase",
           "Cobalamin synthase CobS")),
  b=data.frame(KO=c("K19081","K19082","K19083","K19084","K01546",
                    "K07646","K02000","K00384","K03781","K04564"),
    name=c("BceS sensor kinase","BceR response regulator",
           "BceA transporter ATPase","BceB transporter permease",
           "KdpA potassium transporter","KdpD sensor kinase",
           "ProV osmoprotectant transporter","Thioredoxin reductase",
           "Catalase","Fe/Mn superoxide dismutase"))
)
supp_catalog <- do.call(rbind,lapply(names(supp_groups),function(letter)
  data.frame(panel=letter,supp_groups[[letter]])))
supp_detail <- merge(supp_catalog,
  tested[,c("KO","selected","other","BH_FDR")],by="KO",sort=FALSE)
stopifnot(nrow(supp_detail)==17L,!anyDuplicated(supp_detail$KO))
write.csv(supp_detail,file.path(derived_dir,
  "Figure3_supplementary_complete_Fisher_values.csv"),row.names=FALSE)
make_supp <- function(letter) {
  cat <- supp_groups[[letter]]
  z <- supp_detail[supp_detail$panel==letter,]
  z <- z[match(cat$KO,z$KO),]
  z$y <- rev(seq_len(nrow(z)))
  z$label <- paste0(cat$name," (",cat$KO,")")
  z$sig <- z$BH_FDR < 0.05
  ggplot(z,aes(y=y)) +
    geom_segment(aes(x=other,xend=selected,yend=y,linetype=sig),
                 linewidth=0.4,colour="#9EA6AA") +
    geom_point(data=z[z$sig,],aes(x=other),shape=21,colour=slate,fill=slate,
               size=2.8,stroke=0.75) +
    geom_point(data=z[z$sig,],aes(x=selected),shape=21,colour=red,fill=red,
               size=2.8,stroke=0.75) +
    geom_point(data=z[!z$sig,],aes(x=other),shape=21,colour=slate,fill="white",
               size=2.8,stroke=0.75) +
    geom_point(data=z[!z$sig,],aes(x=selected),shape=21,colour=red,fill="white",
               size=2.8,stroke=0.75) +
    scale_linetype_manual(values=c("TRUE"="solid","FALSE"="dashed"),guide="none") +
    scale_x_continuous(limits=c(0,100),breaks=seq(0,100,25),
                       expand=expansion(add=c(3,1))) +
    scale_y_continuous(breaks=z$y,labels=z$label,
                       limits=c(0.4,nrow(z)+0.6),expand=expansion(mult=0)) +
    coord_cartesian(clip="off") +
    labs(tag=letter,title=if(letter=="a") "Cobalamin-associated KOs" else
           "Stress-response KOs",x="SGBs carrying KO (%)",y=NULL) +
    theme_classic(base_size=13,base_family=font) +
    theme(plot.tag=element_text(size=18,face="bold"),
          plot.title=element_text(size=14,face="bold",hjust=0.5),
          axis.text.y=element_text(size=11.0,colour=ink,hjust=1,margin=margin(r=6)),
          axis.text.x=element_text(size=11.5,colour=ink),
          axis.line.y=element_blank(),axis.ticks.y=element_blank(),
          plot.margin=margin(8,10,5,10))
}
supp <- cowplot::plot_grid(make_supp("a"),make_supp("b"),ncol=2,
  rel_widths=c(1,1),align="h",axis="b")
save_plot(supp,"Figure3_supplementary_cofactor_stress",12.8,4.5)
cat("Rendered:",file.path(out,"Figure3_Fisher_six_panel.pdf"),"\n")
