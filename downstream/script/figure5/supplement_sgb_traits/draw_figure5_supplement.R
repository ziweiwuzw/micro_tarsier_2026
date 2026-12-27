# Figure 5 supplementary extension: 44 SGB binary functional traits.
# R/grid draws at exact millimetre coordinates; the alignment manifest uses
# the same geometry and is independently audited after export.
suppressPackageStartupMessages({
  library(data.table)
  library(grid)
  library(jsonlite)
  library(svglite)
  library(ragg)
})

find_project_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value=TRUE)
  file_dir <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg[1])) else NULL
  source_file <- tryCatch(sys.frame(1)$ofile, error=function(e) NULL)
  starts <- c(getwd(), file_dir, if (!is.null(source_file)) dirname(source_file))
  for (start in starts) {
    if (is.na(start) || !nzchar(start)) next
    here <- normalizePath(start, mustWork=FALSE)
    repeat {
      if (dir.exists(file.path(here, "script/figure5/supplement_sgb_traits")) &&
          file.exists(file.path(here, "data/statiscal/pooled_western_omnivore_vs_herbivores/sgb_all_tests.csv"))) return(here)
      parent <- dirname(here)
      if (parent == here) break
      here <- parent
    }
  }
  stop("Cannot locate the project; run from the downstream directory.")
}
args <- commandArgs(trailingOnly=TRUE)
root <- if (length(args)) normalizePath(args[1L]) else find_project_root()
fig_dir <- Sys.getenv("FIG_DIR", file.path(root,"Figure5/figure5Supplement"))
derived_dir <- Sys.getenv("DERIVED_DIR",file.path(root,"data/figure5/derived/supplement_sgb_traits"))
qa_dir <- file.path(derived_dir,"qa")
for (d in c(fig_dir,derived_dir,qa_dir)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
input <- file.path(derived_dir,"sgb_binary_fisher_all_744.tsv")
all <- fread(input)
stopifnot(nrow(all)==744L,!anyDuplicated(all$matrix_column),
          all(c("resource","trait","trait_label","animal_prevalence",
                "plant_prevalence","prevalence_difference_pp",
                "bh_q_all_744") %chin% names(all)))

rows <- function(panel,section,resource,traits,labels=traits,italic=FALSE) {
  stopifnot(length(traits)==length(labels))
  data.table(panel=panel,section=section,resource=resource,trait=traits,
             label=labels,italic=italic)
}
spec <- rbindlist(list(
  rows("a","Chitin and amino sugar utilisation","dbcan_family",
       c("GH18","GH19","GH20","AA10","CBM5","CE9")),
  rows("a","Animal/host glycan-associated","dbcan_family",
       c("PL8","PL12","PL13","GH88","GH125","GH101",
         "GH85","GH95","GH33")),
  rows("a","Plant polysaccharide-associated","dbcan_family",
       c("GH94","CE2","GH28","GH10","GH26","GH53","GH74")),
  rows("b","Iron metabolism","fegenie",
       c("iron_aquisition-siderophore_synthesis",
         "iron_aquisition-siderophore_transport_potential",
         "iron_aquisition-heme_transport","iron_aquisition-heme_oxygenase",
         "iron_storage"),
       c("Siderophore synthesis","Siderophore transport potential",
         "Heme transport","Heme oxygenase","Iron storage (FeGenie)")),
  rows("b","Iron metabolism","metals_module","Iron storage/sequestration",
       "Iron storage (DRAM)"),
  rows("c","Metal homeostasis","metals_feature",
       c("mntH-yfeB","ideR","zitB-ybgR","zntA-yhhO","cutC",
         "csoR","nrsD-nreB","ctpC","ctpD"),italic=TRUE),
  rows("d","VFDB-associated traits","vfdb_category",
       c("VFC0001","VFC0282","VFC0251","VFC0272","VFC0258",
         "VFC0204","VFC0271"),
       c("Adherence","Stress survival","Enzyme",
         "Nutritional/metabolic factor","Immune modulation",
         "Motility","Biofilm"))
),use.names=TRUE)
spec[,original_order:=seq_len(.N)]
stopifnot(nrow(spec)==44L,!anyDuplicated(paste(spec$resource,spec$trait)))
dat <- merge(spec,all,by=c("resource","trait"),all.x=TRUE,sort=FALSE)
setorder(dat,original_order)
stopifnot(nrow(dat)==44L,!anyNA(dat$bh_q_all_744),
          length(unique(dat$animal_present+dat$animal_absent))==1L,
          length(unique(dat$plant_present+dat$plant_absent))==1L,
          all(dat$animal_prevalence>=0 & dat$animal_prevalence<=1),
          all(dat$plant_prevalence>=0 & dat$plant_prevalence<=1))
dat[,`:=`(animal_pct=100*animal_prevalence,
          plant_pct=100*plant_prevalence,
          delta_pp=100*(animal_prevalence-plant_prevalence),
          significant=bh_q_all_744<.05)]
stopifnot(max(abs(dat$delta_pp-dat$prevalence_difference_pp))<1e-9)

# Panel a follows the fixed functional sequence specified above. Metal genes
# retain direction grouping and descending absolute Δ pp within each group.
# Iron uses the requested functional sequence; VFDB keeps its fixed order.
by_direction <- function(d) d[order(delta_pp<0,-abs(delta_pp),original_order)]
iron_order <- c("fegenie::iron_storage",
  "metals_module::Iron storage/sequestration",
  "fegenie::iron_aquisition-heme_oxygenase",
  "fegenie::iron_aquisition-heme_transport",
  "fegenie::iron_aquisition-siderophore_transport_potential",
  "fegenie::iron_aquisition-siderophore_synthesis")
iron <- dat[panel=="b"]
stopifnot(setequal(iron$matrix_column,iron_order))
dat <- rbindlist(list(
  dat[panel=="a"][order(original_order)],
  iron[match(iron_order,matrix_column)],
  by_direction(dat[panel=="c"]),
  dat[panel=="d"][order(original_order)]
),use.names=TRUE)
stopifnot(nrow(dat)==44L,!anyDuplicated(dat$matrix_column),
          identical(dat[panel=="a",unique(section)],
                    c("Chitin and amino sugar utilisation",
                      "Animal/host glycan-associated",
                      "Plant polysaccharide-associated")))
stopifnot(all(c("CE9","GH85","GH88") %chin% dat$trait),
          !any(c("CBM50","CE4","GH112") %chin% dat$trait),
          identical(dat[panel=="a" & section=="Chitin and amino sugar utilisation",trait],
                    c("GH18","GH19","GH20","AA10","CBM5","CE9")),
          identical(dat[panel=="a" & section=="Animal/host glycan-associated",trait],
                    c("PL8","PL12","PL13","GH88","GH125","GH101",
                      "GH85","GH95","GH33")),
          identical(dat[panel=="a" & section=="Plant polysaccharide-associated",trait],
                    c("GH94","CE2","GH28","GH10","GH26","GH53","GH74")))
n_animal <- unique(dat$animal_present+dat$animal_absent)
n_plant <- unique(dat$plant_present+dat$plant_absent)
dat[,order:=seq_len(.N)]
fwrite(dat[,.(order,panel,section,resource,trait,trait_label,label,
               animal_present,animal_absent,plant_present,plant_absent,
               animal_pct,plant_pct,delta_pp,fisher_p,bh_q_all_744,
               significant)],
       file.path(derived_dir,"figure5_supplement_44_traits.tsv"),sep="\t")

# All publication style and panel-size settings are here. The per-panel
# placement coordinates and legend locations are in draw_page/draw_legend.
style <- list(width_mm=150, height_mm=151, font="Helvetica",
              animal="#B77928", plant="#417D69", connector="#B0B0B0",
              dark="#252525", grey="#696969", plot_width_mm=31.24,
              row_step_mm=4.32, point_radius_mm=.78,
              row_font_pt=6.65, delta_font_pt=6.45,
              tick_font_pt=6.2, axis_font_pt=6.8,
              panel_title_font_pt=7.35, panel_letter_font_pt=8.4)
W <- style$width_mm; H <- style$height_mm
gold <- style$animal; green <- style$plant; connector <- style$connector
dark <- style$dark; grey <- style$grey; family <- style$font
mmx <- function(v) unit(v,"mm")
mmy <- function(top) unit(H-top,"mm")
txt <- function(label,x,top,size=style$row_font_pt,just="left",col=dark,face="plain")
  grid.text(label,x=mmx(x),y=mmy(top),just=c(just,"centre"),
            gp=gpar(fontfamily=family,fontsize=size,col=col,fontface=face))
line <- function(x1,x2,top,col=connector,lwd=.82)
  grid.lines(x=mmx(c(x1,x2)),y=mmy(c(top,top)),
             gp=gpar(col=col,lwd=lwd,lineend="butt"))
circle <- function(x,top,col,filled) {
  grid.circle(x=mmx(x),y=mmy(top),r=unit(style$point_radius_mm,"mm"),
              gp=gpar(col=col,fill=if(filled) col else "white",lwd=.82))
}
delta_label <- function(v) {
  if(abs(v)<.05) return("0.0")
  if(v>0) paste0("+",sprintf("%.1f",v)) else sprintf("%.1f",v)
}

draw_axis <- function(x0,x1,top) {
  line(x0,x1,top,col="#111111",lwd=.5)
  for(tick in c(0,25,50,75,100)) {
    x <- x0+(x1-x0)*tick/100
    grid.lines(x=mmx(c(x,x)),y=mmy(c(top,top+1.3)),
               gp=gpar(col="#111111",lwd=.5))
    txt(as.character(tick),x,top+3.1,size=style$tick_font_pt,just="centre",col="#444444")
  }
  txt("SGB carriage (%)",(x0+x1)/2,top+7.0,size=style$axis_font_pt,
      just="centre",col=dark)
}
draw_row <- function(z,top,x_label,x0,x1,x_delta) {
  xA <- x0+(x1-x0)*z$animal_pct/100
  xP <- x0+(x1-x0)*z$plant_pct/100
  line(xA,xP,top)
  close <- abs(z$delta_pp)<6.0
  yA <- top-if(close) .55 else 0
  yP <- top+if(close) .55 else 0
  circle(xA,yA,gold,z$significant)
  circle(xP,yP,green,z$significant)
  txt(z$label,x_label,top,size=style$row_font_pt,just="right",
      face=if(z$italic) "italic" else "plain")
  txt(delta_label(z$delta_pp),x_delta,top,size=style$delta_font_pt,just="left",
      col=if(z$significant) dark else grey)
}
draw_header <- function(letter,title,x,top=3.8) {
  txt(letter,x,top,size=style$panel_letter_font_pt,face="bold")
  txt(title,x+4.8,top,size=style$panel_title_font_pt,face="bold")
}
draw_legend <- function() {
  # The tall left panel leaves room beneath its x axis. Keep the complete
  # legend there, with the delta definition below it, so no full-width footer
  # is needed.
  circle(6.0,135.8,gold,TRUE)
  txt(paste0("Animal-inclusive (n = ",n_animal,")"),9.0,135.8,size=6.7)
  circle(39.0,135.8,green,TRUE)
  txt(paste0("Plant-dominated (n = ",n_plant,")"),42.0,135.8,size=6.7)
  circle(6.0,140.5,grey,TRUE)
  txt("BH q < 0.05",9.0,140.5,size=6.7)
  circle(39.0,140.5,grey,FALSE)
  txt("Not significant",42.0,140.5,size=6.7)
  txt("Δ pp = Animal-inclusive − Plant-dominated",37.5,146.0,
      size=6.7,just="centre",col=grey)
}
draw_page <- function() {
  grid.newpage()
  draw_header("a","Carbohydrate-active enzymes",3.0)
  draw_header("b","Iron acquisition, utilisation and storage",75.5)
  txt("Δ pp",61.5,9.5,size=6.45,col=grey)
  txt("Δ pp",142.5,9.5,size=6.45,col=grey)
  a_starts <- c("Chitin and amino sugar utilisation"=14.0,
                "Animal/host glycan-associated"=46.5,
                "Plant polysaccharide-associated"=91.0)
  a_heads <- c("Chitin and amino sugar utilisation"=9.5,
               "Animal/host glycan-associated"=42.0,
               "Plant polysaccharide-associated"=86.5)
  for(sec in names(a_starts)) {
    txt(sec,3.0,a_heads[[sec]],size=6.85)
    d <- dat[panel=="a" & section==sec]
    for(i in seq_len(nrow(d)))
      draw_row(d[i],a_starts[[sec]]+(i-1)*style$row_step_mm,
               x_label=24.0,x0=26.5,x1=26.5+style$plot_width_mm,x_delta=61.5)
  }
  draw_axis(26.5,26.5+style$plot_width_mm,124.5)

  b <- dat[panel=="b"]
  for(i in seq_len(nrow(b)))
    draw_row(b[i],14.0+(i-1)*style$row_step_mm,
             x_label=105.0,x0=107.5,x1=107.5+style$plot_width_mm,x_delta=142.5)
  draw_axis(107.5,107.5+style$plot_width_mm,37.5)

  draw_header("c","Metal homeostasis-related genes",75.5,top=48.5)
  txt("Δ pp",142.5,52.2,size=6.45,col=grey)
  cdat <- dat[panel=="c"]
  for(i in seq_len(nrow(cdat)))
    draw_row(cdat[i],56.0+(i-1)*style$row_step_mm,
             x_label=105.0,x0=107.5,x1=107.5+style$plot_width_mm,x_delta=142.5)
  draw_axis(107.5,107.5+style$plot_width_mm,94.5)

  draw_header("d","VFDB-associated traits",75.5,top=104.0)
  txt("Δ pp",142.5,107.6,size=6.45,col=grey)
  d <- dat[panel=="d"]
  for(i in seq_len(nrow(d)))
    draw_row(d[i],111.5+(i-1)*style$row_step_mm,
             x_label=105.0,x0=107.5,x1=107.5+style$plot_width_mm,x_delta=142.5)
  draw_axis(107.5,107.5+style$plot_width_mm,140.5)
  draw_legend()
}

# Plot-area coordinates used above, converted to the auditor's bottom-left pt.
pt <- function(mm) mm*72/25.4
box <- function(x0,x1,top,bottom)
  c(pt(x0),pt(H-bottom),pt(x1),pt(H-top))
manifest <- list(schema_version=1L,backend="r-grid",
  figure=list(width_pt=pt(W),height_pt=pt(H)),
  panels=list(
    list(id="a",bbox_pt=box(26.5,26.5+style$plot_width_mm,14.0,124.5),grid_id="figure",
         row_start=0L,row_stop=2.5,col_start=0L,col_stop=1L,
         panel_label_anchor_pt=c(pt(3.0),pt(H-3.8))),
    list(id="b",bbox_pt=box(107.5,107.5+style$plot_width_mm,14.0,39.5),grid_id="figure",
         row_start=0L,row_stop=1L,col_start=1L,col_stop=2L,
         panel_label_anchor_pt=c(pt(75.5),pt(H-3.8))),
    list(id="c",bbox_pt=box(107.5,107.5+style$plot_width_mm,56.0,94.5),grid_id="figure",
         row_start=1L,row_stop=2L,col_start=1L,col_stop=2L,
         panel_label_anchor_pt=c(pt(75.5),pt(H-48.5))),
    list(id="d",bbox_pt=box(107.5,107.5+style$plot_width_mm,111.5,140.5),grid_id="figure",
         row_start=2L,row_stop=3L,col_start=1L,col_stop=2L,
         panel_label_anchor_pt=c(pt(75.5),pt(H-104.0)))
  ),row_groups=list(),column_groups=list(list(id="right-column",panels=c("b","c","d"))),
  exemptions=list())
write_json(manifest,file.path(qa_dir,"figure5_supplement.alignment-layout.json"),
           auto_unbox=TRUE,pretty=TRUE)

stem <- file.path(fig_dir,"Figure5Supplement_SGB_binary_44_traits")
svglite::svglite(paste0(stem,".svg"),width=W/25.4,height=H/25.4)
draw_page(); dev.off()
grDevices::cairo_pdf(paste0(stem,".pdf"),width=W/25.4,height=H/25.4,
                     family=family)
draw_page(); dev.off()
ragg::agg_png(paste0(stem,".png"),width=W,height=H,units="mm",res=450)
draw_page(); dev.off()
cat("Wrote 44-trait Figure 5 supplement (",sum(dat$significant),
    " BH-significant) to ",fig_dir,"\n",sep="")
