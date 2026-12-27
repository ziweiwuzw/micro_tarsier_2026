#!/usr/bin/env Rscript
# Render the previous S7 design with freshly computed 484-sample statistics.
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork);library(svglite);library(ragg);library(grid)})
project <- normalizePath(Sys.getenv("TARSIER_ROOT", "."))
output_dir <- Sys.getenv('FIGURE4_S7_OUT',file.path(project,'Figure4/figure4asupplement'))
qa_dir <- Sys.getenv('FIGURE4_S7_QA',file.path(project,
  'data/figure4/diet_groups/qa'))
dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
dir.create(qa_dir,recursive=TRUE,showWarnings=FALSE)
ord <- fread(file.path(project,'data/figure4/derived/SGB_Aitchison_ordination_484.tsv'))
stopifnot(nrow(ord)==484L,uniqueN(ord$sample_id)==484L)
st <- fread(file.path(project,'data/figure4/diet_groups/FigureS7_Aitchison_PERMANOVA_PGLS_484.csv'))
stopifnot(nrow(st)==4L,all(st$n_SGBs==2978L))
perm <- st[,.(scheme,n_species,R2=PERMANOVA_R2,permutation_P=PERMANOVA_P)]
models <- st[,.(diet_scheme=ifelse(scheme%in%c('five','four_without_tarsier'),'five','three'),
               model='PGLS_Brownian',dataset,n_species,
               R2=PCo1_PGLS_R2,permutation_P=PCo1_PGLS_P)]
# Current 484-sample plot code.
fmt_r2 <- function(z) sprintf("%.3f", z)
fmt_p <- function(z) ifelse(z < 0.0001, format(z, scientific = TRUE, digits = 2),
                            sprintf("%.4f", z))
get_perm <- function(scheme) {
  idx <- which(perm[["scheme"]] == scheme)
  x <- perm[idx]
  if (nrow(x) != 1L) stop("PERMANOVA row count for ", scheme, ": ", nrow(x))
  x
}
get_model <- function(scheme, model, without_tarsier = FALSE) {
  dataset <- if (without_tarsier) "without_tarsier_31_species" else "all_32_species"
  idx <- which(models[["diet_scheme"]] == scheme &
               models[["model"]] == model &
               models[["dataset"]] == dataset)
  x <- models[idx]
  stopifnot(nrow(x) == 1L)
  x
}
model_pair <- function(scheme, model) {
  rbindlist(list(get_model(scheme, model, FALSE),
                 get_model(scheme, model, TRUE)))
}
stat_lines <- function(scheme, first_perm, second_perm, counts) {
  p1 <- get_perm(first_perm); p2 <- get_perm(second_perm)
  pgls <- model_pair(scheme, "PGLS_Brownian")
  stopifnot(p1$n_species == 32L, p2$n_species == 31L,
            pgls$n_species == c(32L, 31L))
  sprintf(paste0(
    "PERMANOVA (%s groups): R² %s / %s\n",
    "P %s / %s\n",
    "PCo1 PGLS: R² %s / %s\n",
    "P %s / %s"),
    counts,
    fmt_r2(p1$R2), fmt_r2(p2$R2), fmt_p(p1$permutation_P), fmt_p(p2$permutation_P),
    fmt_r2(pgls$R2[1L]), fmt_r2(pgls$R2[2L]),
    fmt_p(pgls$permutation_P[1L]), fmt_p(pgls$permutation_P[2L]))
}

# Keep the Figure 4a sample coordinates and five symbol shapes in both panels.
diet_levels <- c("Insectivore", "Folivore", "Other_herbivores",
                 "Frugivore", "Omnivore")
diet_labels <- c(
  Insectivore = "<span style='color:#E64B35'>Insectivores</span>",
  Folivore = "<span style='color:#79B58B'>Folivore</span>",
  Other_herbivores = "<span style='color:#79B58B'>Other herbivores</span>",
  Frugivore = "<span style='color:#79B58B'>Frugivore</span>",
  Omnivore = "<span style='color:#3C5488'>Omnivore</span>")
diet_shapes <- c(Insectivore = 15, Folivore = 17, Other_herbivores = 8,
                 Frugivore = 18, Omnivore = 16)
five_colours <- c(Insectivore = "#E64B35", Folivore = "#00A087",
                  Other_herbivores = "#7E6148", Frugivore = "#8491B4",
                  Omnivore = "#3C5488")
three_colours <- c(Insectivore = "#E64B35", Folivore = "#79B58B",
                   Other_herbivores = "#79B58B", Frugivore = "#79B58B",
                   Omnivore = "#3C5488")
ord[, diet_group := factor(diet_group, levels = diet_levels)]
focal <- ord[host_species == "Cephalopachus_bancanus"]
focal_centroid <- focal[, .(PCoA1 = mean(PCoA1), PCoA2 = mean(PCoA2))]
axis_xlim <- c(-99.1,70)
focal_label_x <- -20
stopifnot(min(ord$PCoA1)>axis_xlim[1]-diff(axis_xlim)*0.015,
          max(ord$PCoA1)<axis_xlim[2])

make_panel <- function(letter, colours, subtitle, show_legend = TRUE,
                       legend_rows = 1L) {
  ggplot(ord, aes(PCoA1, PCoA2)) +
    geom_point(aes(colour = diet_group, shape = diet_group), size = 1.25,
               alpha = 0.70, show.legend = show_legend) +
    geom_point(data = focal, shape = 21, fill = NA, colour = "#222222",
               size = 3.2, stroke = 0.42, show.legend = FALSE) +
    geom_segment(data = focal_centroid, aes(x = PCoA1, y = PCoA2,
                 xend = focal_label_x, yend = 62), inherit.aes = FALSE,
                 linetype = "dashed", linewidth = 0.28, colour = "#222222") +
    geom_label(data = data.table(PCoA1 = focal_label_x, PCoA2 = 68,
                                label = "Cephalopachus bancanus"),
               aes(x = PCoA1, y = PCoA2, label = label),
               inherit.aes = FALSE, hjust = 0.5,
               size = 2.8, fontface = "bold.italic", family = "Helvetica",
               fill = "white", colour = "#E64B35", linewidth = 0.26,
               label.padding = unit(0.22, "lines"), show.legend = FALSE) +
    scale_colour_manual(values = colours, limits = diet_levels,
                        labels = diet_labels[diet_levels], name = "Host diet") +
    scale_shape_manual(values = diet_shapes, limits = diet_levels,
                       labels = diet_labels[diet_levels], name = "Host diet") +
    guides(colour = "none", shape = guide_legend(
              nrow = legend_rows, byrow = TRUE,
              title.position = if (legend_rows>1L) 'top' else 'left',
              override.aes = list(colour = unname(colours[diet_levels]),
                                  alpha = 1, size = 2.2))) +
    scale_x_continuous(breaks = c(-50, 0, 50),
                       expand = expansion(mult = c(0.015, 0))) +
    scale_y_continuous(breaks = c(-50, 0, 50)) +
    coord_cartesian(xlim = axis_xlim, ylim = c(-83, 78), clip = "on") +
    labs(title = letter,
         subtitle = subtitle,
         x = sprintf("PCoA1 (%.1f%%)", unique(ord$PCoA1_percent)),
         y = sprintf("PCoA2 (%.1f%%)", unique(ord$PCoA2_percent))) +
    theme_classic(base_size = 8.4, base_family = "Helvetica") +
    theme(plot.title = element_text(size = 10, face = "bold", margin = margin(b = 3)),
          plot.subtitle = element_text(size = 7.2, lineheight = 1.25,
                                       margin = margin(b = 7)),
          axis.title = element_text(size = 8.4),
          axis.text = element_text(size = 7.8),
          legend.position = "bottom", legend.title = element_text(size = 7.4),
          legend.text = ggtext::element_markdown(size = 7.2),
          legend.key.width = unit(3.5, "mm"),
          legend.spacing.x = unit(0.4, "mm"),
          legend.box.spacing = unit(2, "mm"),
          plot.margin = margin(3, 4, 1, 4, "mm"))
}

panel_a <- make_panel("a", five_colours,
  stat_lines("five", "five", "four_without_tarsier", "5 / 4"))
x_range <- ggplot_build(panel_a)$layout$panel_params[[1]]$x.range
stopifnot(min(ord$PCoA1) > x_range[1],
          max(ord$PCoA1) < x_range[2])
panel_a_vertical <- make_panel("a", five_colours,
  stat_lines("five", "five", "four_without_tarsier", "5 / 4"),
  legend_rows = 2L)
panel_b <- make_panel("b", three_colours,
  stat_lines("three", "three", "two_without_tarsier", "3 / 2"),
  show_legend = FALSE) + theme(legend.position = "none")

combined <- (panel_a | panel_b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "center")
combined_vertical <- (panel_a_vertical / panel_b) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.justification = "center")

audit_patchwork <- function(plot,variant,width_mm,height_mm) {
  gt <- patchwork::patchworkGrob(plot)
  probe <- tempfile(fileext='.pdf')
  grDevices::pdf(probe,width=width_mm/25.4,height=height_mm/25.4,
                 useDingbats=FALSE)
  on.exit({grDevices::dev.off();unlink(probe)},add=TRUE)
  grid.newpage();grid.draw(gt);grid.force()
  panel_rows <- gt$layout[grepl('^panel(?:-[0-9]+)?$',gt$layout$name,
                                perl=TRUE),,drop=FALSE]
  panel_rows <- panel_rows[order(panel_rows$t,panel_rows$l),,drop=FALSE]
  stopifnot(nrow(panel_rows)==2L)
  ww <- convertWidth(gt$widths,'pt',valueOnly=TRUE)
  hh <- convertHeight(gt$heights,'pt',valueOnly=TRUE)
  wn <- unitType(gt$widths)=='null'
  hn <- unitType(gt$heights)=='null'
  if (any(wn)) ww[wn] <- (width_mm/25.4*72-sum(ww[!wn]))*
    as.numeric(gt$widths[wn])/sum(as.numeric(gt$widths[wn]))
  if (any(hn)) hh[hn] <- (height_mm/25.4*72-sum(hh[!hn]))*
    as.numeric(gt$heights[hn])/sum(as.numeric(gt$heights[hn]))
  stopifnot(all(is.finite(ww)),all(is.finite(hh)))
  xe <- c(0,cumsum(ww));ye <- c(0,cumsum(hh));total_h <- sum(hh)
  boxes <- lapply(seq_len(nrow(panel_rows)),function(i) {
    x <- panel_rows[i,]
    list(id=letters[i],bbox_pt=unname(c(xe[x$l],total_h-ye[x$b+1L],
            xe[x$r+1L],total_h-ye[x$t])),grid_id='patchwork-grid',
         row_start=as.integer(x$t-1L),row_stop=as.integer(x$b),
         col_start=as.integer(x$l-1L),col_stop=as.integer(x$r))
  })
  path <- file.path(qa_dir,paste0(variant,'.alignment-layout.json'))
  jsonlite::write_json(list(schema_version=1L,backend='r-patchwork',
    figure=list(width_pt=width_mm/25.4*72,height_pt=height_mm/25.4*72),
    panels=boxes,exemptions=list()),path,
    auto_unbox=TRUE,pretty=TRUE,digits=NA)
  grDevices::dev.off();unlink(probe);on.exit(NULL,add=FALSE)
  status <- system2(Sys.which('python3'),c(
    file.path(Sys.getenv("TARSIER_ROOT", "."), "script/audit_panel_alignment.py"),
    path,'--json-out',file.path(qa_dir,paste0(variant,'.alignment.json')),
    '--strict'))
  stopifnot(status==0L)
}
for (variant in c('horizontal','vertical')) {
  plot <- if (variant=='horizontal') combined else combined_vertical
  width_mm <- if (variant=='horizontal') 166.5 else 94.4
  height_mm <- if (variant=='horizontal') 118 else 210
  audit_patchwork(plot,variant,width_mm,height_mm)
}

base <- file.path(output_dir, "Figure4a_SGB_Aitchison_diet_5_vs_3")
ggsave(paste0(base, ".pdf"), combined, width = 166.5, height = 118,
       units = "mm", device = grDevices::pdf, family = "Helvetica",
       useDingbats = FALSE)
ggsave(paste0(base, ".svg"), combined, width = 166.5, height = 118,
       units = "mm", device = svglite)
ggsave(paste0(base, ".png"), combined, width = 166.5, height = 118,
       units = "mm", dpi = 600, device = ragg::agg_png)
ggsave(paste0(base, ".jpg"), combined, width = 166.5, height = 118,
       units = "mm", dpi = 600, device = ragg::agg_jpeg, bg = "white")
vertical_base <- paste0(base, "_vertical")
ggsave(paste0(vertical_base, ".pdf"), combined_vertical,
       width = 94.4, height = 210, units = "mm",
       device = grDevices::pdf, family = "Helvetica",
       useDingbats = FALSE)
ggsave(paste0(vertical_base, ".svg"), combined_vertical,
       width = 94.4, height = 210, units = "mm", device = svglite)
ggsave(paste0(vertical_base, ".png"), combined_vertical,
       width = 94.4, height = 210, units = "mm", dpi = 600,
       device = ragg::agg_png)
message("Wrote horizontal and vertical Figure 4a pairs to ", output_dir)
