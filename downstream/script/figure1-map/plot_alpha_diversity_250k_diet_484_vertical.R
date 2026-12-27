#!/usr/bin/env Rscript
# Faith PD and Shannon at 250k KMA assignments, Table S1 Include set, vertical layout.
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(ggplot2)
  library(ggtext)
  library(patchwork)
  library(svglite)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run with Rscript")
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg)))
root <- normalizePath(file.path(script_dir, "..", ".."))
source(file.path(script_dir, "panel_alignment.R"))
inputs <- file.path(root, "data", "figure1-map", "inputs")
derived <- file.path(root, "data", "figure1-map", "derived")
figures <- file.path(root, "Figure1-Map")
dir.create(derived, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, recursive = TRUE, showWarnings = FALSE)

# All adjustable plotting parameters.
figure_width_in <- 14
figure_height_in <- 19
png_dpi <- 300
font_family <- "Helvetica"
base_font_pt <- 12
title_font_pt <- 14
species_font_pt <- 12
axis_font_pt <- 11
point_size <- 1.25
box_width <- 0.62
jitter_width <- 0.16
diet_colours <- c(Folivore = "#00A087", Omnivore = "#3C5488FF",
                  Insectivore = "#E64B35", Frugivore = "#8491B4FF",
                  Other_herbivores = "#7E6148")
diet_shapes <- c(Folivore = 17, Omnivore = 16, Insectivore = 15,
                 Frugivore = 18, Other_herbivores = 8)

means <- fread(file.path(derived, "alpha_diversity_250k_diet_484_sample_means.tsv"))
stopifnot(nrow(means)==483L,uniqueN(means$host_species)==32L)
species_order <- sort(unique(means$host_species))
species_labels <- stats::setNames(
  sprintf("<span style='color:#222222'><i>%s</i></span>",
          gsub("_", " ", species_order)), species_order)

make_panel <- function(metric, title, axis_title, show_legend) {
  d <- copy(means)
  d[, host_species := factor(host_species, levels = species_order)]
  vals <- d[[metric]]
  span <- diff(range(vals))
  stopifnot(is.finite(span), span > 0)
  limits <- c(min(vals) - 0.025 * span, max(vals) + 0.025 * span)
  symbols <- unique(d[, .(host_species, diet_group)])
  symbols[, axis_value := limits[1] - 0.018 * span]
  p <- ggplot(d, aes(x = host_species, y = .data[[metric]])) +
    geom_boxplot(aes(fill = diet_group), width = box_width, alpha = 0.20,
                 outlier.shape = NA, colour = "#68737A") +
    geom_point(aes(colour = diet_group, shape = diet_group),
               size = point_size, alpha = 0.82,
               position = position_jitter(width = jitter_width, height = 0, seed = 222))
  for (diet_name in names(diet_shapes)) {
    s <- symbols[diet_group == diet_name]
    p <- p + geom_point(data = s, aes(x = host_species, y = axis_value),
                        inherit.aes = FALSE, shape = unname(diet_shapes[[diet_name]]),
                        colour = unname(diet_colours[[diet_name]]),
                        size = 2.5, show.legend = FALSE)
  }
  p <- p +
    scale_colour_manual(values = diet_colours,
                        breaks = c("Folivore", "Frugivore", "Insectivore",
                                   "Omnivore", "Other_herbivores"),
                        labels = function(x) gsub("_", " ", x), name = "Diet") +
    scale_fill_manual(values = diet_colours, guide = "none") +
    scale_shape_manual(values = diet_shapes, guide = "none") +
    scale_x_discrete(labels = species_labels) +
    coord_flip(ylim = limits, clip = "off") +
    labs(title = title, x = NULL, y = axis_title) +
    theme_classic(base_size = base_font_pt, base_family = font_family) +
    theme(plot.title = element_text(face = "bold", size = title_font_pt),
          axis.text.y = ggtext::element_markdown(size = species_font_pt,
                                                  lineheight = 0.9),
          axis.text.x = element_text(size = axis_font_pt),
          axis.title.x = element_text(size = 12),
          legend.position = if (show_legend) "bottom" else "none",
          legend.text = element_text(size = 11),
          legend.title = element_text(size = 12),
          plot.margin = margin(5.5, 5.5, 5.5, 5.5))
  if (!show_legend) p <- p + guides(colour = "none")
  p
}

faith <- make_panel("faith_pd", "Faith PD", "Faith PD", TRUE)
shannon <- make_panel("shannon", "Shannon", "Shannon index", FALSE)
combined <- wrap_plots(faith, shannon, ncol = 1, guides = "collect",
                       heights = c(1, 1)) &
  theme(legend.position = "bottom", legend.box = "horizontal")

stem <- file.path(figures, "FigureS3_AlphaDiversity_250k_diet_484_vertical")
write_patchwork_panel_layout(combined,
  manifest_path = file.path(derived, "alpha_diversity_250k_diet_484_vertical.alignment-layout.json"),
  width_in = figure_width_in, height_in = figure_height_in,
  panel_ids = c("faith_pd", "shannon"),
  column_groups = list(c("faith_pd", "shannon")))
ggsave(paste0(stem, ".pdf"), combined, width = figure_width_in,
       height = figure_height_in, device = grDevices::pdf,
       family = font_family, useDingbats = FALSE)
ggsave(paste0(stem, ".svg"), combined, width = figure_width_in,
       height = figure_height_in, device = svglite::svglite)
ggsave(paste0(stem, ".png"), combined, width = figure_width_in,
       height = figure_height_in, dpi = png_dpi)
message("Table S1 Include: ", 484L, "; eligible at 250k: ", nrow(means),
        "; species: ", uniqueN(means$host_species))
message("Wrote ", stem, ".{pdf,svg,png}")
