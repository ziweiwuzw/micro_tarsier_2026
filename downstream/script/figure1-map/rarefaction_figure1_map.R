#!/usr/bin/env Rscript
# Figure1-Map rarefaction: re-evaluate saved five-draw values for Table S1 Include samples.
# Run from any directory with: Rscript script/figure1-map/rarefaction_figure1_map.R
suppressPackageStartupMessages({
  library(data.table)
  library(readxl)
  library(ggplot2)
  library(svglite)
})

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(file_arg) != 1L) stop("Run this file with Rscript")
script_path <- normalizePath(sub("^--file=", "", file_arg))
root <- normalizePath(file.path(dirname(script_path), "..", ".."))
inputs <- file.path(root, "data", "figure1-map", "inputs")
derived <- file.path(root, "data", "figure1-map", "derived")
figures <- file.path(root, "Figure1-Map")
dir.create(derived, recursive = TRUE, showWarnings = FALSE)
dir.create(figures, recursive = TRUE, showWarnings = FALSE)

# Figure settings are centralized here.
depths_drawn <- c(1e5, 2.5e5, 5e5, 1e6, 2.5e6)
depth_labels <- c("100k", "250k", "500k", "1M", "2.5M")
colours <- c("Faith PD" = "#356A91", "Observed SGB richness" = "#B86637")
figure_width_in <- 9.1
figure_height_in <- 4.7
font_family <- "Helvetica"

summary <- fread(file.path(derived,"rarefaction_recovery_summary_484.tsv"))
retention <- fread(file.path(derived,"rarefaction_retention_484.tsv"))
gains <- fread(file.path(derived,"rarefaction_paired_gains_484.tsv"))
metric_names <- c(faith_pd_pct = "Faith PD",
                  bacterial_sgbs_pct = "Observed SGB richness")
plot_data <- copy(summary[depth %in% depths_drawn])
plot_data[, metric_label := unname(metric_names[metric])]
xlabels <- stats::setNames(depth_labels, as.character(depths_drawn))
lower <- floor(min(plot_data$q1_pct) / 5) * 5 - 5
p <- ggplot(plot_data, aes(x = depth, y = median_pct, colour = metric_label,
                           fill = metric_label, group = metric_label)) +
  geom_hline(yintercept = 100, linewidth = .35, linetype = "dotted", colour = "#777777") +
  geom_vline(xintercept = 250000, linewidth = .55, linetype = "dashed", colour = "#6A6A6A") +
  geom_ribbon(aes(ymin = q1_pct, ymax = q3_pct), colour = NA,
              alpha = .15, show.legend = FALSE) +
  geom_line(linewidth = 1.05) + geom_point(size = 2.5) +
  scale_colour_manual(values = colours, breaks = names(colours)) +
  scale_fill_manual(values = colours, breaks = names(colours), guide = "none") +
  scale_x_log10(breaks = depths_drawn, labels = xlabels, minor_breaks = NULL,
                expand = expansion(mult = c(.045, .06))) +
  scale_y_continuous(limits = c(lower, 102), breaks = seq(0, 100, by = 5),
                     expand = expansion(mult = c(.01, .01))) +
  labs(x = NULL, y = "Full-depth observed diversity recovered (%)", colour = NULL) +
  theme_classic(base_size = 11, base_family = font_family) +
  theme(axis.title = element_text(size = 11), axis.text = element_text(size = 9),
        axis.text.x = element_text(lineheight = .95), legend.position = "top",
        legend.text = element_text(size = 10),
        legend.key.width = grid::unit(.65, "cm"),
        plot.margin = margin(10, 15, 10, 10))

stem <- file.path(figures, "Rarefaction_5times_diversity_recovery")
ggsave(paste0(stem, ".pdf"), p, width = figure_width_in,
       height = figure_height_in, device = grDevices::pdf, useDingbats = FALSE)
ggsave(paste0(stem, ".svg"), p, width = figure_width_in,
       height = figure_height_in, device = svglite::svglite)
ggsave(paste0(stem, ".png"), p, width = figure_width_in,
       height = figure_height_in, dpi = 300)
print(retention)
print(summary[depth == 250000])
message("Wrote ", stem, ".{pdf,svg,png}")
