# Official Figure 5 main plot from unadjusted limma contrasts.
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(patchwork)
  library(ggnewscale); library(ape)
})
if (is.null(getOption("figure4.output_suffix")))
  options(figure4.output_suffix = "_no_right_strips_wide")
if (!exists("figure4_style_overrides", inherits = TRUE))
  figure4_style_overrides <- list(
    width_mm = 195, heatmap_spacing = 1.20, heatmap_origin = 1.10,
    heatmap_xlim = c(-23.5, 40.4), show_c_right_strips = FALSE)
root <- getOption("figure4.project_root", normalizePath(getwd()))
out <- file.path(root, "data/figure5/derived")
data_dir <- out
fig_dir <- file.path(root, "Figure5")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
for (file in c("Figure5_unadjusted_7592_KO_model_source.csv",
               "Figure5b_12_KEGG_Level2_five_sets_unadjusted.csv",
               "Figure4c_25_KO_heatmap_source.csv",
               "Figure4c_25_KO_candidate_manifest.csv")) {
  stopifnot(file.exists(file.path(data_dir, file)))
}
read_source <- function(name) {
  file <- file.path(out, name)
  stopifnot(file.exists(file))
  fread(file)
}
style <- list(width_mm = 183, height_mm = 186,
              middle_mm = 58, bottom_mm = 115, legend_mm = 6,
              host_legend_mm = 7,
              z_cap = 3, font = "Helvetica", species_label_angle = 30,
              heatmap_spacing = 1.12, heatmap_origin = 0.64,
              heatmap_xlim = c(-23.5, 39), show_c_right_strips = TRUE,
              focal = "#E64B35", omnivore = "#3C5488",
              herbivore = "#79B58B", shared = "#7E5CB2",
              neutral = "#C5C8CD")
if (exists("figure4_style_overrides", inherits = TRUE))
  style <- utils::modifyList(style, figure4_style_overrides)
font_scale <- 1.4
diet_col <- c("Western tarsier" = style$focal, "Omnivores" = style$omnivore,
              "Folivores" = "#00A087", "Frugivores" = "#8491B4",
              "Other herbivores" = "#7E6148")
set_col <- c("Western tarsier" = style$focal, "Omnivores" = style$omnivore,
             "Herbivores" = style$herbivore,
             "Western tarsier and omnivores" = style$shared)
pooled_col <- c("Animal food higher" = "#D4B36A",
                "Herbivores higher" = "#37836E")
ab_col <- c("Western tarsier" = "#E9857A",
            "Omnivores" = "#82A7C8",
            "Tarsier and omnivores" = "#A994CC")
ab_pooled_col <- c("Animal food higher" = "#DFC678",
                   "Herbivores higher" = "#78B6A2")
theme_pub <- function() theme_classic(base_family = style$font, base_size = 6.5 * font_scale) +
  theme(plot.background = element_blank(),
        panel.background = element_blank(),
        axis.line = element_line(linewidth = .28, colour = "#222222"),
        axis.ticks = element_line(linewidth = .25),
        axis.title = element_text(size = 7),
        axis.text = element_text(size = 6.3, colour = "#222222"),
        plot.tag = element_text(size = 8, face = "bold", family = style$font),
        plot.tag.position = c(0, 1),
        strip.text = element_text(size = 6, face = "bold"),
        legend.title = element_text(size = 6),
        legend.text = element_text(size = 6),
        plot.margin = margin(3, 3, 3, 3, "pt"))

# a: coordinates and outlined shapes come from unadjusted three-group
# contrasts; base fills come from the separate unadjusted two-group contrast.
b_all <- read_source("Figure5_unadjusted_7592_KO_model_source.csv")
stopifnot(nrow(b_all) == 7592L, !anyDuplicated(b_all$KO))
b <- b_all[, .(KO, x_effect = effect_CH, y_effect = effect_OH,
               pooled_status, pairwise_status)]
stopifnot(sum(table(b$pooled_status)) == 7592L,
          b[pairwise_status == "Western tarsier and omnivores", .N] > 0L,
          all(b[pairwise_status == "Western tarsier and omnivores",
                pooled_status] == "Animal food higher"))
fwrite(b, file.path(out, "Figure5a_7592_KO_unadjusted_plot_source.csv"))
ko_label_spec <- data.table(
  KO = c("K21713", "K23121", "K21480", "K01501", "K00399", "K19050"),
  function_label = c("Chitin LPMO", "Hydroxyproline\ndehydratase",
                     "Heme oxygenase", "Nitrilase",
                     "Methyl-CoM\nreductase A", "Heparin lyase"),
  label_x = c(6.7, 4.8, -2.4, -5.2, 1.7, 7.3),
  label_y = c(9.5, -2.5, 4.8, -4.1, -6.6, 2.6),
  line_x = c(7.6, 3.9, -1.0, -4.1, -0.7, 7.2),
  line_y = c(8.8, -1.8, 4.1, -3.3, -5.7, 2.9),
  label_hjust = rep(.5, 6))
ko_labels <- merge(b, ko_label_spec, by = "KO", sort = FALSE)
stopifnot(nrow(ko_labels) == 6L)
ko_labels[, label_shape := fcase(
  pairwise_status == "Western tarsier", 24L,
  pairwise_status == "Omnivores", 22L,
  pairwise_status == "Western tarsier and omnivores", 23L,
  default = 21L)]
point_size <- .90
# ggplot's filled glyphs have different bounding boxes at the same `size`.
# Normalize their maximum rendered diameter to the 0.90-mm circle.
triangle_size <- point_size * (32 / 42)
square_size <- point_size * (32 / 28)
diamond_size <- point_size * (32 / 40)
outline_stroke <- .20
label_outline_stroke <- .28
ko_labels[, label_size := fcase(
  label_shape == 24L, triangle_size,
  label_shape == 22L, square_size,
  label_shape == 23L, diamond_size,
  default = point_size)]
p_b <- ggplot(b, aes(x_effect, y_effect)) +
  geom_hline(yintercept = 0, linewidth = .17, colour = "#E2E5E8") +
  geom_vline(xintercept = 0, linewidth = .17, colour = "#E2E5E8") +
  geom_point(data = b[pooled_status == "Not significant"],
             shape = 21, fill = style$neutral, colour = "transparent",
             alpha = .15, size = point_size, stroke = 0) +
  geom_point(data = b[pairwise_status == "Western tarsier"],
             shape = 24, fill = ab_col[["Western tarsier"]],
             colour = ab_col[["Western tarsier"]],
             alpha = .9, size = triangle_size, stroke = 0) +
  geom_point(data = b[pairwise_status == "Omnivores"],
             shape = 22, fill = ab_col[["Omnivores"]],
             colour = ab_col[["Omnivores"]],
             alpha = .9, size = square_size, stroke = 0) +
  geom_point(data = b[pairwise_status == "Western tarsier and omnivores"],
             shape = 23, fill = ab_col[["Tarsier and omnivores"]],
             colour = ab_col[["Tarsier and omnivores"]],
             alpha = .9, size = diamond_size, stroke = 0) +
  geom_point(data = b[pooled_status == "Herbivores higher" &
                        pairwise_status %chin% c("Other KOs", "Herbivores")],
             aes(fill = pooled_status), shape = 21, colour = "transparent",
             alpha = .65, size = point_size, stroke = 0) +
  geom_point(data = b[pooled_status == "Herbivores higher" &
                        !pairwise_status %chin% c("Other KOs", "Herbivores")],
             aes(fill = pooled_status), shape = 21, colour = "transparent",
             alpha = .30, size = point_size, stroke = 0) +
  geom_point(data = b[pooled_status == "Animal food higher" &
                        pairwise_status %chin% c("Other KOs", "Herbivores")],
             aes(fill = pooled_status), shape = 21, colour = "transparent",
             alpha = .78, size = point_size, stroke = 0) +
  geom_point(data = b[pooled_status == "Animal food higher" &
                        !pairwise_status %chin% c("Other KOs", "Herbivores")],
             aes(fill = pooled_status), shape = 21, colour = "transparent",
             alpha = .62, size = point_size, stroke = 0) +
  geom_point(data = b[pairwise_status == "Western tarsier"],
             shape = 24, fill = NA, colour = ab_col[["Western tarsier"]],
             alpha = .95, size = triangle_size - outline_stroke,
             stroke = outline_stroke) +
  geom_point(data = b[pairwise_status == "Omnivores"],
             shape = 22, fill = NA, colour = ab_col[["Omnivores"]],
             alpha = .95, size = square_size - outline_stroke,
             stroke = outline_stroke) +
  geom_point(data = b[pairwise_status == "Western tarsier and omnivores"],
             shape = 23, fill = NA,
             colour = ab_col[["Tarsier and omnivores"]],
             alpha = .95, size = diamond_size - outline_stroke,
             stroke = outline_stroke) +
  geom_point(data = ko_labels, aes(shape = label_shape), fill = NA,
             colour = "#202020", size = ko_labels$label_size - label_outline_stroke,
             stroke = label_outline_stroke,
             show.legend = FALSE) +
  geom_segment(data = ko_labels,
    aes(x = x_effect, y = y_effect, xend = line_x, yend = line_y),
    inherit.aes = FALSE, linewidth = .18, colour = "#A2A8AE") +
  geom_label(data = ko_labels,
    aes(x = label_x, y = label_y, label = function_label,
        hjust = label_hjust), inherit.aes = FALSE,
    family = style$font, size = 1.8,
    lineheight = .90, colour = "#202020", fill = "white",
    linewidth = .18, label.padding = grid::unit(.12, "lines"),
    label.r = grid::unit(.04, "lines")) +
  scale_fill_manual(values = c(ab_pooled_col,
    "Not significant" = style$neutral), guide = "none") +
  scale_shape_identity() +
  scale_x_continuous(limits = c(-8.5, 11), breaks = c(-5, 0, 5, 10),
                     labels = c("-5", "", "5", "10"),
                     expand = expansion(mult = 0)) +
  scale_y_continuous(limits = c(-8.5, 11), breaks = c(-5, 0, 5, 10),
                     labels = c("-5", "", "5", "10"),
                     expand = expansion(mult = 0)) +
  coord_fixed(ratio = 1, expand = FALSE) +
  labs(x = "Western tarsier vs herbivores", y = "Omnivores vs herbivores",
       tag = "a") +
  theme_pub() +
  theme(legend.position = "none",
        plot.margin = margin(6, 8, 0, 2, "pt"))

# b: five vertically stacked rows with category-specific y-axis ranges.
c_data <- fread(file.path(out, "Figure5b_12_KEGG_Level2_five_sets_unadjusted.csv"))
sets <- c("Tarsier and omnivores", "Omnivores", "Western tarsier",
          "Herbivores > Animal food", "Animal food > Herbivores")
expected_categories <- c("Carbohydrate metabolism", "Glycan biosynthesis and metabolism",
  "Amino acid metabolism", "Metabolism of other amino acids",
  "Lipid metabolism", "Energy metabolism",
  "Metabolism of cofactors and vitamins",
  "Biosynthesis of other secondary metabolites",
  "Xenobiotics biodegradation and metabolism",
  "Membrane transport", "Signal transduction",
  "Drug resistance: antimicrobial")
stopifnot(nrow(c_data) == 60L, setequal(c_data$set, sets),
          setequal(c_data$category, expected_categories),
          all(c_data[, uniqueN(category_order), by = category]$V1 == 1L))
categories <- unique(c_data[order(category_order), category])
stopifnot(length(categories) == 12L)
c_data[, set_order := match(set, sets)]
setorder(c_data, set_order, category_order)
c_data[, set := factor(set, levels = sets)]
c_data[, category := factor(category, levels = categories)]
c_data[, category_x := 1 + (category_order - 1) * 1.25]
c_axis <- categories
stopifnot(!any(grepl("\n", c_axis, fixed = TRUE)))
c_data[, percent_label := ifelse(n_KOs > 0L,
  sprintf("%.1f", proportion_pct), "")]
facet_caps <- data.table(set = factor(sets, levels = sets),
                         category_x = 1,
                         axis_top = c(25, 25, 25, 12, 12))
stopifnot(all(c_data[, max(proportion_pct), by = set]$V1 <=
              facet_caps$axis_top))
bar_col <- c("Animal food > Herbivores" = ab_pooled_col[["Animal food higher"]],
  "Herbivores > Animal food" = ab_pooled_col[["Herbivores higher"]],
  ab_col)
set_strip <- c("Western tarsier" = "Western tarsier",
  "Omnivores" = "Omnivores",
  "Tarsier and omnivores" = "Tarsier and omnivores",
  "Animal food > Herbivores" = "Animal-inclusive",
  "Herbivores > Animal food" = "Plant-dominated")
facet_labels <- data.table(
  set = factor(c(sets[1], sets[1], sets[-1]), levels = sets),
  label = c("Tarsier and", "omnivores", unname(set_strip[sets[-1]])),
  label_x = -2.15,
  label_y = c(19.5, 8.5, 14, 14, 6.7, 6.7))
p_c <- ggplot(c_data, aes(category_x, proportion_pct, fill = set)) +
  geom_blank(data = facet_caps, aes(x = category_x, y = axis_top),
             inherit.aes = FALSE) +
  geom_hline(data = data.table(set = factor(sets[c(1, 2, 4)], levels = sets)),
             aes(yintercept = 0), inherit.aes = FALSE, colour = "#CDD4DB",
             linetype = "dashed", linewidth = .22) +
  geom_hline(data = data.table(set = factor(sets[3], levels = sets)),
             aes(yintercept = 0), inherit.aes = FALSE, colour = "#5B6065",
             linetype = "solid", linewidth = .25) +
  geom_hline(data = data.table(set = factor(sets[5], levels = sets)),
             aes(yintercept = 0), inherit.aes = FALSE, colour = "#222222",
             linetype = "solid", linewidth = .28) +
  geom_col(width = .82, show.legend = FALSE) +
  geom_text(data = facet_labels,
            aes(x = label_x, y = label_y, label = label),
            inherit.aes = FALSE, family = style$font,
            fontface = "bold", size = 1.76, hjust = 0,
            colour = "#222222") +
  geom_text(aes(y = proportion_pct + .45, label = percent_label),
            family = style$font, size = 1.6, colour = "#30343A",
            vjust = 0, show.legend = FALSE) +
  scale_fill_manual(values = bar_col, breaks = sets, guide = "none") +
  scale_x_continuous(breaks = 1 + (seq_along(categories) - 1) * 1.25,
                     labels = unname(c_axis),
                     expand = expansion(add = c(.5, .45))) +
  scale_y_continuous(breaks = c(0, 10, 20),
                     limits = c(0, NA),
                     expand = expansion(mult = c(0, .12))) +
  facet_grid(rows = vars(set), scales = "free_y",
             labeller = labeller(set = as_labeller(set_strip))) +
  ggh4x::facetted_pos_scales(y = lapply(seq_len(3), function(i)
    scale_y_continuous(breaks = c(0, 20), limits = c(0, NA),
                       expand = expansion(mult = c(0, .12))))) +
  labs(x = NULL, y = "Proportion of KOs (%)", tag = "b") +
  theme_pub() +
  theme(axis.text.x = element_text(size = 5, family = style$font,
                                   angle = 15, hjust = 1, vjust = 1),
        axis.text.y = element_text(size = 5, family = style$font),
        axis.title.y = element_text(size = 6.5, family = style$font),
        panel.grid = element_blank(),
        axis.line.x = element_blank(),
        strip.text.y.right = element_blank(),
        strip.background = element_blank(),
        panel.spacing.y = grid::unit(.6, "mm"),
        plot.tag.position = c(-.02, .98),
        plot.margin = margin(2, 3, 2, 3, "pt"))

# Give the three pairwise rows and the two pooled rows equal total panel height.
# Changing gtable panel heights leaves each facet's y values and tick breaks intact.
balance_b_blocks <- function(plot) {
  gt <- ggplot2::ggplotGrob(plot)
  panel_rows <- unique(gt$layout$t[grepl("^panel-", gt$layout$name)])
  stopifnot(length(panel_rows) == 5L)
  gt$heights[panel_rows] <- grid::unit(c(1, 1, 1, 1.5, 1.5), "null")
  gt
}
p_c_balanced <- balance_b_blocks(p_c)
# Narrow the main b panel from the left to enlarge the gap from panel a;
# the right edge and the main-figure canvas stay fixed.
b_width_fraction <- 1.08
p_c_balanced_wide <- grid::grobTree(
  p_c_balanced,
  vp = grid::viewport(x = 1, y = 0.5, width = b_width_fraction,
                      height = 1, just = c("right", "center"), clip = "off"))

# c: 25 selected KOs; means are log1p-transformed before species averaging.
d <- fread(file.path(out, "Figure4c_25_KO_heatmap_source.csv"))
candidates <- fread(file.path(out, "Figure4c_25_KO_candidate_manifest.csv"))
species <- read_source("panel_d_species_tree_order_and_diet.csv")
stopifnot(nrow(d) == 800L, nrow(candidates) == 25L,
          nrow(species) == 32L, identical(species$tree_order, 1:32))
theme_plot_order <- c(
  "Chitin utilization", "Protein and amino acids",
  "Glycosaminoglycan utilization", "Lipids and steroids",
  "Heme and iron", "Fermentation metabolism",
  "Oxalate metabolism", "Starch utilization", "Plant cell wall utilization")
candidates[, plot_theme_order := match(theme, theme_plot_order)]
stopifnot(!anyNA(candidates$plot_theme_order))
setorder(candidates, plot_theme_order, in_theme_order)
candidates[, row_order := seq_len(.N)]
candidates[, theme_index := match(theme, unique(theme))]
candidates[, broad_index := match(broad_theme, unique(broad_theme))]
candidates[, group_start := !duplicated(theme)]
candidates[, broad_start := !duplicated(broad_theme)]
candidates[, row_y := 26 - row_order - .30 * (theme_index - 1) -
             1.10 * (broad_index - 1)]
compact_names <- c(
  K21713 = "Chitin LPMO AA10", K17329 = "Chitobiose-binding protein",
  K03478 = "Chitin disaccharide deacetylase",
  K02803 = "GlcNAc PTS EIIB", K23121 = "Hydroxyproline dehydratase",
  K12658 = "4-Hyp epimerase", K22549 = "D-Hyp dehydrogenase",
  K21062 = "Pyrroline deaminase", K19050 = "Heparin lyase",
  K20025 = "HIC-CoA dehydratase", K01047 = "Phospholipase A2",
  K22419 = "Steroid 5β-reductase",
  K12545 = "Heme uptake HasA", K22336 = "Bacterioferritin B",
  K03895 = "Aerobactin synthase", K21480 = "Heme oxygenase",
  K20628 = "Expansin", K18702 = "CoA:oxalate CoA-transferase",
  K01181 = "Endo-xylanase", K01208 = "Maltogenic alpha-amylase",
  K01728 = "Pectate lyase", K00702 = "Cellobiose phosphorylase",
  K19697 = "Propionate kinase", K00929 = "Butyrate kinase",
  K00625 = "Phosphate acetyltransferase")
candidates[, plot_name := unname(compact_names[KO])]
stopifnot(!anyNA(candidates$plot_name))
theme_short <- c(
  "Chitin utilization" = "Chitin utilization",
  "Protein and amino acids" = "Protein and amino acid\nmetabolism",
  "Glycosaminoglycan utilization" = "Glycosaminoglycans",
  "Lipids and steroids" = "Lipid and steroid\nmetabolism",
  "Heme and iron" = "Heme and iron\nhomeostasis",
  "Plant cell wall utilization" = "Plant cell wall\ndegradation",
  "Oxalate metabolism" = "Oxalate metabolism",
  "Starch utilization" = "Starch utilization",
  "Fermentation metabolism" = "Fermentation")
candidates[, theme_display := unname(theme_short[theme])]
candidates[, broad_display := fcase(
  broad_theme == "Animal food-related functions", "Animal food-associated functions",
  broad_theme == "Plant food-related functions", "Plant-associated functions",
  default = "Microbial energy metabolism")]
stopifnot(!anyNA(candidates$theme_display))
theme_labels <- candidates[group_start == TRUE,
  .(row_y, theme_display)]
theme_labels[, `:=`(
  first_line = sub("\n.*$", "", theme_display),
  second_line = ifelse(grepl("\n", theme_display, fixed = TRUE),
    sub("^[^\n]*\n", "", theme_display), ""))]
d <- merge(d, candidates[, .(KO, row_y)], by = "KO", sort = FALSE)
# The standard and no-strips versions share one species coordinate transform.
heatmap_spacing <- style$heatmap_spacing
heatmap_origin <- style$heatmap_origin
species_x <- function(index) heatmap_origin + heatmap_spacing * index
d[, species_order := species_x(species_order)]
top_y <- max(candidates$row_y)
diet_y <- top_y + 1.35
tree_base_y <- top_y + 2.5
diet_strip <- species[, .(x = species_x(tree_order), y = diet_y, diet_group)]
pooled_strip <- candidates[, .(x = species_x(33.0), row_y, binary_status)]
pairwise_strip <- candidates[, .(x = species_x(34.0), row_y, pairwise_status)]

# Rectangular phylogeny with species tips matched to the heatmap columns.
tree_file <- file.path(root, "data/meta/Primates_32_species_pruned.nwk")
tree <- read.tree(tree_file)
stopifnot(setequal(tree$tip.label, species$host_species))
ntip <- Ntip(tree)
depth <- node.depth.edgelength(tree)
xnode <- rep(NA_real_, ntip + tree$Nnode)
xnode[seq_len(ntip)] <- match(tree$tip.label, species$host_species)
children <- split(tree$edge[, 2], tree$edge[, 1])
getx <- function(node) {
  if (!is.na(xnode[node])) return(xnode[node])
  xnode[node] <<- mean(vapply(children[[as.character(node)]],
                              getx, numeric(1)))
  xnode[node]
}
root_node <- setdiff(tree$edge[, 1], tree$edge[, 2])
stopifnot(length(root_node) == 1L)
invisible(getx(root_node))
ynode <- tree_base_y + 3.0 * (max(depth[seq_len(ntip)]) - depth) /
  max(depth[seq_len(ntip)])
tree_segments <- rbindlist(lapply(seq_len(nrow(tree$edge)), function(i) {
  parent <- tree$edge[i, 1]; child <- tree$edge[i, 2]
  rbind(data.table(x = xnode[parent], xend = xnode[child],
                   y = ynode[parent], yend = ynode[parent]),
        data.table(x = xnode[child], xend = xnode[child],
                   y = ynode[parent], yend = ynode[child]))
}))
tree_segments[, `:=`(x = species_x(x), xend = species_x(xend))]
species_labels_full <- paste0(substr(sub("_.*", "", species$host_species), 1, 1),
                              ". ", sub("^[^_]+_", "", species$host_species))
species_labels <- species_labels_full
stopifnot(!anyDuplicated(species_labels), !anyDuplicated(species_labels_full))
fwrite(data.table(species_order = species$tree_order,
                  species_label = species_labels_full,
                  plot_label = species_labels,
                  host_species = species$host_species),
       file.path(out, "Figure4c_species_label_key.csv"))
species_labels <- paste0("<i>", species_labels, "</i>")
species_labels[species$host_species == "Cephalopachus_bancanus"] <-
  paste0("<span style='color:", style$focal,
         "'><b><i>C. bancanus</i></b></span>")
names(species_labels) <- species$tree_order
c_text_size <- 1.65 * font_scale
c_theme_size <- c_text_size
c_broad_size <- 1.8 * font_scale
c_annotation_layers <- if (isTRUE(style$show_c_right_strips)) list(
  ggnewscale::new_scale_fill(),
  geom_tile(data = pooled_strip, aes(x, row_y, fill = binary_status),
            width = .52, height = .86),
  scale_fill_manual(values = c(pooled_col,
    "Not significant" = "#D3D6DA"),
    name = "Pooled contrast",
    breaks = c("Animal food higher", "Herbivores higher",
               "Not significant"),
    labels = c("Animal food > herbivores", "Herbivores > animal food",
               "Not significant"), guide = "none"),
  ggnewscale::new_scale_fill(),
  geom_tile(data = pairwise_strip, aes(x, row_y, fill = pairwise_status),
            width = .52, height = .86),
  scale_fill_manual(values = c(set_col,
    "Western tarsier > Omnivores > Herbivores" = style$focal,
    "Omnivores > Herbivores" = style$omnivore,
    "Herbivores > Omnivores" = style$herbivore,
    "Western tarsier > Herbivores" = style$focal,
    "Herbivores > Western tarsier" = style$herbivore,
    "Western tarsier > Omnivores" = style$focal,
    "Omnivores > Western tarsier" = style$omnivore,
    "Other KOs" = "#D3D6DA"),
    name = "Pairwise pattern",
    breaks = c(names(set_col), "Other KOs"),
    labels = c("Western tarsier", "Omnivores", "Herbivores",
               "Western tarsier and omnivores", "Other KOs"), guide = "none")
) else list()
p_d <- ggplot() +
  geom_text(data = candidates[broad_start == TRUE],
    aes(x = -26.0, y = row_y + 1.25, label = broad_display),
    colour = "#24272B", hjust = 0, family = style$font,
    fontface = "bold", size = c_broad_size, show.legend = FALSE) +
  geom_text(data = theme_labels,
    aes(x = -26.0, y = row_y, label = first_line),
    colour = "#383D43",
    hjust = 0, family = style$font, fontface = "plain", size = c_theme_size,
    show.legend = FALSE) +
  geom_text(data = theme_labels[nzchar(second_line)],
    aes(x = -26.0, y = row_y - .82, label = second_line),
    colour = "#383D43",
    hjust = 0, family = style$font, fontface = "plain", size = c_theme_size,
    show.legend = FALSE) +
  geom_text(data = candidates, aes(x = -15.5, y = row_y, label = KO),
            hjust = 0, family = style$font, size = c_text_size,
            colour = "#252525") +
  geom_text(data = candidates[KO != "K22419"],
            aes(x = -11.3, y = row_y, label = plot_name),
            hjust = 0, family = style$font, size = c_text_size,
            colour = "#252525") +
  geom_text(data = candidates[KO == "K22419"],
            aes(x = -11.3, y = row_y),
            label = "Steroid~5*beta*'-reductase'", parse = TRUE,
            hjust = 0, family = style$font, size = c_text_size,
            colour = "#252525") +
  geom_tile(data = diet_strip, aes(x, y, fill = diet_group),
            width = .94 * heatmap_spacing, height = .58) +
  scale_fill_manual(values = diet_col, name = "Host diet",
    breaks = names(diet_col), guide = "none") +
  c_annotation_layers +
  ggnewscale::new_scale_fill() +
  geom_tile(data = d, aes(species_order, row_y, fill = row_Z),
            width = .94 * heatmap_spacing, height = .86) +
  scale_fill_gradient2(low = "#3F6F9D", mid = "#F6F3EF",
    high = "#C4524E", midpoint = 0,
    limits = c(-style$z_cap, style$z_cap),
    oob = scales::squish, breaks = c(-3, 0, 3),
    name = "Functional potential (Z-score)",
    guide = "none") +
  geom_segment(data = tree_segments, aes(x, y, xend = xend, yend = yend),
               linewidth = .28, colour = "#55585B") +
  scale_x_continuous(breaks = species_x(species$tree_order),
    labels = species_labels, expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = style$heatmap_xlim, clip = "off", expand = FALSE) +
  scale_y_continuous(limits = c(min(candidates$row_y) - .5,
                                tree_base_y + 3.15),
    expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = NULL, tag = "c") +
  theme_pub() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
    plot.tag.position = c(0, 1.025),
    axis.text.x = ggtext::element_markdown(size = 5.3,
      angle = style$species_label_angle, hjust = 1, vjust = 1,
      margin = margin(t = 0, unit = "pt")),
    axis.text.y = element_blank(),
    axis.title.x = element_blank(),
    legend.position = "none")

# Compact comparison legend sits between a/b and c; host diet sits below c.
comparison_items <- list()
comparison_text <- function(x, y, label, bold = FALSE) {
  comparison_items[[length(comparison_items) + 1L]] <<- grid::textGrob(
    label, x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
    just = "left", gp = grid::gpar(fontfamily = style$font,
      fontsize = 6.3,
      fontface = if (bold) "bold" else "plain", col = "#30343A"))
}
comparison_point <- function(x, y, pch, colour, fill) {
  glyph_scale <- switch(as.character(pch),
    "24" = 32 / 42, "22" = 32 / 28, "23" = 32 / 40, "21" = 1)
  comparison_items[[length(comparison_items) + 1L]] <<- grid::pointsGrob(
    x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
    pch = pch, size = grid::unit(1.85 * glyph_scale, "mm"),
    gp = grid::gpar(col = colour, fill = fill, lwd = .8))
}
comparison_rows <- list(
  list(
    list("Western tarsier", 24, ab_col[["Western tarsier"]],
         ab_col[["Western tarsier"]]),
    list("Omnivores", 22, ab_col[["Omnivores"]], ab_col[["Omnivores"]]),
    list("Tarsier and omnivores", 23,
         ab_col[["Tarsier and omnivores"]],
         ab_col[["Tarsier and omnivores"]]),
    list("Animal-inclusive", 21,
         ab_pooled_col[["Animal food higher"]],
         ab_pooled_col[["Animal food higher"]]),
    list("Plant-dominated", 21,
         ab_pooled_col[["Herbivores higher"]],
         ab_pooled_col[["Herbivores higher"]])))
comparison_font <- grid::gpar(fontfamily = style$font,
                              fontsize = 6.3)
comparison_width <- function(label) grid::convertWidth(
  grid::grobWidth(grid::textGrob(label, gp = comparison_font)),
  "mm", valueOnly = TRUE)
symbol_mm <- 1.85
symbol_text_gap_mm <- 1.1
item_gap_mm <- 4.0
grDevices::pdf(file = NULL, width = style$width_mm / 25.4,
               height = style$height_mm / 25.4, family = style$font)
row_widths <- lapply(comparison_rows, function(entries) vapply(entries,
  function(z) symbol_mm + symbol_text_gap_mm + comparison_width(z[[1]]),
  numeric(1)))
grDevices::dev.off()
for (row_i in seq_along(comparison_rows)) {
  entries <- comparison_rows[[row_i]]
  widths <- row_widths[[row_i]]
  total_width <- sum(widths) + (length(entries) - 1L) * item_gap_mm
  legend_x <- (style$width_mm - total_width) / 2
  legend_y <- 3.0
  for (i in seq_along(entries)) {
    item <- entries[[i]]
    comparison_point(legend_x + symbol_mm / 2, legend_y,
                     item[[2]], item[[3]], item[[4]])
    comparison_text(legend_x + symbol_mm + symbol_text_gap_mm,
                    legend_y, item[[1]])
    legend_x <- legend_x + widths[i]
    if (i < length(entries)) legend_x <- legend_x + item_gap_mm
  }
}
comparison_legend <- do.call(grid::grobTree, comparison_items)

bottom_items <- list()
bottom_text <- function(x, y, label, bold = FALSE, just = "left",
                        size_pt = 5.2 * font_scale) {
  bottom_items[[length(bottom_items) + 1L]] <<- grid::textGrob(
    label, x = grid::unit(x, "mm"), y = grid::unit(y, "mm"),
    just = just, gp = grid::gpar(fontfamily = style$font,
      fontsize = size_pt,
      fontface = if (bold) "bold" else "plain", col = "#30343A"))
}
host_entries <- list(
  c("Insectivores", diet_col[["Western tarsier"]]),
  c("Omnivores", diet_col[["Omnivores"]]),
  c("Folivores", diet_col[["Folivores"]]),
  c("Frugivores", diet_col[["Frugivores"]]),
  c("Other herbivores", diet_col[["Other herbivores"]]))
host_font <- grid::gpar(fontfamily = style$font, fontsize = 6.3)
host_title_font <- grid::gpar(fontfamily = style$font, fontsize = 6.3,
                              fontface = "bold")
measure_host <- function(label, gp) grid::convertWidth(
  grid::grobWidth(grid::textGrob(label, gp = gp)), "mm", valueOnly = TRUE)
grDevices::pdf(file = NULL, width = style$width_mm / 25.4,
               height = style$height_mm / 25.4, family = style$font)
host_title_width <- measure_host("Host diet", host_title_font)
host_label_widths <- vapply(host_entries, function(x)
  measure_host(x[1], host_font), numeric(1))
grDevices::dev.off()
host_symbol_mm <- 1.9
host_symbol_text_gap_mm <- 1.1
host_item_gap_mm <- 1.8
host_title_gap_mm <- 3.2
host_item_widths <- host_symbol_mm + host_symbol_text_gap_mm +
  host_label_widths
host_total_width <- host_title_width + host_title_gap_mm +
  sum(host_item_widths) + 4 * host_item_gap_mm
z_title <- "Functional potential (Z-score)"
z_title_width <- measure_host(z_title, host_title_font)
z_group_gap_mm <- 6
z_title_bar_gap_mm <- 3
z_bar_width_mm <- 27
bottom_total_width <- host_total_width + z_group_gap_mm +
  z_title_width + z_title_bar_gap_mm + z_bar_width_mm
host_x <- (style$width_mm - bottom_total_width) / 2
bottom_text(host_x, 4.8, "Host diet", TRUE, size_pt = 6.3)
host_x <- host_x + host_title_width + host_title_gap_mm
for (i in seq_along(host_entries)) {
  key <- host_entries[[i]]
  bottom_items[[length(bottom_items) + 1L]] <- grid::rectGrob(
    x = grid::unit(host_x + host_symbol_mm / 2, "mm"),
    y = grid::unit(4.8, "mm"),
    width = grid::unit(host_symbol_mm, "mm"),
    height = grid::unit(host_symbol_mm, "mm"),
    gp = grid::gpar(col = NA, fill = key[2]))
  bottom_text(host_x + host_symbol_mm + host_symbol_text_gap_mm,
              4.8, key[1], size_pt = 6.3)
  host_x <- host_x + host_item_widths[i]
  if (i < length(host_entries)) host_x <- host_x + host_item_gap_mm
}
z_title_x <- (style$width_mm - bottom_total_width) / 2 +
  host_total_width + z_group_gap_mm
z_bar_x <- z_title_x + z_title_width + z_title_bar_gap_mm
bottom_text(z_title_x, 4.8, z_title, TRUE, size_pt = 6.3)
z_cols <- grDevices::colorRampPalette(c("#3F6F9D", "#F6F3EF",
                                        "#C4524E"))(12)
for (i in seq_along(z_cols)) {
  bottom_items[[length(bottom_items) + 1L]] <- grid::rectGrob(
    x = grid::unit(z_bar_x + (i - .5) * z_bar_width_mm / 12, "mm"),
    y = grid::unit(4.8, "mm"),
    width = grid::unit(z_bar_width_mm / 12 + .01, "mm"),
    height = grid::unit(2.2, "mm"),
    gp = grid::gpar(col = NA, fill = z_cols[i]))
}
for (tick in list(c(z_bar_x, "-3"),
                  c(z_bar_x + z_bar_width_mm / 2, "0"),
                  c(z_bar_x + z_bar_width_mm, "3")))
  bottom_text(as.numeric(tick[1]), 1.5, tick[2],
              just = "centre", size_pt = 5.3)
bottom_legend <- do.call(grid::grobTree, bottom_items)

panel_design <- paste0(
  paste0(c(rep("A", 7), rep("B", 13)), collapse = ""), "\n",
  paste(rep("L", 20), collapse = ""), "\n",
  paste(rep("C", 20), collapse = ""), "\n",
  paste(rep("H", 20), collapse = ""))
p_b_main <- p_b + theme(
  plot.margin = margin(16, 80, -22, -50, "pt"),
  plot.tag.position = c(0, 1.075))
figure4 <- p_b_main + wrap_elements(full = p_c_balanced_wide) + p_d +
  wrap_elements(full = bottom_legend) +
  wrap_elements(full = comparison_legend) +
  plot_layout(design = panel_design,
              heights = c(style$middle_mm, style$legend_mm,
                          style$bottom_mm, style$host_legend_mm))

source(file.path(root, "script/figure5/panel_alignment_compat.R"))
alignment_stem <- file.path(fig_dir,
  paste0("Figure5_main", getOption("figure4.output_suffix", "")))
require_patchwork_panel_alignment(
  figure4,
  manifest_path = paste0(alignment_stem, ".alignment-layout.json"),
  report_path = paste0(alignment_stem, ".alignment.json"),
  overlay_svg = paste0(alignment_stem, ".alignment.svg"),
  width_in = style$width_mm / 25.4,
  height_in = style$height_mm / 25.4,
  panel_ids = c("a", "b", "comparison_legend", "c", "host_legend"),
  row_groups = list(c("a", "b")),
  exemptions = list(
    list(panels = c("a", "b"), checks = "panel-width",
      reason = "The scatterplot and KEGG bars intentionally use unequal grid spans."),
    list(panels = c("comparison_legend", "host_legend"),
      checks = "vertical-gutter",
      reason = "The two legend bands have intentionally different spacing from the quantitative panels.")),
  audit_script = file.path(root, "script/figure5/audit_panel_alignment.py"),
  python = Sys.which("python3"), strict = TRUE)

save_r <- function(plot, stem, width_mm, height_mm) {
  w <- width_mm / 25.4; h <- height_mm / 25.4
  for (format in c("pdf", "svg", "png")) {
    device <- switch(format, pdf = grDevices::cairo_pdf,
                     svg = svglite::svglite, png = ragg::agg_png)
    ggplot2::ggsave(paste0(stem, ".", format), plot = plot, device = device,
                    width = w, height = h, units = "in", dpi = 300,
                    bg = "white")
  }
}
output_suffix <- getOption("figure4.output_suffix", "")
stopifnot(is.character(output_suffix), length(output_suffix) == 1L,
          grepl("^$|^_[A-Za-z0-9_]+$", output_suffix))
save_r(p_b, file.path(fig_dir, paste0("Figure5a_KO_two_contrast_plot", output_suffix)),
       style$width_mm * .30, style$middle_mm)
p_c_standalone <- p_c + labs(tag = NULL) +
  theme(plot.margin = margin(8, 3, 2, 8, "pt"))
save_r(balance_b_blocks(p_c_standalone), file.path(fig_dir, paste0("Figure5b_12_KEGG_Level2_proportions", output_suffix)),
       style$width_mm * .70, style$middle_mm)
p_d_standalone <- p_d + theme(plot.margin = margin(3, 3, 5, 30, "pt"))
save_r(p_d_standalone,
       file.path(fig_dir, paste0("Figure5c_25_KO_32_species_heatmap", output_suffix)),
       style$width_mm, 118)
save_r(figure4, file.path(fig_dir, paste0("Figure5_main", output_suffix)),
       style$width_mm, style$height_mm)
# Raster-PDF companion for readers who prefer the PNG rendering. The main
# Figure5_main.pdf above remains the editable vector version.
grDevices::pdf(file.path(fig_dir, paste0("Figure5_main", output_suffix,
                                       "_PNG_appearance.pdf")),
               width = style$width_mm / 25.4,
               height = style$height_mm / 25.4,
               family = style$font, useDingbats = FALSE, bg = "white")
grid::grid.raster(png::readPNG(file.path(fig_dir,
  paste0("Figure5_main", output_suffix, ".png"))),
                  width = grid::unit(1, "npc"),
                  height = grid::unit(1, "npc"), interpolate = FALSE)
grDevices::dev.off()
if (!isTRUE(getOption("figure4.preserve_manual_main", TRUE))) {
  for (ext in c(".pdf", ".svg", ".png")) {
    from <- file.path(fig_dir, paste0("Figure5_main", output_suffix, ext))
    to <- file.path(fig_dir, paste0("Figure5_main", ext))
    stopifnot(file.copy(from, to, overwrite = TRUE))
  }
}
for (stem in c("Figure5a_KO_two_contrast_plot",
               "Figure5b_12_KEGG_Level2_proportions")) {
  for (ext in c(".pdf", ".svg", ".png")) {
    from <- file.path(fig_dir, paste0(stem, output_suffix, ext))
    to <- file.path(fig_dir, paste0(stem, ext))
    stopifnot(file.copy(from, to, overwrite = TRUE))
  }
}
if (!isTRUE(getOption("figure4.preserve_manual_main", TRUE))) {
  stopifnot(file.copy(
    file.path(fig_dir, paste0("Figure5_main", output_suffix,
                              "_PNG_appearance.pdf")),
    file.path(fig_dir, "Figure5_main_PNG_appearance.pdf"),
    overwrite = TRUE))
}
message("Unadjusted Figure 5 main figure exported to ", fig_dir)
