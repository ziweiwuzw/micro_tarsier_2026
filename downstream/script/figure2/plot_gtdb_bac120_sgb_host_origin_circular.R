# Source this file in R/RStudio to draw the GTDB-Tk bac120 SGB phylogeny.
# Host annotations describe the source of each SGB's representative MAG.
find_this_script <- function() {
  source_files <- vapply(sys.frames(), function(frame) {
    if (!exists("ofile", envir = frame, inherits = FALSE)) return(NA_character_)
    value <- get("ofile", envir = frame, inherits = FALSE)
    if (is.character(value) && length(value) == 1L) value else NA_character_
  }, character(1))
  source_files <- source_files[!is.na(source_files)]
  if (length(source_files)) return(normalizePath(tail(source_files, 1L)))
  file_args <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_args))
    return(normalizePath(sub("^--file=", "", file_args[1L])))
  stop("Source this script or run it with Rscript so its project root can be found")
}
project_root <- normalizePath(file.path(dirname(find_this_script()), "../.."))

# EDIT FIGURE SETTINGS HERE. The palette is in data/meta/host_species_colour_mapping.tsv.
gtdb_tree_config <- list(
  input_root = project_root,
  metadata = file.path(project_root, "data/meta/analysis_metadata.tsv"),
  species_colours = file.path(project_root, "data/meta/host_species_colour_mapping.tsv"),
  marker_table = file.path(project_root, "data/figure2/inputs/gtdb_bac120_marked_sgbs.tsv"),
  output = file.path(project_root, "Figure2/figure2_supplement"),
  derived = file.path(project_root, "data/figure2/derived/gtdb_bac120"),
  plot_width_in = 17.5,
  plot_height_in = 10.3,
  legend_title_pt = 17,
  legend_text_pt = 15.5,
  tree_branch_colour = "#9BA3AD",
  tree_branch_size = 0.17,
  guide_linewidth = 0.24,
  host_ring_offset = 0.012,
  host_ring_pwidth = 0.040,
  host_ring_width = 0.052,
  diet_ring_offset = 0.006,
  diet_ring_pwidth = 0.075,
  diet_ring_width = 0.095,
  marker_size = 1.55 / 9,
  marker_ring_separation = 0.015,
  badge_size = 0.70,
  badge_text_size = 0.40,
  badge_radial_step = 0.015,
  badge_cluster_gap_tips = 30L,
  legend_badge_diameter_mm = 3.0,
  legend_badge_text_pt = 7.0,
  marker_colours = c("Literature evidence" = "#111111",
                     "Western tarsier" = "#C132A2"),
  diet_palette = c("Folivore" = "#00A087", "Frugivore" = "#8491B4FF",
                   "Insectivore" = "#E64B35", "Omnivore" = "#3C5488FF",
                   "Other herbivores" = "#7E6148")
)

required <- c("data.table", "ape", "phangorn", "ggplot2", "ggtree",
              "ggtreeExtra", "ggnewscale", "svglite", "ragg")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing R packages: ", paste(missing, collapse = ", "))
library(ggplot2)
library(ggtree)

root <- normalizePath(gtdb_tree_config$input_root, mustWork = TRUE)
out <- gtdb_tree_config$output
derived <- gtdb_tree_config$derived
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dir.create(derived, recursive = TRUE, showWarnings = FALSE)
read_tsv <- function(path) data.table::fread(file = path, check.names = FALSE)
write_tsv <- function(x, name) data.table::fwrite(x, file.path(derived, name), sep = "\t")

tree_path <- file.path(root, "data/meta/gtdbtk_bac120.unrooted.tree")
reps_path <- file.path(root, "data/meta/sgb_representatives.tsv")
taxonomy_path <- file.path(root, "data/meta/sgb_taxonomy_gtdbtk.tsv")
inclusion_path <- file.path(root, "data/meta/sgb_tree_inclusion.tsv")
tree_unrooted <- ape::read.tree(tree_path)
reps <- read_tsv(reps_path)
taxonomy <- read_tsv(taxonomy_path)
inclusion <- read_tsv(inclusion_path)
metadata <- read_tsv(gtdb_tree_config$metadata)
species_colours_table <- read_tsv(gtdb_tree_config$species_colours)

stopifnot(!ape::is.rooted(tree_unrooted),
          all(tree_unrooted$edge.length > 0),
          !anyDuplicated(tree_unrooted$tip.label),
          !anyDuplicated(reps$sgb_id),
          !anyDuplicated(taxonomy$sgb_id),
          !anyDuplicated(species_colours_table$host_species))
if (!all(tree_unrooted$tip.label %in% reps$sgb_id) ||
    !all(tree_unrooted$tip.label %in% taxonomy$sgb_id))
  stop("Some GTDB tree tips lack SGB representative or taxonomy records")
if (!all(tree_unrooted$tip.label %in%
         inclusion$sgb_id[inclusion$marker_set == "bac120" &
                          inclusion$status == "IN_MSA"]))
  stop("A tree tip lacks bac120 inclusion status")

# A circular display needs a root; midpoint rooting changes the display root,
# not the unrooted GTDB-Tk split structure or branch lengths.
tree <- phangorn::midpoint(tree_unrooted)
ape::write.tree(tree, file.path(derived, "gtdb_bac120_sgb_midpoint_rooted.nwk"))

tip_info <- as.data.frame(read_tsv(file.path(derived,"bac120_sgb_representative_host_annotations.tsv")))
tip_info <- tip_info[match(tree$tip.label,tip_info$sgb_id),]
stopifnot(!anyNA(tip_info$sgb_id))
species_palette_all <- setNames(species_colours_table$colour,
                                species_colours_table$host_species)
species_levels <- sort(unique(tip_info$host_species))
if (!all(species_levels %in% names(species_palette_all)))
  stop("A representative host species has no established colour")
species_palette <- species_palette_all[species_levels]
diet_palette <- gtdb_tree_config$diet_palette
if (!all(tip_info$diet_group %in% names(diet_palette)))
  stop("A representative host has no established diet colour")

marker_spec <- read_tsv(gtdb_tree_config$marker_table)
required_marker_cols <- c("sgb_id", "marker_group", "expected_gtdb_species",
                          "display_species", "expected_host_species",
                          "tarsier_point", "evidence_reference")
if (!all(required_marker_cols %in% names(marker_spec)) ||
    nrow(marker_spec) != 9L || anyDuplicated(marker_spec$sgb_id) ||
    sum(marker_spec$marker_group == "Literature evidence") != 7L ||
    sum(marker_spec$marker_group == "Western tarsier") != 2L ||
    !is.logical(marker_spec$tarsier_point) ||
    anyNA(marker_spec$tarsier_point) ||
    sum(marker_spec$tarsier_point) != 3L ||
    !all(marker_spec$expected_host_species[marker_spec$tarsier_point] ==
         "Cephalopachus_bancanus") ||
    !all(marker_spec$tarsier_point[marker_spec$marker_group ==
                                   "Western tarsier"]))
  stop("The nine-row marker input table is incomplete or has duplicate SGBs")
target_ids <- marker_spec$sgb_id[marker_spec$marker_group == "Literature evidence"]
target_names <- marker_spec$expected_gtdb_species[
  marker_spec$marker_group == "Literature evidence"]
if (!all(target_ids %in% tree$tip.label))
  stop("A target with species-level chitinase evidence is missing from the bac120 tree")
targets <- tip_info[match(target_ids, tip_info$sgb_id), ]
if (!identical(sub("^s__", "", targets$gtdb_species), target_names))
  stop("Target GTDB species annotations do not match the supplied names")
write_tsv(targets[, c("sgb_id", "gtdb_species", "representative_mag",
                      "host_species", "diet_group")],
          "species_level_chitin_evidence_sgbs.tsv")
western_ids <- marker_spec$sgb_id[marker_spec$marker_group == "Western tarsier"]
western_names <- marker_spec$expected_gtdb_species[
  marker_spec$marker_group == "Western tarsier"]
western <- tip_info[match(western_ids, tip_info$sgb_id), ]
if (anyNA(western$sgb_id) ||
    !all(western$host_species == "Cephalopachus_bancanus") ||
    !identical(sub("^s__", "", western$gtdb_species), western_names))
  stop("Western tarsier SGB mapping differs from the checked tree annotations")
marked <- tip_info[match(marker_spec$sgb_id, tip_info$sgb_id), ]
if (anyNA(marked$sgb_id) ||
    !identical(sub("^s__", "", marked$gtdb_species),
               marker_spec$expected_gtdb_species) ||
    !identical(marked$host_species, marker_spec$expected_host_species))
  stop("Marker input does not match the GTDB tree or representative MAGs")
marked$species_level_chitin_evidence <- marked$sgb_id %in% target_ids
marked$western_tarsier_marker <- marker_spec$tarsier_point
marked$marker_group <- marker_spec$marker_group
marked$marker_group <- factor(marked$marker_group,
                              levels = c("Literature evidence", "Western tarsier"))
marked$display_species <- marker_spec$display_species
marked$badge_number <- NA_integer_
marked$badge_number[marked$marker_group == "Literature evidence"] <-
  seq_len(length(target_ids))
marked$marker_label <- paste0(
  ifelse(marked$marker_group == "Literature evidence",
         "Chitin: ", "Tarsier: "),
  marked$sgb_id, "  ", marked$display_species)
marked$marker_label <- factor(marked$marker_label,
                              levels = marked$marker_label)
marker_key_ids <- setNames(seq_len(nrow(marked)),
                           levels(marked$marker_label))
marker_colours <- gtdb_tree_config$marker_colours
draw_numbered_marker_key <- function(data, params, size) {
  key_id <- as.integer(data$shape)
  radius <- grid::unit(gtdb_tree_config$legend_badge_diameter_mm / 2,
                       "mm")
  if (key_id <= length(target_ids)) {
    key <- grid::grobTree(
      grid::pointsGrob(x = 0.14, y = 0.5, pch = 18,
                       size = grid::unit(gtdb_tree_config$legend_badge_diameter_mm, "mm"),
                       gp = grid::gpar(col = "#111111")),
      grid::circleGrob(x = 0.51, y = 0.5, r = radius,
                       gp = grid::gpar(fill = "white", col = "#111111",
                                       lwd = 0.65)),
      grid::textGrob(as.character(key_id), x = 0.51, y = 0.5,
                     gp = grid::gpar(col = "#111111", fontfamily = "Helvetica",
                                     fontface = "bold",
                                     fontsize = gtdb_tree_config$legend_badge_text_pt)))
    if (marked$western_tarsier_marker[key_id])
      key <- grid::grobTree(
        key,
        grid::circleGrob(x = 0.86, y = 0.5,
          r = grid::unit(gtdb_tree_config$legend_badge_diameter_mm / 2,
                         "mm"),
          gp = grid::gpar(fill = marker_colours[["Western tarsier"]],
                          col = NA)))
    key
  } else {
    grid::circleGrob(x = 0.5, y = 0.5, r = radius,
                     gp = grid::gpar(fill = marker_colours[["Western tarsier"]],
                                     col = NA))
  }
}
italic_species_labels <- function(x) {
  as.expression(lapply(gsub("_", " ", x, fixed = TRUE),
                       function(name) bquote(italic(.(name)))))
}
marker_legend_labels <- as.expression(lapply(seq_len(nrow(marked)), function(i) {
  prefix <- paste0(if (marked$marker_group[i] == "Literature evidence")
                     "Chitin: " else "Tarsier: ", marked$sgb_id[i])
  species <- marked$display_species[i]
  bquote(.(prefix) ~ italic(.(species)))
}))
write_tsv(marked[, c("sgb_id", "gtdb_species", "display_species",
                     "representative_mag",
                     "host_species", "diet_group", "marker_group", "badge_number",
                     "species_level_chitin_evidence",
                     "western_tarsier_marker")],
          "marked_sgbs.tsv")
write_tsv(tip_info, "bac120_sgb_representative_host_annotations.tsv")

tip_info$host_fill <- factor(tip_info$host_species, levels = species_levels)
tip_info$diet_fill <- factor(tip_info$diet_group, levels = names(diet_palette))
tree_plot <- ggtree::ggtree(tree, layout = "circular", open.angle = 0,
                            size = gtdb_tree_config$tree_branch_size,
                            colour = gtdb_tree_config$tree_branch_colour)
tree_max_x <- max(tree_plot$data$x)
tip_positions <- as.data.frame(tree_plot$data[tree_plot$data$isTip,
                                               c("label", "x", "y")])
guide_lines <- merge(
  marked[, c("sgb_id", "marker_group")], tip_positions,
  by.x = "sgb_id", by.y = "label", sort = FALSE)
if (nrow(guide_lines) != nrow(marked))
  stop("Could not locate all marked tree tips")
guide_lines$xend <- 1.02 * tree_max_x

p <- tree_plot +
  ggplot2::geom_segment(
    data = guide_lines,
    mapping = ggplot2::aes(x = x, y = y, xend = xend, yend = y,
                           colour = marker_group),
    linetype = "dashed", linewidth = gtdb_tree_config$guide_linewidth,
    alpha = 0.85,
    inherit.aes = FALSE) +
  ggtreeExtra::geom_fruit(
    data = tip_info, geom = geom_tile,
    mapping = ggplot2::aes(y = sgb_id, x = "Host species", fill = host_fill),
    offset = gtdb_tree_config$host_ring_offset,
    pwidth = gtdb_tree_config$host_ring_pwidth,
    width = gtdb_tree_config$host_ring_width * tree_max_x,
    inherit.aes = FALSE) +
  ggplot2::scale_fill_manual(
    values = species_palette, drop = FALSE,
    labels = italic_species_labels, name = "Representative host species",
    guide = ggplot2::guide_legend(order = 2, ncol = 2, byrow = TRUE)) +
  ggnewscale::new_scale_fill() +
  ggtreeExtra::geom_fruit(
    data = tip_info, geom = geom_tile,
    mapping = ggplot2::aes(y = sgb_id, x = "Host diet", fill = diet_fill),
    offset = gtdb_tree_config$diet_ring_offset,
    pwidth = gtdb_tree_config$diet_ring_pwidth,
    width = gtdb_tree_config$diet_ring_width * tree_max_x,
    inherit.aes = FALSE) +
  ggplot2::scale_fill_manual(
    values = diet_palette, drop = FALSE, name = "Representative host diet",
    guide = ggplot2::guide_legend(order = 1, nrow = 2, byrow = TRUE))

# All diamonds occupy one concentric track in the diet ring; all tarsier
# points occupy a second track so the dual-marked SGB retains both symbols.
diet_strip_centre <- median(ggplot2::ggplot_build(p)$data[[5]]$x)
marker_positions <- merge(marked, tip_positions, by.x = "sgb_id",
                          by.y = "label", sort = FALSE)
if (nrow(marker_positions) != nrow(marked))
  stop("Could not place all selected markers")
marker_positions$diamond_x <-
  diet_strip_centre - gtdb_tree_config$marker_ring_separation * tree_max_x / 2
marker_positions$tarsier_x <-
  diet_strip_centre + gtdb_tree_config$marker_ring_separation * tree_max_x / 2
# The literature targets form two tight tip clusters. Numbered discs are
# staggered radially just inside the host ring, while the small strip
# symbols and their dashed tip guides stay in place.
badges <- marker_positions[!is.na(marker_positions$badge_number), ]
badge_order <- order(badges$y)
badge_clusters <- cumsum(c(1L,
  as.integer(diff(badges$y[badge_order]) >
               gtdb_tree_config$badge_cluster_gap_tips)))
badges$badge_x <- NA_real_
for (cluster_id in unique(badge_clusters)) {
  indices <- badge_order[badge_clusters == cluster_id]
  n <- length(indices)
  badges$badge_x[indices] <- tree_max_x *
    (1 - gtdb_tree_config$badge_radial_step * rev(seq_len(n) - 1L))
}
write_tsv(badges[, c("sgb_id", "display_species", "badge_number",
                    "host_species", "x", "y", "badge_x")],
          "numbered_marker_positions.tsv")
p <- p +
  ggplot2::geom_point(
    data = marker_positions[marker_positions$marker_group ==
                              "Literature evidence", ],
    mapping = ggplot2::aes(x = diamond_x, y = y),
    shape = 18, colour = marker_colours[["Literature evidence"]],
    size = gtdb_tree_config$marker_size, stroke = 0.15,
    inherit.aes = FALSE) +
  ggplot2::geom_point(
    data = marker_positions[marker_positions$western_tarsier_marker, ],
    mapping = ggplot2::aes(x = tarsier_x, y = y),
    shape = 16, colour = marker_colours[["Western tarsier"]],
    size = gtdb_tree_config$marker_size, stroke = 0.15,
    inherit.aes = FALSE) +
  ggplot2::geom_point(
    data = marker_positions,
    mapping = ggplot2::aes(x = NA_real_, y = NA_real_,
                           shape = marker_label),
    key_glyph = draw_numbered_marker_key,
    show.legend = c(shape = TRUE, fill = FALSE, colour = FALSE),
    na.rm = TRUE, inherit.aes = FALSE) +
  ggplot2::scale_colour_manual(values = marker_colours, guide = "none") +
  ggplot2::scale_shape_manual(
    values = marker_key_ids, labels = marker_legend_labels,
    drop = FALSE, name = "Marked SGBs",
    guide = ggplot2::guide_legend(
      order = 3, keywidth = grid::unit(1.3, "cm"))) +
  ggplot2::geom_point(
    data = badges,
    mapping = ggplot2::aes(x = badge_x, y = y),
    shape = 21, size = gtdb_tree_config$badge_size,
    fill = "white", colour = "#111111", stroke = 0.08,
    inherit.aes = FALSE) +
  ggplot2::geom_text(
    data = badges,
    mapping = ggplot2::aes(x = badge_x, y = y, label = badge_number),
    family = "Helvetica", fontface = "bold",
    size = gtdb_tree_config$badge_text_size,
    colour = "#111111", inherit.aes = FALSE) +
  ggplot2::theme_void(base_size = 14, base_family = "Helvetica") +
  ggplot2::theme(
    plot.margin = ggplot2::margin(3, 4, 3, 3),
    plot.background = ggplot2::element_rect(fill = "white", colour = NA),
    panel.background = ggplot2::element_rect(fill = "white", colour = NA),
    legend.position = "right", legend.box = "vertical",
    legend.box.spacing = grid::unit(0.15, "cm"),
    legend.title = ggplot2::element_text(size = gtdb_tree_config$legend_title_pt,
                                         face = "bold"),
    legend.text = ggplot2::element_text(size = gtdb_tree_config$legend_text_pt),
    legend.key.width = grid::unit(0.50, "cm"),
    legend.key.height = grid::unit(0.65, "cm"),
    legend.spacing.y = grid::unit(0.06, "cm"))

figure_stem <- file.path(out, "Supplement_GTDB_tree")
figure_width_in <- gtdb_tree_config$plot_width_in
figure_height_in <- gtdb_tree_config$plot_height_in
pdf_devices <- list(
  Cairo = function(filename, width, height, ...)
    grDevices::cairo_pdf(filename = filename, width = width, height = height,
                         family = "Helvetica", ...),
  Quartz = function(filename, width, height, ...)
    grDevices::quartz(file = filename, type = "pdf", width = width,
                      height = height, ...),
  PDF = function(filename, width, height, ...)
    grDevices::pdf(file = filename, width = width, height = height,
                   family = "Helvetica", useDingbats = FALSE, ...)
)
pdf_path <- paste0(figure_stem, ".pdf")
pdf_device_used <- NULL
pdf_errors <- character()
for (device_name in names(pdf_devices)) {
  if (device_name == "Cairo" && !isTRUE(capabilities("cairo"))) next
  if (device_name == "Quartz" &&
      (!identical(Sys.info()[["sysname"]], "Darwin") ||
       !isTRUE(capabilities("aqua")))) next
  candidate <- tempfile(tmpdir = out, fileext = ".pdf")
  result <- tryCatch({
    ggplot2::ggsave(candidate, p, width = figure_width_in,
                    height = figure_height_in,
                    device = pdf_devices[[device_name]])
    TRUE
  }, error = function(e) {
    pdf_errors <<- c(pdf_errors, paste0(device_name, ": ", conditionMessage(e)))
    FALSE
  })
  if (result && file.exists(candidate) && file.info(candidate)$size > 0) {
    if (!file.copy(candidate, pdf_path, overwrite = TRUE))
      stop("Could not copy exported PDF to ", pdf_path)
    pdf_device_used <- device_name
    unlink(candidate)
    break
  }
  unlink(candidate)
}
if (is.null(pdf_device_used))
  stop("All PDF devices failed: ", paste(pdf_errors, collapse = "; "))
ggplot2::ggsave(paste0(figure_stem, ".svg"), p,
                width = figure_width_in, height = figure_height_in,
                device = svglite::svglite)
ggplot2::ggsave(paste0(figure_stem, ".png"), p,
                width = figure_width_in, height = figure_height_in,
                dpi = 600, device = ragg::agg_png)

write_tsv(data.frame(
  metric = c("tree_tips", "source_host_species", "source_host_diets",
             "species_level_chitin_evidence", "western_tarsier_neighbours",
             "western_tarsier_marked_sgbs", "unique_marked_sgbs", "numbered_callout_badges",
             "source_tree", "display_root", "pdf_device", "font_family", "png_dpi",
             "representative_table", "taxonomy_table"),
  value = c(length(tree$tip.label), length(species_levels),
            length(unique(tip_info$diet_group)), length(target_ids),
            length(western_ids), sum(marked$western_tarsier_marker),
            nrow(marked), nrow(badges),
            "data/meta/gtdbtk_bac120.unrooted.tree", "midpoint",
            pdf_device_used, "Helvetica", 600,
            "data/meta/sgb_representatives.tsv",
            "data/meta/sgb_taxonomy_gtdbtk.tsv")),
  "figure_methods.tsv")
cat("Saved GTDB bac120 SGB host-origin circular tree to ",
    normalizePath(out), "\n", sep = "")
