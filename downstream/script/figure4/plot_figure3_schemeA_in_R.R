# Figure 3, scheme A: community-level panels above a 5 x 3 abundance grid.
# Source in R or RStudio. Edit the settings and feature IDs below to revise.

figure3_settings <- list(
  # Set this once if the project is moved; RStudio Run/Source then works from any working directory.
  project_root = Sys.getenv("FIGURE3_PROJECT_ROOT",
    normalizePath(Sys.getenv("TARSIER_ROOT", "."))),
  diet_palette = Sys.getenv("FIGURE3_DIET_PALETTE", "both"),
  width_mm = 190,
  height_mm = 174,
  top_height_mm = 73,
  legend_height_mm = 7,
  # Legend text and symbols can be sized independently for each diet.
  legend_labels = c(Host_diet = "Host diet", Insectivore = "Insectivores",
                    Folivore = "Folivore", Other_herbivores = "Other herbivores",
                    Frugivore = "Frugivore", Omnivore = "Omnivore"),
  legend_text_mm = c(Host_diet = 2.3, Insectivore = 2.3,
                     Folivore = 2.3, Other_herbivores = 2.3,
                     Frugivore = 2.3, Omnivore = 2.3),
  legend_symbol_mm = c(Insectivore = 2.2, Folivore = 2.2,
                       Other_herbivores = 2.2, Frugivore = 3.0,
                       Omnivore = 2.2),
  top_widths = c(0.36, 0.64),
  a_inset_right = 0.43,
  a_inset_top = 0.89,
  b_shift_right = 0.05,
  pcoa_label_mm = 2.15,
  pcoa_label_padding_lines = 0.34,
  tree_label_mm = 2.05,
  tree_connector_gap_mm = 0.90,
  # Tip symbols in panel b; edit each diet separately for the two trees.
  host_tree_symbol_mm = c(Insectivore = 1.9, Folivore = 1.55,
                          Other_herbivores = 1.45, Frugivore = 2.0,
                          Omnivore = 1.85),
  microbiome_tree_symbol_mm = c(Insectivore = 1.9, Folivore = 1.55,
                                Other_herbivores = 1.45, Frugivore = 2.0,
                                Omnivore = 1.85),
  micro_tree_span = 0.24,
  micro_tree_offset = 0.12,
  host_tree_span = 0.14,
  support_label_mm = 1.8,
  min_support_percent = 75,
  abundance_point_mm = 0.42,
  taxa_label_pt = 5.0,
  png_dpi = 600
)

sgb_ids <- c(
  "SGB_001895", "SGB_001298", "SGB_002484", "SGB_000903",
  "SGB_002257", "SGB_000925", "SGB_002364", "SGB_002181",
  "SGB_000777", "SGB_000923", "SGB_001481", "SGB_002195")
genus_ids <- c("Emergencia", "Megamonas", "Treponema_D")

render_figure3 <- function(palette) {
  stopifnot(palette %in% c("three", "five"))
  five_diet_colours <- identical(palette, "five")
  suppressPackageStartupMessages({
    library(data.table); library(ggplot2); library(ggh4x)
    library(ggtext); library(patchwork); library(grid); library(svglite)
  })
  project <- normalizePath(path.expand(figure3_settings$project_root),
                           mustWork = TRUE)
  out <- getOption('figure4.output_dir', file.path(project, 'Figure4'))
  derived <- getOption("figure4.derived_dir", file.path(project, "data/figure4/derived"))
  source_dir <- getOption('figure4.source_dir',
                           file.path(project, 'script/figure4'))
  tables_out <- getOption('figure4.tables_output_dir', derived)
  stopifnot(file.exists(file.path(source_dir, 'figure3_plot_helpers.R')))
  sgb_dir <- file.path(derived, "sgb")
  genus_dir <- file.path(derived, "genus")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  stopifnot(length(sgb_ids) == 12L, !anyDuplicated(sgb_ids),
            length(genus_ids) == 3L, !anyDuplicated(genus_ids))

  si <- fread(file.path(sgb_dir, "59_species_named_SGB_panel_index.tsv"))[
    match(sgb_ids, sgb_id)]
  gi <- fread(file.path(genus_dir, "93_genus_panel_index.tsv"))[
    match(genus_ids, genus_id)]
  stopifnot(!anyNA(si$sgb_id), !anyNA(gi$genus_id))
  si[, `:=`(feature_id = sgb_id, feature_name = species_name, rank = "species")]
  gi[, `:=`(feature_id = genus_id, feature_name = genus_id, rank = "genus")]
  # Group by the panel-title colour, then alphabetize species names within group.
  si[, `:=`(group_order = match(significant_group,
                               c("Western", "Omnivores", "Herbivores")),
             sort_name = tolower(feature_name))]
  stopifnot(!anyNA(si$group_order))
  setorder(si, group_order, sort_name, feature_id)
  si[, c("group_order", "sort_name") := NULL]
  # Four species cells and one genus cell per row.
  feature_order <- c(si$feature_id[1:4], gi$feature_id[1],
                     si$feature_id[5:8], gi$feature_id[2],
                     si$feature_id[9:12], gi$feature_id[3])
  selected <- rbindlist(list(si[, .(feature_id, feature_name, rank,
                                    significant_group)],
                             gi[, .(feature_id, feature_name, rank,
                                    significant_group)]))
  selected[, cell := match(feature_id, feature_order)]
  setorder(selected, cell)
  fwrite(selected, file.path(tables_out, "Figure3_selected_15_taxa.tsv"), sep = "\t")

  s <- fread(file.path(sgb_dir, "plotted_189_sample_SGB_log_TPM_plus_1.tsv.gz"))[
    sgb_id %in% sgb_ids, .(sample_id, host_species, plot_group,
                           feature_id = sgb_id, TPM, log_TPM_plus_1)]
  g <- fread(file.path(genus_dir, "plotted_93_sample_genus_log_TPM_plus_1.tsv.gz"))[
    genus_id %in% genus_ids, .(sample_id, host_species, plot_group,
                               feature_id = genus_id, TPM, log_TPM_plus_1)]
  stopifnot(nrow(s) == 12L * 484L, nrow(g) == 3L * 484L)
  d <- rbindlist(list(s, g))
  d[, feature := factor(feature_id, levels = feature_order)]
  groups <- c("Focal", "Folivore", "Other herbivores", "Frugivores", "Omnivores")
  colours <- c(Focal = "#E64B35", Folivore = "#00A087",
               `Other herbivores` = "#7E6148",
               Frugivores = "#8491B4", Omnivores = "#3C5488")
  d[, plot_group := factor(plot_group, levels = groups)]
  d[, point_group := ifelse(as.character(plot_group) %in%
                              c("Folivore", "Other herbivores", "Frugivores"),
                            "Herbivores", as.character(plot_group))]
  stopifnot(!anyNA(d$plot_group), all(is.finite(d$log_TPM_plus_1)))
  fwrite(d, file.path(tables_out, "Figure3_plotted_15_taxa_sample_values.tsv.gz"), sep = "\t")

  labels <- setNames(selected$feature_name, selected$feature_id)
  # Facet title colour records the group enriched in each limma comparison.
  title_colours <- c(Western = colours[["Focal"]],
                     Omnivores = colours[["Omnivores"]],
                     Herbivores = "#79B58B")
  stopifnot(all(selected$significant_group %in% names(title_colours)))
  strip_colours <- unname(title_colours[selected$significant_group])
  x_names <- c(Focal = "<i>C. bancanus</i>", Folivore = "Fol",
               `Other herbivores` = "Other", Frugivores = "Fru",
               Omnivores = "Omni")
  axis_colours <- c(Focal = colours[["Focal"]],
                    Folivore = title_colours[["Herbivores"]],
                    `Other herbivores` = title_colours[["Herbivores"]],
                    Frugivores = title_colours[["Herbivores"]],
                    Omnivores = colours[["Omnivores"]])
  x_labels <- setNames(sprintf("<span style='color:%s'>%s</span>",
                               axis_colours[groups], x_names[groups]), groups)
  herbivore_brace <- grobTree(
    xsplineGrob(
      x = unit(c(.205, .214, .245, .43, .48, .5, .52, .57,
                 .755, .786, .795), "npc"),
      y = unit(c(-4.6, -5.0, -5.4, -5.4, -5.9, -7.3,
                 -5.9, -5.4, -5.4, -5.0, -4.6), "mm"),
      shape = 0.5, open = TRUE,
      gp = gpar(col = "#777777", lwd = 0.65)),
    textGrob("Herbivores", x = .5, y = unit(-9.2, "mm"),
             gp = gpar(col = title_colours[["Herbivores"]], fontsize = 5.3,
                       fontfamily = "Helvetica")))
  p_taxa_base <- ggplot(d, aes(plot_group, log_TPM_plus_1, fill = plot_group)) +
    geom_boxplot(aes(fill = point_group), width = 0.5,
                 outlier.shape = NA, linewidth = 0.25,
                 alpha = 0.25, colour = "#333333") +
    geom_point(data = function(x) x[x$host_species != "Cephalopachus_bancanus", ],
               aes(fill = point_group, colour = point_group),
               position = position_jitter(width = 0.14, height = 0, seed = 220702),
               shape = 21, stroke = 0.05,
               size = figure3_settings$abundance_point_mm, alpha = 0.48,
               show.legend = FALSE) +
    geom_point(data = function(x) x[x$host_species == "Cephalopachus_bancanus", ],
               position = position_jitter(width = 0.11, height = 0, seed = 220702),
               shape = 21, fill = "white", colour = colours[["Focal"]],
               stroke = 0.28, size = 0.75, show.legend = FALSE) +
    scale_fill_manual(values = c(colours,
                                 Herbivores = title_colours[["Herbivores"]]),
                      guide = "none") +
    scale_colour_manual(values = c(colours,
                                   Herbivores = title_colours[["Herbivores"]]),
                        guide = "none") +
    scale_x_discrete(labels = x_labels, expand = expansion(add = 0.45)) +
    scale_y_continuous(labels = scales::label_number_auto(),
                       expand = expansion(mult = c(0.02, 0.10))) +
    labs(x = NULL, y = "ln(TPM + 1)") +
    theme_classic(base_size = 6.5, base_family = "Helvetica") +
    theme(strip.background = element_blank(), strip.text = element_text(lineheight = 0.85),
          axis.text.x = ggtext::element_markdown(size = 5.3, angle = 25,
                                                 hjust = 1, vjust = 1,
                                                 colour = "#333333"),
          axis.text.y = element_text(size = 5.1, colour = "#333333"),
          axis.title.y = element_text(size = 6.8),
          axis.line = element_line(linewidth = 0.22, colour = "#333333"),
          axis.ticks = element_line(linewidth = 0.20, colour = "#333333"),
          panel.spacing.x = unit(2.3, "mm"), panel.spacing.y = unit(2.5, "mm"),
          plot.title = element_text(size = 8, face = "bold", margin = margin(b = 2)),
          plot.margin = margin(0, 1, 2, 1, "mm"))
  make_taxa_panel <- function(ids, letter, ncol) {
    z <- copy(d[feature_id %in% ids])
    z[, feature := factor(feature_id, levels = ids)]
    i <- match(ids, selected$feature_id)
    stopifnot(!anyNA(i))
    p <- p_taxa_base + z +
      ggh4x::facet_wrap2(~feature, ncol = ncol, nrow = 3L,
                         scales = "free_y", axes = "y", remove_labels = "none",
                         labeller = as_labeller(labels),
                         strip = ggh4x::strip_themed(text_x =
                           ggh4x::elem_list_text(colour = strip_colours[i],
                                                 face = rep("italic", length(i)),
                                                 size = rep(figure3_settings$taxa_label_pt,
                                                            length(i))))) +
      labs(title = letter, y = if (letter == "c") "ln(TPM + 1)" else NULL)
    gt <- ggplotGrob(p)
    panels <- gt$layout[grepl("^panel-", gt$layout$name), , drop = FALSE]
    bottom_row <- panels[panels$t == max(panels$t), , drop = FALSE]
    stopifnot(nrow(bottom_row) == ncol)
    for (j in seq_len(nrow(bottom_row))) {
      loc <- bottom_row[j, ]
      gt <- gtable::gtable_add_grob(gt, herbivore_brace,
        t = loc$t, b = loc$b, l = loc$l, r = loc$r,
        z = Inf, clip = "off", name = paste0("herbivore_brace_", letter, j))
    }
    patchwork::wrap_elements(full = gt)
  }
  p_c <- make_taxa_panel(si$feature_id, "c", 4L)
  p_d <- make_taxa_panel(gi$feature_id, "d", 1L)
  p_divider <- ggplot(data.frame(x = 0.5, y = 0.5), aes(x, y)) +
    geom_segment(aes(x = 0.5, xend = 0.5, y = -0.03, yend = 1),
                 linetype = "dashed", linewidth = 0.25,
                 colour = "#A8A8A8") +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1),
                    expand = FALSE, clip = "off") +
    theme_void(base_family = "Helvetica") +
    theme(plot.margin = margin(0, 0, 0, 0, "mm"))

  cache <- readRDS(file.path(derived, "figure_plot_cache.rds"))
  metric <- "SGB_Aitchison"
  stopifnot(nrow(cache$ord[[metric]]) == 484L,
            length(cache$micro_trees[[metric]]$tip.label) == 23L)
  env <- new.env(parent = globalenv())
  for (name in c("figure_config", "meta", "host_tree", "host_names",
                 "ord", "micro_trees", "rf")) env[[name]] <- cache[[name]]
  env$out <- tables_out
  required <- c("write_tsv", "focus_species", "representative_species",
                "genus_cols", "diet_cols", "diet_symbols", "diet_symbol_pt",
                "plot_ord", "tangle", "shortest_microbiome_embedding")
  found <- character()
  for (expr in parse(file.path(source_dir, "figure3_plot_helpers.R"))) {
    if (is.call(expr) && identical(expr[[1]], as.name("<-")) &&
        is.symbol(expr[[2]]) && as.character(expr[[2]]) %in% required) {
      eval(expr, env); found <- c(found, as.character(expr[[2]]))
    }
  }
  stopifnot(setequal(found, required))
  # Figure 3a–b uses three diet colours; herbivore subgroups retain distinct symbols.
  if (!five_diet_colours)
    env$diet_cols[c("Folivore", "Other_herbivores", "Frugivore")] <-
      title_colours[["Herbivores"]]
  old_options <- options(
    figure.plot.tree_font_mm = figure3_settings$tree_label_mm,
    figure.plot.tree_label_char_width = 0.0116,
    figure.plot.tree_support_mm = figure3_settings$support_label_mm,
    figure.plot.micro_tree_span = figure3_settings$micro_tree_span,
    figure.plot.micro_tree_offset = figure3_settings$micro_tree_offset,
    figure.plot.host_tree_span = figure3_settings$host_tree_span,
    figure.plot.tree_legend_pt = 6.3,
    figure.plot.beta_label_box_padding = 0.60,
    figure.plot.beta_label_force = 50,
    figure.plot.nomascus_siki_up_fraction = 0.18,
    figure.plot.gorilla_macaca_upper_left = c(0.10, 0.10),
    figure.plot.bieti_lower_left = c(0.12, 0.12))
  on.exit(options(old_options), add = TRUE)

  p_a <- env$plot_ord(cache$ord[[metric]],
                      "a", "diet",
                      show_legend = FALSE,
                      label_size = figure3_settings$pcoa_label_mm,
                      highlight_focal_points = TRUE)
  p_a$layers[[1]]$mapping$shape <- rlang::quo(diet_group)
  p_a <- p_a + scale_shape_manual(
    values = c(Folivore = 17, Other_herbivores = 8,
               Frugivore = 18, Insectivore = 15, Omnivore = 16),
    guide = "none")
  label_layer <- which(vapply(p_a$layers, function(z)
    inherits(z$geom, "GeomLabelRepel"), logical(1)))
  stopifnot(length(label_layer) == 1L)
  lab <- p_a$layers[[label_layer]]$data
  lab <- lab[lab$host_species == env$focus_species,
             c("host_species", "PCoA1", "PCoA2", "diet_group")]
  stopifnot(nrow(lab) == 1L)
  lab$label <- gsub("_", " ", lab$host_species)
  p_a$layers <- p_a$layers[-label_layer]
  # Label only the focal host, leaving all other sample points visible.
  label_centres <- data.table(
    host_species = env$focus_species,
    label_x = 4, label_y = 72)
  lab <- merge(lab, label_centres, by = "host_species", sort = FALSE)
  stopifnot(nrow(lab) == nrow(label_centres))
  lab$fontface <- ifelse(lab$host_species == "Cephalopachus_bancanus",
                         "bold.italic", "italic")
  # Anchor each leader to an observed sample, rather than empty centroid space.
  ord_points <- cache$ord[[metric]]
  pcoa_xlim <- c(-99.1, 70)
  stopifnot(nrow(ord_points) == 484L,
            min(ord_points$PCoA1) > pcoa_xlim[1] -
              diff(pcoa_xlim) * 0.02,
            max(ord_points$PCoA1) < pcoa_xlim[2])
  anchor_index <- vapply(seq_len(nrow(lab)), function(i) {
    hits <- which(ord_points$host_species == lab$host_species[i])
    hits[which.min((ord_points$PCoA1[hits] - lab$PCoA1[i])^2 +
                   (ord_points$PCoA2[hits] - lab$PCoA2[i])^2)]
  }, integer(1))
  lab$anchor_x <- ord_points$PCoA1[anchor_index]
  lab$anchor_y <- ord_points$PCoA2[anchor_index]
  p_a$layers[[1]]$aes_params$size <- 0.85
  p_a$layers[[1]]$aes_params$alpha <- 0.67
  p_a$layers[[2]]$aes_params$size <- 1.85
  p_a$layers[[2]]$aes_params$stroke <- 0.4
  p_a <- p_a +
    geom_segment(data = lab, aes(x = anchor_x, y = anchor_y,
                                 xend = label_x, yend = label_y),
                 inherit.aes = FALSE, linewidth = 0.28,
                 linetype = "dashed", colour = "#222222",
                 show.legend = FALSE) +
    geom_label(data = lab, aes(x = label_x, y = label_y,
                               label = label, fontface = fontface,
                               colour = diet_group),
               inherit.aes = FALSE, size = figure3_settings$pcoa_label_mm,
               label.padding = unit(figure3_settings$pcoa_label_padding_lines,
                                    "lines"),
               fill = "white", border.colour = "#222222", linewidth = 0.28,
               family = "Helvetica", show.legend = FALSE) +
    geom_point(data = ord_points[
      ord_points$host_species == "Cephalopachus_bancanus", ],
      aes(x = PCoA1, y = PCoA2), inherit.aes = FALSE,
      shape = 22, fill = "#E64B35", colour = "#222222",
      size = 1.35, stroke = 0.28, show.legend = FALSE) +
    scale_x_continuous(breaks = c(-50, 0, 50),
                       expand = expansion(mult = c(0.02, 0))) +
    scale_y_continuous(breaks = c(-50, 0, 50),
                       expand = expansion(mult = 0)) +
    coord_cartesian(xlim = pcoa_xlim, ylim = c(-83, 75),
                    clip = "off") +
    annotate("text", x = -126, y = 91.5, label = "a", hjust = 0,
             vjust = 1, size = 2.8, fontface = "bold", colour = "#222222") +
    labs(title = NULL) +
    theme(text = element_text(family = "Helvetica", colour = "#222222"),
          plot.title = element_text(size = 8, face = "bold", margin = margin(b = 2)),
          axis.text = element_text(size = 5.7),
          axis.title = element_text(size = 6.8),
          axis.line = element_line(linewidth = 0.25),
          plot.margin = margin(0, 0, 0, 2, "mm"))
  plotted_x_range <- ggplot_build(p_a)$layout$panel_params[[1]]$x.range
  stopifnot(min(ord_points$PCoA1) > plotted_x_range[1],
            max(ord_points$PCoA1) < plotted_x_range[2])

  p_b <- env$tangle(cache$micro_trees[[metric]], "diet",
                    inward_labels = TRUE, x_limits = c(-0.09, 1.04),
                    support_targets = FALSE,
                    support_min = figure3_settings$min_support_percent,
                    host_left = TRUE) +
    annotate("text", x = 0, y = 1.075, label = "b", hjust = 0,
             vjust = 1, size = 2.8, fontface = "bold", colour = "#222222")
  support_layer <- which(vapply(p_b$layers, function(z)
    inherits(z$geom, "GeomTextRepel"), logical(1)))
  stopifnot(length(support_layer) == 1L)
  support_data <- p_b$layers[[support_layer]]$data
  # tangle() offsets labels right by 0.055 and upward by 0.008. Anchor the
  # repulsion to the actual internal node; short leader lines identify it.
  support_data$x <- support_data$x - 0.055
  support_data$y <- support_data$y - 0.008
  stopifnot(all(as.numeric(support_data$label) >=
                  figure3_settings$min_support_percent))
  # Keep each number close to its branch and separate the few crowded nodes.
  support_data$x_label <- support_data$x + 0.040
  support_data$y_label <- support_data$y
  focal_clade_node <- ape::getMRCA(cache$micro_trees[[metric]],
    c("Cephalopachus_bancanus", "Cebus_capucinus",
      "Xanthonycticebus_pygmaeus"))
  focal_clade_support <- cache$micro_trees[[metric]]$node.label[
    focal_clade_node - length(cache$micro_trees[[metric]]$tip.label)]
  stopifnot(sum(support_data$label == focal_clade_support) == 1L)
  support_data$label_fill <- ifelse(support_data$label == focal_clade_support,
                                    "#FFF0D9", "white")
  support_data$label_face <- ifelse(support_data$label == focal_clade_support,
                                    "bold", "plain")
  ids <- order(support_data$y)
  for (j in seq_along(ids)) {
    i <- ids[j]
    support_data$y_label[i] <- max(support_data$y_label[i], 0.035)
    if (j > 1L)
      support_data$y_label[i] <- max(support_data$y_label[i],
                                     support_data$y_label[ids[j - 1L]] + 0.034)
  }
  overflow <- max(support_data$y_label) - 0.985
  if (overflow > 0) support_data$y_label <- support_data$y_label - overflow
  fwrite(data.table(node = support_data$node,
                    support_percent = as.numeric(support_data$label),
                    branch_x = support_data$x, branch_y = support_data$y,
                    label_x = support_data$x_label,
                    label_y = support_data$y_label),
         file.path(tables_out, "Figure3b_branch_support.tsv"), sep = "\t")
  p_b$layers <- p_b$layers[-support_layer]
  # Keep the grey dashed matches and diet-coloured tip symbols.
  short_host <- function(z) {
    z <- gsub("_", " ", z)
    sub("^([A-Z])[a-z]+ ", "\\1. ", z)
  }
  # Measure the rendered abbreviated names, then attach each dashed line to
  # the outside edge of the corresponding label rather than using character counts.
  conn <- p_b$layers[[1]]$data
  if (all(c("label", "x_micro", "x_host") %in% names(conn))) {
    host_tips <- p_b$layers[[4]]$data
    micro_tips <- p_b$layers[[5]]$data
    stopifnot(nrow(host_tips) == nrow(conn), nrow(micro_tips) == nrow(conn),
              all(host_tips$x < 0.5), all(micro_tips$x > 0.5))
    host_x <- host_tips$x[match(conn$label, host_tips$label)]
    micro_x <- micro_tips$x[match(conn$label, micro_tips$label)]
    stopifnot(!anyNA(host_x), !anyNA(micro_x))
    grDevices::pdf(file = NULL, family = "Helvetica")
    label_width_mm <- vapply(seq_len(nrow(conn)), function(i) {
      face <- if (conn$label[i] == env$focus_species)
        "bold.italic" else "italic"
      grid::convertWidth(grid::grobWidth(grid::textGrob(
        short_host(conn$label[i]),
        gp = grid::gpar(fontfamily = "Helvetica", fontface = face,
                        fontsize = figure3_settings$tree_label_mm * 72 / 25.4))),
        "mm", valueOnly = TRUE)
    }, numeric(1))
    grDevices::dev.off()
    # The b inset is 64% of the full figure width and has 1 mm margins.
    panel_width_mm <- figure3_settings$width_mm *
      figure3_settings$top_widths[2] - 2
    x_range <- ggplot2::ggplot_build(p_b)$layout$panel_params[[1]]$x.range
    x_per_mm <- diff(x_range) / panel_width_mm
    # geom_label adds 0.05 line of horizontal padding on each side.
    padding_mm <- figure3_settings$tree_label_mm * 0.05 * 1.2
    edge_width_x <- (label_width_mm + 2 * padding_mm +
                       figure3_settings$tree_connector_gap_mm) * x_per_mm
    conn$x_host <- host_x + 0.022 + edge_width_x
    conn$x_micro <- micro_x - 0.022 - edge_width_x
    # Both tip-name layers are nudged upward by 0.012 in tangle().
    conn$y_host <- conn$y_host + 0.012
    conn$y_micro <- conn$y_micro + 0.012
    stopifnot(all(conn$x_micro > conn$x_host))
    p_b$layers[[1]]$data <- conn
  }
  for (i in seq_along(p_b$layers)) {
    layer <- p_b$layers[[i]]
    if (inherits(layer$geom, c("GeomLabel", "GeomText", "GeomTextRepel")))
      p_b$layers[[i]]$aes_params$family <- "Helvetica"
    if (inherits(layer$geom, "GeomLabel")) {
      z <- p_b$layers[[i]]$data
      if ("label" %in% names(z)) {
        z$short_label <- short_host(z$label)
        p_b$layers[[i]]$data <- z
        p_b$layers[[i]]$mapping$label <- rlang::quo(short_label)
      }
    }
  }
  # The two tree tip layers have independent, diet-specific symbol sizes.
  for (side in c("host", "microbiome")) {
    i <- if (side == "host") 4L else 5L
    tip_data <- p_b$layers[[i]]$data
    sizes <- figure3_settings[[paste0(side, "_tree_symbol_mm")]]
    stopifnot(inherits(p_b$layers[[i]]$geom, "GeomPoint"),
              setequal(names(sizes), c("Insectivore", "Folivore",
                "Other_herbivores", "Frugivore", "Omnivore")),
              all(as.character(tip_data$shape_key) %in% names(sizes)))
    p_b$layers[[i]]$aes_params$size <-
      unname(sizes[as.character(tip_data$shape_key)])
  }
  # The ordinary microbiome-tip layer already contains the focal species.
  # Remove tangle()'s additional offset focal point so its square is drawn once.
  extra_focal_layer <- which(vapply(p_b$layers, function(layer) {
    inherits(layer$geom, "GeomPoint") && nrow(layer$data) == 1L &&
      "label" %in% names(layer$data) &&
      layer$data$label[1] == env$focus_species
  }, logical(1)))
  stopifnot(length(extra_focal_layer) == 1L,
            sum(p_b$layers[[5]]$data$label == env$focus_species) == 1L)
  p_b$layers <- p_b$layers[-extra_focal_layer]
  p_b$layers[[2]]$mapping$colour <- NULL
  p_b$layers[[2]]$aes_params$colour <- "#333333"
  p_b$layers[[2]]$aes_params$linewidth <- 0.25
  shape_scale <- p_b$scales$get_scales("shape")
  shape_scale$labels <- function(z)
    ifelse(z == "Insectivore", "Insectivores", gsub("_", " ", z))
  p_b <- p_b +
    geom_segment(data = support_data,
      aes(x = x, y = y, xend = x_label - 0.004, yend = y_label),
      inherit.aes = FALSE, colour = "#888888", linewidth = 0.22,
      show.legend = FALSE) +
    geom_label(data = support_data,
      aes(x = x_label, y = y_label, label = label,
          fill = label_fill, fontface = label_face),
      inherit.aes = FALSE, size = figure3_settings$support_label_mm,
      hjust = 0, label.padding = unit(0.02, "lines"),
      linewidth = 0, colour = "#222222",
      family = "Helvetica",
      show.legend = FALSE) +
    scale_fill_identity() +
    guides(shape = guide_legend(nrow = 1, byrow = TRUE,
      override.aes = list(colour = unname(env$diet_cols[sort(names(env$diet_cols))]),
                          size = 2.1, alpha = 1))) +
    theme(text = element_text(family = "Helvetica", colour = "#222222"),
          plot.title = element_text(size = 8, face = "bold", margin = margin(b = 2)),
          legend.text = element_text(size = 6.3),
          legend.title = element_text(size = 6.3),
          legend.position = "none",
          plot.margin = margin(0, 1, 0, 1, "mm"))

  # Compact vector legend between the upper and lower sections.
  legend_text <- data.frame(
    key = c("Host_diet", "Insectivore", "Folivore",
            "Other_herbivores", "Frugivore", "Omnivore"),
    label = unname(figure3_settings$legend_labels[
      c("Host_diet", "Insectivore", "Folivore",
        "Other_herbivores", "Frugivore", "Omnivore")]),
    x = c(.15, .28, .41, .52, .68, .81),
    colour = c("#333333", unname(env$diet_cols[["Insectivore"]]),
               if (five_diet_colours)
                 unname(env$diet_cols[c("Folivore", "Other_herbivores",
                                        "Frugivore")])
               else rep(title_colours[["Herbivores"]], 3),
               unname(env$diet_cols[["Omnivore"]])),
    fontface = c("bold", rep("plain", 5)))
  legend_text$size_mm <- unname(figure3_settings$legend_text_mm[legend_text$key])
  legend_symbols <- data.frame(
    key = c("Insectivore", "Folivore", "Other_herbivores",
            "Frugivore", "Omnivore"),
    x = c(.26, .39, .50, .66, .79),
    shape = c(15, 17, 8, 18, 16),
    colour = unname(env$diet_cols[
      c("Insectivore", "Folivore", "Other_herbivores",
        "Frugivore", "Omnivore")]))
  legend_symbols$size_mm <- unname(
    figure3_settings$legend_symbol_mm[legend_symbols$key])
  stopifnot(!anyNA(legend_text$label),
            all(is.finite(legend_text$size_mm)),
            all(is.finite(legend_symbols$size_mm)),
            all(legend_text$size_mm > 0), all(legend_symbols$size_mm > 0))
  p_legend <- ggplot() +
    geom_text(data = legend_text,
      aes(x = x, y = .5, label = label, colour = colour,
          fontface = fontface, size = size_mm),
      inherit.aes = FALSE, hjust = 0,
      family = "Helvetica", show.legend = FALSE) +
    geom_point(data = legend_symbols,
      aes(x = x, y = .5, shape = shape, colour = colour, size = size_mm),
      inherit.aes = FALSE,
      show.legend = FALSE) +
    scale_shape_identity() + scale_colour_identity() + scale_size_identity() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    theme_void(base_family = "Helvetica") +
    theme(plot.margin = margin(0, 0, 0, 0, "mm"))

  # Extend only a's horizontal plotting region into the empty gap while
  # keeping the vertical scale, text/point sizes and b's width unchanged.
  top <- (ggplot() + theme_void()) +
    patchwork::inset_element(p_b,
      left = figure3_settings$top_widths[1] + figure3_settings$b_shift_right,
      bottom = 0,
      right = sum(figure3_settings$top_widths) + figure3_settings$b_shift_right,
      top = 1, align_to = "full", on_top = TRUE) +
    patchwork::inset_element(p_a, left = 0, bottom = 0,
      right = figure3_settings$a_inset_right,
      top = figure3_settings$a_inset_top,
      align_to = "full", on_top = TRUE)
  bottom <- wrap_plots(p_c, p_divider, p_d, nrow = 1,
                       widths = c(0.8046, 0.025, 0.1704))
  fig <- wrap_plots(top, p_legend, bottom, ncol = 1,
    heights = c(figure3_settings$top_height_mm,
                figure3_settings$legend_height_mm,
                figure3_settings$height_mm - figure3_settings$top_height_mm -
                  figure3_settings$legend_height_mm))

  w <- figure3_settings$width_mm / 25.4
  h <- figure3_settings$height_mm / 25.4
  pdf_device <- function(filename, width, height, ...) {
    grDevices::cairo_pdf(filename, width = width, height = height,
                         family = "Helvetica", ...)
  }
  export <- function(p, stem, width, height) {
    ggsave(file.path(out, paste0(stem, ".pdf")), p,
           width = width, height = height, device = pdf_device)
    ggsave(file.path(out, paste0(stem, ".svg")), p,
           width = width, height = height, device = svglite::svglite)
    ggsave(file.path(out, paste0(stem, ".png")), p,
           width = width, height = height, dpi = figure3_settings$png_dpi)
    if (stem == "Figure4_five_diet_colours")
      ggsave(file.path(out, paste0(stem, ".jpg")), p,
             width = width, height = height,
             dpi = figure3_settings$png_dpi,
             device = ragg::agg_jpeg, bg = "white")
  }

  if (five_diet_colours) {
    export(fig, "Figure4_five_diet_colours", w, h)
    stopifnot(file.copy(file.path(out, "Figure4_five_diet_colours.pdf"),
                        file.path(out, "Figure4_five_diet_small.pdf"),
                        overwrite = TRUE))
    export(p_a, "Figure4a_SGB_Aitchison_five_diet_colours", 3.2, 3.1)
    export(p_b, "Figure4b_Aitchison_trees_five_diet_colours", 4.4, 3.2)
  } else {
    export(fig, "Figure4", w, h)
    export(p_a, "Figure4a_SGB_Aitchison_diet", 3.2, 3.1)
    export(p_b, "Figure4b_Aitchison_trees", 4.4, 3.2)
    export(bottom, "Figure4cd_selected_taxa", w,
           (figure3_settings$height_mm - figure3_settings$top_height_mm -
              figure3_settings$legend_height_mm) / 25.4)
  }
  message("Wrote Figure 3 to ", out)
 }

# Source once to refresh both palette versions; set diet_palette above to one
# palette when only one export is needed.
palettes <- if (identical(figure3_settings$diet_palette, "both"))
  c("three", "five") else figure3_settings$diet_palette
stopifnot(length(palettes) >= 1L,
          all(palettes %in% c("three", "five")))
invisible(lapply(palettes, render_figure3))
