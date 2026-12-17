# Figure 1 a-d. Run directly in R: source("./script/figure2/assemble_figure1_abcd_in_R.R")
# a: host phylogeny and Faith PD; b: tarsier genus composition;
# c: six SGB examples (two columns x three rows); d: seven genus examples.
local({
  show_a_background <- getOption("figure1_show_a_background", TRUE)
  # EDIT FIGURE 1 SETTINGS HERE, then source this script again in R. Font sizes are pt.
  font_settings <- list(
    font_family = "Helvetica",
    panel_letter_pt = 21,
    a = list(
      species_text_pt = 18.0,       # host species names
      group_text_pt = 13.5,         # primate group names
      axis_text_pt = 14.0,          # Faith PD tick numbers
      tree_axis_text_pt = 14.0,     # host-tree time tick numbers
      tree_axis_title_pt = 15.0,    # Time (Ma)
      pd_axis_title_pt = 15.0,      # Faith's PD axis title
      base_text_pt = 10.0,
      # Silhouette sizes: increase to enlarge; 1.0 = current overall scale.
      silhouette_scale = 1.0,     # all silhouettes together
      silhouette_scale_by_group = c(  # individual family/subfamily multipliers
        Cercopithecinae = 1.0,    # macaque / baboon silhouette
        Colobinae = 1.0,         # colobine silhouette
        Hominidae = 0.9,         # great ape
        Hylobatidae = 1.0,       # gibbon
        Cebidae = 1.0,           # New World monkey
        Tarsiidae = 0.8,         # tarsier (C. bancanus)
        Indriidae = 0.9,        # sifaka
        Lemuridae = 0.9,         # lemur
        Cheirogaleidae = 1.2,    # mouse lemur
        Lorisidae = 0.8          # loris
      )
    ),
    b = list(
      axis_text_pt = 10.0,         # sample IDs and abundance ticks
      axis_title_pt = 12.0,        # x/y-axis titles
      legend_text_pt = 8.6,        # bacterial genus names
      legend_title_pt = 10.0       # Genus
    ),
    c = list(
      strip_text_pt = 14.0,       # SGB panel titles
      x_axis_text_pt = 12.0,       # C. bancanus / Other primates
      x_axis_angle_deg = 25,      # group-label rotation
      y_axis_text_pt = 9.5,       # y-axis tick numbers
      y_axis_title_pt = 10.5,     # ln(TPM + 1)
      base_text_pt = 9.0
    ),
    d = list(
      strip_text_pt = 14,       # genus panel titles
      x_axis_text_pt = 12.0,
      x_axis_angle_deg = 25,
      y_axis_text_pt = 9.5,
      y_axis_title_pt = 10.5,
      base_text_pt = 9.0
    )
  )

  out_dir <- Sys.getenv("FIGURE1_PLOT_DIR", "./Figure2")
  script_dir <- Sys.getenv("FIGURE1_SCRIPT_DIR", "./script/figure2")
  data_dir <- Sys.getenv("FIGURE1_DATA_DIR", "./data/figure2")
  a_file <- file.path(out_dir, "Panel_a_background_plot.rds")
  b_file <- file.path(out_dir, "Panel_b_genus25_plot.rds")
  cd_dir <- data_dir
  order_file <- file.path(cd_dir, "panel_c_d_display_order.tsv")
  values_file <- file.path(cd_dir, "panel_c_d_sample_values.tsv.gz")
  metadata_file <- file.path(dirname(data_dir), "statiscal", "aligned_raw_matrices.rds")
  a_script <- file.path(script_dir, "plot_figure1a_tree_faith_pd_in_R.R")
  b_script <- file.path(script_dir, "plot_tarsier_stacked_bars_in_R.R")

  # Rebuild a/b with the font settings above before assembling Figure 1.
  rebuild_a_b <- isTRUE(show_a_background)  # alternate uses saved plots without overwriting them
  point_colour <- "#BDBDBD"  # Other primates: hollow grey points; preserve point sizes
  focal_point_colour <- "#E64B35"  # restore C. bancanus point outlines
  # Keep the existing group metadata; points no longer encode diet.
  diet_colours <- c(`C. bancanus` = "#E64B35", Folivore = "#00A087",
                    `Other herbivores` = "#7E6148",
                    Frugivore = "#8491B4", Omnivore = "#3C5488")

  # Layout controls (inches). The upper left/right widths are exactly 3.5:1.5.
  a_width_weight <- 3.5
  right_width_weight <- 1.5
  a_width_in <- 16.25
  page_width_in <- a_width_in * (a_width_weight + right_width_weight) / a_width_weight
  right_width_in <- page_width_in - a_width_in
  b_height_in <- 5.8
  between_rows_in <- 0.05  # gap above d; reducing this shortens the page only
  top_tag_band_in <- 0.45
  c_tag_band_in <- 0.35
  d_tag_band_in <- 0.35
  # Preserve the near-square small-panel proportions of the complete c/d sheets.
  original_panel_width_mm <- 215 / 7
  c_panel_row_height_in <- (right_width_in / 2) * ((230 / 8) / original_panel_width_mm)
  d_panel_row_height_in <- (page_width_in / 7) * ((86 / 3) / original_panel_width_mm)
  c_height_in <- 3 * c_panel_row_height_in + c_tag_band_in
  d_height_in <- d_panel_row_height_in + d_tag_band_in
  upper_height_in <- b_height_in + c_height_in
  page_height_in <- d_height_in + between_rows_in + upper_height_in +
                    top_tag_band_in
  upper_bottom_in <- d_height_in + between_rows_in
  panel_tag_pt <- font_settings$panel_letter_pt
  font_family <- font_settings$font_family

  pkgs <- c("ggplot2", "ggh4x", "data.table", "grid", "svglite", "ragg",
            "jsonlite")
  for (pkg in pkgs) if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
  for (path in c(a_script, b_script, order_file, values_file, metadata_file))
    if (!file.exists(path)) stop("Missing input: ", path)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  if (rebuild_a_b) {
    previous_font_settings <- getOption("figure1_font_settings")
    options(figure1_font_settings = font_settings)
    tryCatch({
      source(a_script, local = TRUE)
      source(b_script, local = TRUE)
    }, finally = options(figure1_font_settings = previous_font_settings))
  }
  if (!file.exists(a_file) || !file.exists(b_file)) stop("Missing a/b plots")
  a <- readRDS(a_file)
  b <- readRDS(b_file)
  if (!inherits(a, "ggplot") || !inherits(b, "ggplot")) stop("a/b plot objects are invalid")
  if (!isTRUE(show_a_background)) {
    # The first rectangle layer is the broad primate-group background.
    # The separate coloured strip is another layer and is preserved.
    stopifnot(inherits(a$layers[[1L]]$geom, "GeomRect"),
              identical(rlang::get_expr(a$layers[[1L]]$mapping$xmin), 0))
    a$layers <- a$layers[-1L]
    a_stem <- file.path(out_dir, "Panel_a")
    grDevices::pdf(paste0(a_stem, ".pdf"), width = 16.25, height = 14.5,
                   family = font_family, useDingbats = FALSE)
    print(a); grDevices::dev.off()
    svglite::svglite(paste0(a_stem, ".svg"), width = 16.25, height = 14.5,
                     system_fonts = list(sans = font_family))
    print(a); grDevices::dev.off()
    ragg::agg_png(paste0(a_stem, ".png"), width = 16.25, height = 14.5,
                 units = "in", res = 300)
    print(a); grDevices::dev.off()
  }


  order <- data.table::fread(order_file)
  values <- data.table::fread(values_file)
  values[display_group == "Others", display_group := "Other primates"]
  meta <- readRDS(metadata_file)$meta
  stopifnot(nrow(meta) == 547L, !anyDuplicated(meta$sample_id),
            setequal(unique(values$sample_id), meta$sample_id),
            all(values$host_species == meta$host_species[match(values$sample_id, meta$sample_id)]))
  diet_key <- c(Folivore = "Folivore", Frugivore = "Frugivore",
                Omnivore = "Omnivore", Insectivore = "C. bancanus",
                `Other herbivores (Frug/Fol or Frug/Gum)` = "Other herbivores")
  meta$plot_diet <- unname(diet_key[meta$diet])
  stopifnot(!anyNA(meta$plot_diet),
            identical(unname(table(meta$plot_diet)["C. bancanus"]), 4L),
            setequal(meta$plot_diet, names(diet_colours)))
  stopifnot(all(c("feature_type", "display_order", "Feature ID", "plot_label",
                  "example_panel", "has_species_name") %in% names(order)),
            all(c("feature_type", "feature_id", "sample_id", "display_group",
                  "TPM", "ln_tpm_plus_1") %in% names(values)))
  data.table::setorder(order, feature_type, display_order)
  # Explicit Q1 examples, including the three selected chitin-related candidates.
  source(file.path(script_dir, "prepare_figure1c_candidates.R"), local = TRUE)
  c_candidates <- prepare_figure1c_candidates(file.path(dirname(data_dir), "statiscal"), values)
  c_info <- c_candidates$info
  values <- c_candidates$values
  d_info <- order[feature_type == "genus" & example_panel == TRUE]
  stopifnot(nrow(c_info) == 6L, all(c_info$has_species_name),
            nrow(d_info) == 7L, identical(d_info$display_order, 1:7))
  # Preserve the selected features; arrange each panel alphabetically by its title.
  c_info <- c_info[base::order(tolower(plot_label), `Feature ID`, method = "radix")]
  d_info <- d_info[base::order(tolower(plot_label), `Feature ID`, method = "radix")]
  c_info[, `:=`(Figure2_panel = "c", Figure2_display_order = seq_len(.N))]
  d_info[, `:=`(Figure2_panel = "d", Figure2_display_order = seq_len(.N))]
  c_ids <- c_info[["Feature ID"]]
  d_ids <- d_info[["Feature ID"]]
  data.table::fwrite(data.table::rbindlist(list(c_info, d_info), fill = TRUE),
                     file.path(out_dir, "Figure2_c_d_selected_features.tsv"), sep = "\t")

  make_feature_plot <- function(type, info, columns, fonts) {
    ids <- info[["Feature ID"]]
    dat <- data.table::copy(values[feature_type == type & feature_id %in% ids])
    stopifnot(nrow(dat) == 547L * length(ids),
              all(table(dat$feature_id) == 547L),
              all(is.finite(dat$ln_tpm_plus_1)),
              max(abs(dat$ln_tpm_plus_1 - log1p(dat$TPM))) < 1e-9,
              all(dat[, .(n_tarsier = sum(display_group == "C. bancanus"),
                          n_others = sum(display_group == "Other primates")), by = feature_id][,
                      n_tarsier == 4L & n_others == 543L]))
    labels <- info$plot_label  # Keep SGB species and genus names on one line.
    dat[, plot_label := factor(labels[match(feature_id, ids)], levels = labels)]
    dat[, display_group := factor(display_group, levels = c("C. bancanus", "Other primates"))]
    dat[, plot_diet := factor(meta$plot_diet[match(sample_id, meta$sample_id)],
                              levels = names(diet_colours))]
    stopifnot(!anyNA(dat$plot_diet),
              all(dat[display_group == "C. bancanus", plot_diet == "C. bancanus"]),
              all(dat[display_group == "Other primates", plot_diet != "C. bancanus"]))
    box_colours <- c("C. bancanus" = diet_colours[["C. bancanus"]],
                     `Other primates` = "#B9BFC5")
    ggplot2::ggplot(dat, ggplot2::aes(display_group, ln_tpm_plus_1,
                                      fill = display_group)) +
      ggplot2::geom_boxplot(width = .34, outlier.shape = NA, linewidth = .34,
                           alpha = .23, colour = "#3B4045", show.legend = FALSE) +
      ggplot2::geom_point(data = dat[display_group == "Other primates"],
        position = ggplot2::position_jitter(width = .13, height = 0, seed = 20261204),
               shape = 1, colour = point_colour, size = .8, stroke = .15, alpha = 1,
        show.legend = FALSE) +
      ggplot2::geom_point(data = dat[display_group == "C. bancanus"],
        position = ggplot2::position_jitter(width = .09, height = 0, seed = 20261205),
        shape = 21, fill = "white", colour = focal_point_colour,
               stroke = .65, size = 2.3, show.legend = FALSE) +
      ggh4x::facet_wrap2(~plot_label, ncol = columns, scales = "free_y",
                         axes = if (type == "sgb") "all" else "y",
                         remove_labels = "none", trim_blank = FALSE,
        strip = ggh4x::strip_themed(text_x = ggh4x::elem_list_text(
          face = if (type == "sgb") ifelse(info$has_species_name, "italic", "plain")
                 else rep("italic", length(ids)), size = fonts$strip_text_pt))) +
      ggplot2::scale_fill_manual(values = box_colours, drop = FALSE) +
      ggplot2::scale_x_discrete(drop = FALSE, labels = expression(italic("C. bancanus"), "Other primates")) +
      ggplot2::scale_y_continuous(n.breaks = 3,
                                 labels = scales::label_number(),
                                 expand = ggplot2::expansion(mult = c(.015, .10))) +
      ggplot2::labs(x = NULL, y = "ln(TPM + 1)") +
      ggplot2::theme_classic(base_size = fonts$base_text_pt,
                             base_family = font_family) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(
          size = fonts$x_axis_text_pt, angle = fonts$x_axis_angle_deg,
          hjust = if (fonts$x_axis_angle_deg == 0) 0.5 else 1,
          vjust = if (fonts$x_axis_angle_deg == 0) 0.5 else 1),
        axis.text.y = ggplot2::element_text(size = fonts$y_axis_text_pt),
        axis.title.y = ggplot2::element_text(size = fonts$y_axis_title_pt),
        axis.ticks = ggplot2::element_line(linewidth = .3),
        axis.line = ggplot2::element_line(linewidth = .32),
        strip.background = ggplot2::element_blank(),
        strip.text = ggplot2::element_text(size = fonts$strip_text_pt),
        panel.spacing.x = grid::unit(3, "mm"),
        panel.spacing.y = grid::unit(4, "mm"),
        legend.position = "none",
        plot.margin = ggplot2::margin(4, 5, 4, 5))
  }
  c <- make_feature_plot("sgb", c_info, columns = 2L, fonts = font_settings$c)
  d <- make_feature_plot("genus", d_info, columns = 7L, fonts = font_settings$d)

  draw_plot_at <- function(plot, x, y, width, height) {
    grid::pushViewport(grid::viewport(x = grid::unit(x, "in"),
      y = grid::unit(y, "in"), width = grid::unit(width, "in"),
      height = grid::unit(height, "in"), just = c("left", "bottom")))
    grid::grid.draw(ggplot2::ggplotGrob(plot))
    grid::popViewport()
  }
  draw_tag <- function(letter, x, y) {
    grid::grid.text(letter, x = grid::unit(x, "in"),
      y = grid::unit(y, "in"), just = c("left", "top"),
      gp = grid::gpar(fontfamily = font_family, fontsize = panel_tag_pt,
                      fontface = "bold"))
  }
  draw_figure <- function() {
    grid::grid.newpage()
    draw_plot_at(a, 0, upper_bottom_in, a_width_in, upper_height_in)
    draw_plot_at(b, a_width_in, upper_bottom_in + c_height_in,
                 right_width_in, b_height_in)
    draw_plot_at(c, a_width_in, upper_bottom_in, right_width_in,
                 c_height_in - c_tag_band_in)
    draw_plot_at(d, 0, 0, page_width_in, d_height_in - d_tag_band_in)
    draw_tag("a", 0.12, page_height_in - 0.12)
    draw_tag("b", a_width_in + 0.12, page_height_in - 0.12)
    draw_tag("c", a_width_in + 0.12,
             upper_bottom_in + c_height_in - 0.07)
    draw_tag("d", 0.12, d_height_in - 0.07)
  }

  stem <- file.path(out_dir, if (isTRUE(show_a_background)) "Figure2_original" else "Figure2_original_white")
  box <- function(id, x0, y0, x1, y1, row0, row1, col0, col1) {
    list(id = id, bbox_pt = c(x0, y0, x1, y1) * 72,
         grid_id = "figure1-grid", row_start = row0, row_stop = row1,
         col_start = col0, col_stop = col1)
  }
  manifest <- list(schema_version = 1L, backend = "r-grid",
    figure = list(width_pt = page_width_in * 72,
                  height_pt = page_height_in * 72),
    panels = list(
      box("a", 0, upper_bottom_in, a_width_in,
          upper_bottom_in + upper_height_in, 0L, 2L, 0L, 1L),
      box("b", a_width_in, upper_bottom_in + c_height_in,
          page_width_in, upper_bottom_in + upper_height_in, 0L, 1L, 1L, 2L),
      box("c", a_width_in, upper_bottom_in, page_width_in,
          upper_bottom_in + c_height_in, 1L, 2L, 1L, 2L),
      box("d", 0, 0, page_width_in, d_height_in, 2L, 3L, 0L, 2L)),
    column_groups = list(c("b", "c")),
    exemptions = list(list(panels = c("a", "b", "c", "d"),
      checks = "panel-width",
      reason = "The upper row is intentionally 3.5:1.5, and d spans both columns.")))
  manifest_file <- paste0(stem, "_alignment_layout.json")
  report_file <- paste0(stem, "_alignment_report.json")
  jsonlite::write_json(manifest, manifest_file, auto_unbox = TRUE,
                       pretty = TRUE, digits = NA)
  audit_script <- file.path(script_dir, "audit_panel_alignment.py")
  audit <- system2(Sys.which("python3"),
    c(shQuote(audit_script), shQuote(manifest_file), "--json-out",
      shQuote(report_file), "--strict"), stdout = TRUE, stderr = TRUE)
  if (!is.null(attr(audit, "status")) && attr(audit, "status") != 0L)
    stop("Figure 1 alignment failed: ", paste(audit, collapse = "\n"))

  grDevices::pdf(paste0(stem, ".pdf"), width = page_width_in,
                 height = page_height_in, family = font_family,
                 useDingbats = FALSE)
  draw_figure()
  grDevices::dev.off()
  svglite::svglite(paste0(stem, ".svg"), width = page_width_in,
                   height = page_height_in,
                   system_fonts = list(sans = font_family))
  draw_figure()
  grDevices::dev.off()
  ragg::agg_png(paste0(stem, ".png"), width = page_width_in,
                height = page_height_in, units = "in", res = 300)
  draw_figure()
  grDevices::dev.off()
  message("Saved Figure 1 a-d at ", stem)
})
