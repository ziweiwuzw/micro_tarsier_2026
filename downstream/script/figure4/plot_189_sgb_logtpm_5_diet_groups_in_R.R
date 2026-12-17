# Source in R or RStudio. Draw separate 157- and 32-SGB books, then combine.
# Each dot is one sample's log(TPM + 1) for one SGB.

plot_settings <- list(
  sgb_per_page = 16L,
  columns = 4L,
  page_width_mm = 220,
  panel_height_mm = 47,
  page_extra_height_mm = 19,
  point_size_mm = 0.9,
  axis_group_text_pt = 5.2,
  facet_text_pt = 7.5,
  png_dpi = 300
)

local({
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggh4x)
    library(ggtext)
    library(gtable)
    library(grid)
    library(svglite)
    library(ragg)
  })

  source_paths <- vapply(sys.frames(), function(frame)
    if (exists("ofile", envir = frame, inherits = FALSE))
      as.character(get("ofile", envir = frame)) else "", character(1))
  source_paths <- source_paths[nzchar(source_paths)]
  script_file <- if (length(source_paths)) tail(source_paths, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  stopifnot(length(script_file) == 1L, nzchar(script_file), file.exists(script_file))
  project <- normalizePath(file.path(dirname(normalizePath(script_file)), "../.."))
  out <- file.path(project, "Figure4/figure4cdsupplement")
  derived <- file.path(project, "data/figure4/derived/sgb")
  page_out <- file.path(out, "pages")
  dir.create(page_out, recursive = TRUE, showWarnings = FALSE)
  dir.create(derived, recursive = TRUE, showWarnings = FALSE)
  group_dir <- file.path(project, "data/statiscal/three_group_limma")
  tpm_file <- file.path(project, "data/meta/sample_x_sgb_tpm.tsv")
  metadata_file <- file.path(project, "data/meta/analysis_metadata.tsv")

  selected <- rbindlist(lapply(c("Western", "Omnivores", "Herbivores"), function(z) {
    x <- fread(file.path(group_dir, paste0(z, "_higher_than_both_SGBs.csv")))
    stopifnot(all(x$significant_group == z))
    x
  }), use.names = TRUE, fill = TRUE)
  stopifnot(nrow(selected) == 189L, !anyDuplicated(selected$sgb_id),
            selected[significant_group == "Western", .N] == 157L,
            selected[significant_group == "Omnivores", .N] == 30L,
            selected[significant_group == "Herbivores", .N] == 2L)
  selected[, figure_set := ifelse(significant_group == "Western",
                                  "focal_157", "others_32")]
  selected[, plot_order := fcase(significant_group == "Western", 1L,
                                 significant_group == "Omnivores", 2L,
                                 significant_group == "Herbivores", 3L)]
  selected[, sort_effect := fcase(
    significant_group == "Western",
      pmin(Focal_vs_Herbivores_ln_difference,
           Focal_vs_Omnivores_ln_difference),
    significant_group == "Omnivores",
      Omnivores_vs_Herbivores_ln_difference,
    significant_group == "Herbivores",
      -Omnivores_vs_Herbivores_ln_difference)]
  setorder(selected, plot_order, -sort_effect, sgb_id)
  selected[, page := ceiling(seq_len(.N) / plot_settings$sgb_per_page),
           by = figure_set]
  selected[, species_clean := trimws(sub("^s__", "", species))]
  selected[is.na(species_clean) | !nzchar(species_clean),
           species_clean := NA_character_]
  selected[, facet_species := fifelse(is.na(species_clean),
                                      sgb_id, species_clean)]
  named_order <- selected[!is.na(species_clean), .(sgb_id, species_clean)]
  setorder(named_order, species_clean, sgb_id)
  named_order[, named_page := ceiling(seq_len(.N) /
                                       plot_settings$sgb_per_page)]
  selected[, named_page := named_order$named_page[
    match(sgb_id, named_order$sgb_id)]]
  stopifnot(sum(!is.na(selected$species_clean)) == 59L,
            !anyDuplicated(selected$facet_species),
            !any(grepl("\n", selected$facet_species, fixed = TRUE)))
  fwrite(selected[, .(sgb_id, figure_set, significant_group, genus, species,
                      facet_species, named_page,
                      Omnivores_vs_Herbivores_ln_difference,
                      Omnivores_vs_Herbivores_q_bonferroni, page)],
         file.path(derived, "189_SGB_panel_index.tsv"), sep = "\t")
  fwrite(selected[match(named_order$sgb_id, sgb_id),
                  .(sgb_id, figure_set, significant_group,
                    species_name = facet_species, named_page)],
         file.path(derived, "59_species_named_SGB_panel_index.tsv"), sep = "\t")

  meta <- fread(metadata_file,
                select = c("sample_id", "host_species", "diet"))
  stopifnot(nrow(meta) == 547L, !anyDuplicated(meta$sample_id))
  meta[, plot_group := fcase(
    host_species == "Cephalopachus_bancanus", "Focal",
    diet == "Folivore", "Folivore",
    diet == "Other herbivores (Frug/Fol or Frug/Gum)", "Other herbivores",
    diet == "Frugivore", "Frugivores",
    diet == "Omnivore", "Omnivores",
    default = NA_character_)]
  group_order <- c("Focal", "Folivore", "Other herbivores",
                   "Frugivores", "Omnivores")
  group_colours <- c(Focal = "#E64B35", Folivore = "#00A087",
                     `Other herbivores` = "#7E6148",
                     Frugivores = "#8491B4", Omnivores = "#3C5488")
  stopifnot(!anyNA(meta$plot_group),
            identical(as.integer(table(factor(meta$plot_group,
                                           levels = group_order))),
                      c(4L, 62L, 190L, 267L, 24L)))
  fwrite(meta[, .(sample_id, host_species, plot_group)],
         file.path(derived, "547_sample_diet_groups.tsv"), sep = "\t")

  abund <- fread(tpm_file, select = c("sample_id", selected$sgb_id))
  stopifnot(nrow(abund) == 547L, !anyDuplicated(abund$sample_id),
            setequal(abund$sample_id, meta$sample_id))
  long <- melt(abund, id.vars = "sample_id",
               measure.vars = selected$sgb_id,
               variable.name = "sgb_id", value.name = "TPM")
  long <- merge(long, meta, by = "sample_id", all.x = TRUE)
  stopifnot(nrow(long) == 547L * 189L,
            all(is.finite(long$TPM) & long$TPM >= 0),
            !anyNA(long$plot_group))
  long[, log_TPM_plus_1 := log1p(TPM)]
  long[, figure_set := selected$figure_set[
    match(as.character(sgb_id), selected$sgb_id)]]
  long[, page := selected$page[match(as.character(sgb_id), selected$sgb_id)]]
  long[, facet_species := selected$facet_species[
    match(as.character(sgb_id), selected$sgb_id)]]
  long[, plot_group := factor(plot_group, levels = group_order)]
  fwrite(long[, .(sample_id, host_species, plot_group, sgb_id, TPM,
                  log_TPM_plus_1, figure_set, page)],
         file.path(derived, "plotted_189_sample_SGB_log_TPM_plus_1.tsv.gz"), sep = "\t")

  x_names <- c(Focal = "<i>C.<br>bancanus</i>", Folivore = "Folivore",
               `Other herbivores` = "Other<br>herbivores",
               Frugivores = "Frugivore", Omnivores = "Omnivore")
  x_labels <- setNames(sprintf("<span style='color:%s'>%s</span>",
    group_colours[group_order], x_names[group_order]), group_order)

  # This is the same three-category herbivore brace geometry used by the
  # reference five-group sample-level plotting script.
  herbivore_brace <- grobTree(
    xsplineGrob(
      x = unit(c(.205, .214, .245, .43, .48, .5, .52, .57,
                 .755, .786, .795), "npc"),
      y = unit(c(-5.0, -5.5, -6.0, -6.0, -6.5, -8.0,
                 -6.5, -6.0, -6.0, -5.5, -5.0), "mm"),
      shape = 0.5, open = TRUE,
      gp = gpar(col = "#555555", lwd = 0.75)),
    textGrob("Herbivores", x = .5, y = unit(-10.5, "mm"),
             gp = gpar(col = "#79B58B", fontsize = 6,
                       fontfamily = "Helvetica"))
  )

  title_colours <- c(Western = group_colours[["Focal"]],
                     Omnivores = group_colours[["Omnivores"]],
                     Herbivores = "#79B58B")
  make_page <- function(set_name, page_number, named_only = FALSE) {
    page_selected <- if (named_only) {
      named_ids <- named_order[named_page == page_number, sgb_id]
      selected[match(named_ids, sgb_id)]
    } else selected[figure_set == set_name & page == page_number]
    stopifnot(nrow(page_selected) >= 1L,
              nrow(page_selected) <= plot_settings$sgb_per_page)
    d <- copy(long[sgb_id %in% page_selected$sgb_id])
    labels <- page_selected$facet_species
    strip_colours <- unname(title_colours[page_selected$significant_group])
    strip_faces <- ifelse(is.na(page_selected$species_clean), "plain", "italic")
    strip_sizes <- pmin(plot_settings$facet_text_pt,
                        pmax(5.5, plot_settings$facet_text_pt * 23 /
                               pmax(nchar(labels), 23)))
    d[, facet_label := factor(facet_species, levels = labels)]
    set.seed(220702)
    p <- ggplot(d, aes(plot_group, log_TPM_plus_1, fill = plot_group)) +
      geom_boxplot(width = 0.34, outlier.shape = NA, linewidth = 0.35,
                   alpha = 0.20, colour = "#303030") +
      geom_point(data = d[host_species != "Cephalopachus_bancanus"],
                 position = position_jitter(width = 0.13, height = 0,
                                            seed = 220702),
                 shape = 21, colour = "#303030", stroke = 0.09,
                 size = plot_settings$point_size_mm, alpha = 0.40,
                 show.legend = FALSE) +
      geom_point(data = d[host_species == "Cephalopachus_bancanus"],
                 position = position_jitter(width = 0.11, height = 0,
                                            seed = 220702),
                 shape = 21, fill = "white", colour = group_colours[["Focal"]],
                 stroke = 0.45, size = 1.65, show.legend = FALSE) +
      ggh4x::facet_wrap2(~facet_label, ncol = plot_settings$columns,
                         nrow = 4L, scales = "free_y", axes = "x",
                         remove_labels = "none", trim_blank = FALSE,
                         strip = ggh4x::strip_themed(
                           text_x = ggh4x::elem_list_text(
                             colour = strip_colours, face = strip_faces,
                             size = strip_sizes,
                             lineheight = 0.85))) +
      scale_fill_manual(values = group_colours, breaks = group_order,
                        name = NULL, guide = "none") +
      scale_x_discrete(labels = x_labels, expand = expansion(add = 0.55)) +
      scale_y_continuous(labels = scales::label_number_auto(),
                         expand = expansion(mult = c(0.02, 0.12))) +
      labs(x = NULL, y = "log(TPM + 1)") +
      theme_classic(base_size = 9.5, base_family = "Helvetica") +
      theme(strip.text = element_text(size = plot_settings$facet_text_pt,
                                      lineheight = 0.85),
            strip.background = element_blank(),
            axis.text.x = ggtext::element_markdown(
              size = plot_settings$axis_group_text_pt,
              angle = 0, hjust = 0.5, vjust = 1, lineheight = 1.15),
            axis.text.y = element_text(size = 6.8),
            axis.title.y = element_text(size = 9),
            panel.spacing.x = unit(2, "mm"),
            panel.spacing.y = unit(15, "mm"),
            plot.margin = margin(4, 4, 18, 4, "mm"))
    g <- ggplotGrob(p)
    panels <- g$layout[grepl("^panel-[0-9]+(?:-[0-9]+)?$",
                             g$layout$name), , drop = FALSE]
    stopifnot(nrow(panels) >= nrow(page_selected))
    for (i in seq_len(nrow(page_selected))) {
      loc <- panels[i, ]
      g <- gtable_add_grob(g, herbivore_brace,
                           t = loc$t, b = loc$b, l = loc$l, r = loc$r,
                           z = Inf, clip = "off",
                           name = paste0("herbivore_brace_", i))
    }
    g
  }

  width_in <- plot_settings$page_width_mm / 25.4
  height_in <- (plot_settings$page_extra_height_mm +
                  4L * plot_settings$panel_height_mm) / 25.4
  save_book <- function(page_grobs, prefix) {
    for (page in seq_along(page_grobs)) {
      g <- page_grobs[[page]]
      stem <- file.path(page_out, sprintf("%s_page%02d", prefix, page))
      svglite::svglite(paste0(stem, ".svg"), width = width_in,
                       height = height_in,
                       system_fonts = list(sans = "Helvetica"))
      grid.newpage(); grid.draw(g); grDevices::dev.off()
      ragg::agg_png(paste0(stem, ".png"), width = width_in,
                    height = height_in, units = "in", res = plot_settings$png_dpi)
      grid.newpage(); grid.draw(g); grDevices::dev.off()
    }
    book_pdf <- file.path(out, paste0(prefix, ".pdf"))
    grDevices::pdf(book_pdf, width = width_in, height = height_in,
                   family = "Helvetica", useDingbats = FALSE,
                   onefile = TRUE)
    for (g in page_grobs) {
      grid.newpage()
      grid.draw(g)
    }
    grDevices::dev.off()
    message("Wrote ", book_pdf)
    invisible(book_pdf)
  }
  render_set <- function(set_name, prefix) {
    n_pages <- selected[figure_set == set_name, max(page)]
    page_grobs <- lapply(seq_len(n_pages), function(i) make_page(set_name, i))
    save_book(page_grobs, prefix)
  }
  render_set("focal_157", "Figure4cdsupplement_157_Western_SGB")
  render_set("others_32", "Figure4cdsupplement_32_omnivore_herbivore_SGB")
  named_grobs <- lapply(seq_len(max(named_order$named_page)),
                        function(i) make_page("named", i, named_only = TRUE))
  save_book(named_grobs, "Figure4cdsupplement_59_named_species_SGB")
  invisible(NULL)
})
