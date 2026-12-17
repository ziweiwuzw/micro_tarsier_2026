# Source in R or RStudio. One panel per genus; one dot per sample.
# The ordinate is log(TPM + 1) of genus TPM summed from constituent SGBs.

plot_settings <- list(
  genera_per_page = 16L,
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
  derived <- file.path(project, "data/figure4/derived/genus")
  page_out <- file.path(out, "pages")
  dir.create(page_out, recursive = TRUE, showWarnings = FALSE)
  dir.create(derived, recursive = TRUE, showWarnings = FALSE)
  group_dir <- file.path(project, "data/statiscal/three_group_limma/genus")
  matrices_file <- file.path(project, "data/statiscal/aligned_raw_matrices.rds")
  sample_file <- file.path(project, "data/meta/sample_x_sgb_tpm.tsv")

  selected <- rbindlist(lapply(c("Western", "Omnivores", "Herbivores"),
    function(group) {
      z <- fread(file.path(group_dir,
                           paste0(group, "_higher_than_both_genera.csv")))
      stopifnot(all(z$significant_group == group))
      z
    }), use.names = TRUE, fill = TRUE)
  stopifnot(nrow(selected) == 93L, !anyDuplicated(selected$genus_id),
            selected[significant_group == "Western", .N] == 78L,
            selected[significant_group == "Omnivores", .N] == 12L,
            selected[significant_group == "Herbivores", .N] == 3L)
  old_q2 <- fread(file.path(project,
    "data/statiscal/genus_Q2_focal_higher_both_summary.tsv"))
  stopifnot(setequal(selected[significant_group == "Western", genus_id],
                     old_q2[["Feature ID"]]))
  selected[, figure_set := ifelse(significant_group == "Western",
                                  "focal_78", "others_15")]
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
  setorder(selected, plot_order, -sort_effect, genus_id)
  selected[, page := ceiling(seq_len(.N) / plot_settings$genera_per_page),
           by = figure_set]
  stopifnot(!any(grepl("\n", selected$genus_id, fixed = TRUE)))
  named_order <- selected[grepl("^[A-Z][a-z]+(_[A-Z])?$", genus_id),
                          .(genus_id)]
  stopifnot(nrow(named_order) == 67L, !anyNA(named_order$genus_id),
            all(nzchar(named_order$genus_id)))
  setorder(named_order, genus_id)
  named_order[, named_page := ceiling(seq_len(.N) /
                                       plot_settings$genera_per_page)]
  fwrite(named_order, file.path(derived, "67_named_genus_panel_index.tsv"),
         sep = "\t")
  fwrite(selected[, .(genus_id, genus, family, figure_set,
                      significant_group, page, sort_effect,
                      Focal_vs_Herbivores_ln_difference,
                      Focal_vs_Herbivores_q_bonferroni,
                      Focal_vs_Omnivores_ln_difference,
                      Focal_vs_Omnivores_q_bonferroni,
                      Omnivores_vs_Herbivores_ln_difference,
                      Omnivores_vs_Herbivores_q_bonferroni)],
         file.path(derived, "93_genus_panel_index.tsv"), sep = "\t")

  aligned <- readRDS(matrices_file)
  meta <- as.data.table(aligned$meta)
  genus_tpm <- aligned$genus
  stopifnot(nrow(meta) == 547L, nrow(genus_tpm) == 547L,
            ncol(genus_tpm) == 708L, !anyDuplicated(meta$sample_id),
            all(selected$genus_id %in% colnames(genus_tpm)),
            all(is.finite(genus_tpm) & genus_tpm >= 0))
  input_ids <- fread(sample_file, select = "sample_id")$sample_id
  stopifnot(identical(as.character(meta$sample_id),
                      as.character(input_ids)))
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

  values <- as.data.table(genus_tpm[, selected$genus_id, drop = FALSE])
  values[, sample_id := meta$sample_id]
  long <- melt(values, id.vars = "sample_id",
               measure.vars = selected$genus_id,
               variable.name = "genus_id", value.name = "TPM")
  long <- merge(long, meta[, .(sample_id, host_species, plot_group)],
                by = "sample_id", all.x = TRUE)
  stopifnot(nrow(long) == 547L * 93L,
            all(is.finite(long$TPM) & long$TPM >= 0),
            !anyNA(long$plot_group))
  long[, log_TPM_plus_1 := log1p(TPM)]
  long[, figure_set := selected$figure_set[
    match(as.character(genus_id), selected$genus_id)]]
  long[, page := selected$page[
    match(as.character(genus_id), selected$genus_id)]]
  long[, plot_group := factor(plot_group, levels = group_order)]
  fwrite(long[, .(sample_id, host_species, plot_group, genus_id,
                  TPM, log_TPM_plus_1, figure_set, page)],
         file.path(derived, "plotted_93_sample_genus_log_TPM_plus_1.tsv.gz"),
         sep = "\t")

  x_names <- c(Focal = "<i>C.<br>bancanus</i>", Folivore = "Folivore",
               `Other herbivores` = "Other<br>herbivores",
               Frugivores = "Frugivore", Omnivores = "Omnivore")
  x_labels <- setNames(sprintf("<span style='color:%s'>%s</span>",
    group_colours[group_order], x_names[group_order]), group_order)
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
      named_ids <- named_order[named_page == page_number, genus_id]
      selected[match(named_ids, genus_id)]
    } else selected[figure_set == set_name & page == page_number]
    stopifnot(nrow(page_selected) >= 1L,
              nrow(page_selected) <= plot_settings$genera_per_page)
    d <- copy(long[genus_id %in% page_selected$genus_id])
    labels <- page_selected$genus_id
    d[, facet_label := factor(genus_id, levels = labels)]
    strip_colours <- unname(title_colours[page_selected$significant_group])
    strip_sizes <- pmin(plot_settings$facet_text_pt,
                        pmax(6, plot_settings$facet_text_pt * 20 /
                               pmax(nchar(labels), 20)))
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
                             colour = strip_colours,
                             face = rep("italic", length(labels)),
                             size = strip_sizes))) +
      scale_fill_manual(values = group_colours, breaks = group_order,
                        name = NULL, guide = "none") +
      scale_x_discrete(labels = x_labels, expand = expansion(add = 0.55)) +
      scale_y_continuous(labels = scales::label_number_auto(),
                         expand = expansion(mult = c(0.02, 0.12))) +
      labs(x = NULL, y = "log(TPM + 1)") +
      theme_classic(base_size = 9.5, base_family = "Helvetica") +
      theme(strip.text = element_text(size = plot_settings$facet_text_pt),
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
  render_set <- function(set_name) {
    n_pages <- selected[figure_set == set_name, max(page)]
    lapply(seq_len(n_pages), function(i) make_page(set_name, i))
  }
  focal_grobs <- render_set("focal_78")
  other_grobs <- render_set("others_15")
  all_grobs <- c(focal_grobs, other_grobs)
  save_book <- function(page_grobs, prefix) {
    for (page in seq_along(page_grobs)) {
      stem <- file.path(page_out, sprintf("%s_page%02d", prefix, page))
      svglite::svglite(paste0(stem, ".svg"), width = width_in,
                       height = height_in,
                       system_fonts = list(sans = "Helvetica"))
      grid.newpage(); grid.draw(page_grobs[[page]]); grDevices::dev.off()
      ragg::agg_png(paste0(stem, ".png"), width = width_in,
                    height = height_in, units = "in", res = plot_settings$png_dpi)
      grid.newpage(); grid.draw(page_grobs[[page]]); grDevices::dev.off()
    }
    combined_pdf <- file.path(out, paste0(prefix, ".pdf"))
    grDevices::pdf(combined_pdf, width = width_in, height = height_in,
                   family = "Helvetica", useDingbats = FALSE, onefile = TRUE)
    for (g in page_grobs) {
      grid.newpage(); grid.draw(g)
    }
    grDevices::dev.off()
    message("Wrote ", combined_pdf)
    invisible(combined_pdf)
  }
  save_book(all_grobs, "Figure4cdsupplement_93_genera")
  named_grobs <- lapply(seq_len(max(named_order$named_page)),
                        function(i) make_page("named", i, named_only = TRUE))
  save_book(named_grobs, "Figure4cdsupplement_67_named_genera")
})
