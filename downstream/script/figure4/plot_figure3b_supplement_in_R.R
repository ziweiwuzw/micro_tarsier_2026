# Split the existing Figure 4 four-distance supplement into SGB and KO pairs.
# Scientific inputs and plotting functions match the transferred project.

figure3b_supp_settings <- list(
  project_root = Sys.getenv('FIGURE3_PROJECT_ROOT',
    normalizePath(Sys.getenv("TARSIER_ROOT", "."))),
  four_width_in = 24.77,
  four_height_in = 32,
  six_width_in = 32.71,
  six_height_in = 52,
  pair_width_in = 24.77,
  pair_height_in = 16,
  sgb_ko_four_width_in = 24.77,
  sgb_ko_four_height_in = 32,
  diet_stats_text_pt = 15,
  row_title_text_pt = 20,
  distance_title_text_pt = 15,
  four_column_widths = c(1.65, 2.25, 0.95),
  six_column_widths = c(2.4, 3.0, 1.50),
  pair_column_widths = c(1.65, 2.25, 0.95),
  tree_x_limits = c(-0.02, 1.02),
  tree_gap_shift = 0.05,
  min_support_percent = 75,
  species_label_mm = 5.4,
  pca_text_pt = 22,
  rf_text_pt = 15,
  pca_label_box_padding = 0.6,
  pca_label_force = 30,
  tree_label_mm = 4.8,
  support_label_mm = 5.6,
  png_dpi = 300
)

script_arg <- grep('^--file=', commandArgs(trailingOnly = FALSE), value = TRUE)
script_home <- if (length(script_arg))
  dirname(normalizePath(sub('^--file=', '', script_arg[[1]]))) else getwd()
options(figure3b.derived_dir = Sys.getenv('FIGURE4_484_DERIVED',
          file.path(figure3b_supp_settings$project_root,
                    'data/figure4/four_distances')),
        figure3b.output_dir = file.path(figure3b_supp_settings$project_root,"Figure4/figure4bsupplement"))
source(file.path(script_home, 'panel_alignment_nested.R'))

local({
  suppressPackageStartupMessages({
    library(data.table)
    library(ggplot2)
    library(ggtree)
    library(ggrepel)
    library(patchwork)
    library(ape)
    library(phangorn)
    library(svglite)
    library(ragg)
  })

  project <- normalizePath(path.expand(figure3b_supp_settings$project_root),
                           mustWork = TRUE)
  script_dir <- script_home
  out <- getOption('figure3b.output_dir', script_home)
  derived <- getOption('figure3b.derived_dir',
                        file.path(project, 'data/figure4/derived'))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)

  cache <- readRDS(file.path(derived, "figure_plot_cache.rds"))
  diet_tests <- fread(file.path(derived, 'Figure3b_diet_tests_5_4.csv'))
  stopifnot(nrow(diet_tests) == 8L)

  four <- c("weighted_UniFrac", "unweighted_UniFrac",
            "SGB_Aitchison", "SGB_Jaccard")
  six <- c(four, "KO_abundance_Aitchison", "KO_presence_Jaccard")
  required <- c('SGB_Aitchison', 'SGB_Jaccard',
                'KO_abundance_Aitchison', 'KO_presence_Jaccard')
  stopifnot(all(required %in% names(cache$ord)),
            all(required %in% names(cache$micro_trees)),
            all(required %in% cache$rf$metric),
            all(required %in% cache$rf_repeats$metric))
  env <- new.env(parent = globalenv())
  env$meta <- cache$meta
  env$host_tree <- cache$host_tree
  env$host_names <- cache$host_names
  # plot_ord() records a nearest-species diagnostic; keep it outside the
  # formal Figure 3 project rather than publishing an intermediate table.
  env$out <- tempdir()
  sys.source(file.path(script_dir, "figure3_plot_helpers.R"), envir = env)
  env$rf <- cache$rf
  env$rf_repeats <- cache$rf_repeats
  env$rf_plot <- function(metric) {
    selected_metric <- metric
    z <- env$rf_repeats[metric == selected_metric, ]
    st <- env$rf[metric == selected_metric, ]
    stopifnot(nrow(z) == 1000L, nrow(st) == 1L)
    ggplot(z, aes(RF)) +
      geom_histogram(binwidth = 0.025, boundary = 0, fill = "#8491B4",
                     colour = "white") +
      geom_vline(xintercept = st$RF, linetype = 2) +
      labs(x = "RF to host tree", y = "Resamples", title = "Topology agreement",
           subtitle = sprintf("Median %.3f [%.3f, %.3f]\nP = %.3g",
                              st$RF, st$RF_low, st$RF_high,
                              st$p_consensus_random),
           caption = sprintf("Interval: 2.5–97.5%% resampling quantiles\nP: %s host-label permutations",
                             format(st$null_replicates, big.mark = ",",
                                    scientific = FALSE))) +
      theme_classic(base_size = figure3b_supp_settings$rf_text_pt,
                    base_family = "Helvetica")
  }

  old_options <- options(
    figure.plot.tree_font_mm = figure3b_supp_settings$tree_label_mm,
    figure.plot.tree_support_mm = figure3b_supp_settings$support_label_mm,
    figure.plot.support_fixed = TRUE,
    figure.plot.tree_legend_pt = 14,
    figure.plot.beta_label_box_padding = figure3b_supp_settings$pca_label_box_padding,
    figure.plot.beta_label_force = figure3b_supp_settings$pca_label_force,
    figure.plot.supp_spread_aitchison_labels = TRUE,
    figure.plot.nomascus_siki_up_fraction = 0.18,
    figure.plot.gorilla_macaca_upper_left = c(0.10, 0.10),
    figure.plot.bieti_lower_left = c(0.12, 0.12))
  on.exit(options(old_options), add = TRUE)

  labels <- c(weighted_UniFrac = "Weighted UniFrac",
              unweighted_UniFrac = "Unweighted UniFrac",
              SGB_Aitchison = "SGB Aitchison", SGB_Jaccard = "SGB Jaccard",
              KO_abundance_Aitchison = "KO Aitchison",
              KO_presence_Jaccard = "KO Jaccard")
  diet_test_subtitle <- function(metric) {
    key <- switch(metric, weighted_UniFrac = 'SGB_Weighted_UniFrac',
                  unweighted_UniFrac = 'SGB_Unweighted_UniFrac',
                  KO_abundance_Aitchison = 'KO_abundance_Aitchison',
                  KO_presence_Jaccard = 'KO_presence_Jaccard', metric)
    z <- diet_tests[diet_tests$metric == key][match(c('five', 'four_without_tarsier'), scheme)]
    stopifnot(nrow(z) == 2L, !anyNA(z$PERMANOVA_R2),
              !anyNA(z$PCo1_PGLS_R2))
    sprintf(paste0('Dietary groups: 5 / 4 (excluding <i>C. bancanus</i>)<br>',
                   'PERMANOVA R² = %.3f / %.3f; P = %.4f / %.4f<br>',
                   'PCo1 PGLS R² = %.3f / %.3f; P = %.4f / %.4f'),
            z$PERMANOVA_R2[1], z$PERMANOVA_R2[2],
            z$PERMANOVA_P[1], z$PERMANOVA_P[2],
            z$PCo1_PGLS_R2[1], z$PCo1_PGLS_R2[2],
            z$PCo1_PGLS_P[1], z$PCo1_PGLS_P[2])
  }
  make_figure <- function(metrics, widths) {
    last_metric <- tail(metrics, 1L)
    rows <- lapply(seq_along(metrics), function(i) {
      metric <- metrics[i]
      row_title <- sprintf(paste0(
        "<span style='font-size: %gpt'><b>%s</b></span>",
        "  <span style='font-weight: normal; font-size: %gpt'>%s</span>"),
        figure3b_supp_settings$row_title_text_pt, letters[i],
        figure3b_supp_settings$distance_title_text_pt, labels[[metric]])
      p_ord <- env$plot_ord(cache$ord[[metric]],
                            row_title,
                            "diet", show_legend = FALSE,
                            label_size = figure3b_supp_settings$species_label_mm,
                            highlight_focal_points = TRUE)
      # Use the same five dietary symbols as the tree tips. Keep only the
      # western tarsier label in every sample-level ordination.
      p_ord$layers[[1L]]$mapping$shape <- rlang::quo(diet_group)
      label_layer <- which(vapply(p_ord$layers, function(layer)
        inherits(layer$geom, 'GeomLabelRepel'), logical(1)))
      stopifnot(length(label_layer) == 1L)
      focal_label <- p_ord$layers[[label_layer]]$data
      focal_label <- focal_label[focal_label$host_species == env$focus_species,
                                 , drop = FALSE]
      stopifnot(nrow(focal_label) == 1L)
      p_ord$layers <- p_ord$layers[-label_layer]
      focal_points <- cache$ord[[metric]]
      focal_points <- focal_points[
        focal_points$host_species == env$focus_species, , drop = FALSE]
      stopifnot(nrow(focal_points) == 4L)
      focal_mean <- colMeans(focal_points[, c('PCoA1', 'PCoA2')])
      nearest_idx <- which.min((focal_points$PCoA1 - focal_mean[1])^2 +
                               (focal_points$PCoA2 - focal_mean[2])^2)
      anchor <- focal_points[nearest_idx, , drop = FALSE]
      centered_focal_label <- metric %in%
        c('SGB_Aitchison', 'KO_abundance_Aitchison')
      focal_label$label_x <- if (centered_focal_label)
        mean(range(focal_points$PCoA1)) else
        min(focal_points$PCoA1) -
          0.045 * diff(range(cache$ord[[metric]]$PCoA1))
      focal_label$label_y <- if (metric == 'KO_presence_Jaccard')
        anchor$PCoA2 + 0.08 * diff(range(cache$ord[[metric]]$PCoA2)) else
        min(focal_points$PCoA2) -
          0.08 * diff(range(cache$ord[[metric]]$PCoA2))
      focal_label$anchor_x <- anchor$PCoA1
      focal_label$anchor_y <- anchor$PCoA2
      p_ord <- p_ord +
        geom_segment(data = focal_label,
          aes(x = label_x, y = label_y, xend = anchor_x, yend = anchor_y),
          inherit.aes = FALSE, colour = '#333333', linetype = 'dashed',
          linewidth = 0.35, show.legend = FALSE) +
        geom_label(data = focal_label,
          aes(x = label_x, y = label_y, label = label),
          inherit.aes = FALSE, show.legend = FALSE,
          hjust = if (centered_focal_label) 0.5 else 1,
          size = figure3b_supp_settings$species_label_mm,
          fontface = 'bold.italic', fill = '#FFF1EF',
          colour = unname(env$diet_cols[['Insectivore']]),
          label.padding = grid::unit(0.16, 'lines'), linewidth = 0.25) +
        scale_shape_manual(
          values = c(Folivore = 17, Other_herbivores = as.integer(8),
                     Frugivore = 18, Insectivore = 15, Omnivore = 16),
          guide = 'none')
      p_ord <- p_ord + labs(subtitle = diet_test_subtitle(metric)) + theme(
        plot.title = ggtext::element_markdown(
          size = figure3b_supp_settings$row_title_text_pt, face = 'plain'),
        plot.subtitle = ggtext::element_markdown(size = figure3b_supp_settings$diet_stats_text_pt,
                                     lineheight = 1.15, margin = margin(b = 6)),
        axis.title = element_text(size = figure3b_supp_settings$pca_text_pt),
        axis.text = element_text(size = figure3b_supp_settings$pca_text_pt))
      p_tree <- env$tangle(cache$micro_trees[[metric]], "diet",
                           inward_labels = TRUE,
                           x_limits = figure3b_supp_settings$tree_x_limits,
                           tree_gap_shift = figure3b_supp_settings$tree_gap_shift,
                           support_min = figure3b_supp_settings$min_support_percent)
      if (metric != last_metric)
        p_tree <- p_tree + guides(colour = "none", shape = "none")
      else p_tree <- p_tree + guides(colour = "none")
      p_tree <- patchwork::free(p_tree, side = "t")
      (p_ord | p_tree | env$rf_plot(metric)) +
        plot_layout(widths = widths, guides = "collect")
    })
    (wrap_plots(rows, ncol = 1, guides = "collect") &
       theme(legend.position = "bottom", legend.box = "vertical",
             text = element_text(family = "Helvetica")))
  }
  save_figure <- function(p, stem, width, height) {
    base <- file.path(out, stem)
    require_patchwork_panel_alignment(
      p,
      manifest_path = paste0(base, '.alignment-layout.json'),
      report_path = paste0(base, '.alignment.json'),
      width_in = width,
      height_in = height,
      audit_script = file.path(Sys.getenv("TARSIER_ROOT", "."), "script/audit_panel_alignment.py"),
      python = '/usr/bin/python3',
      strict = TRUE
    )
    pdf_device <- function(filename, width, height, ...) {
      grDevices::cairo_pdf(filename, width = width, height = height,
                          family = "Helvetica", ...)
    }
    ggsave(paste0(base, ".pdf"), p, width = width, height = height,
           device = pdf_device, limitsize = FALSE)
    svg_device <- function(filename, width, height, ...)
      svglite::svglite(file = filename, width = width, height = height, ...)
    ggsave(paste0(base, ".svg"), p, width = width, height = height,
           device = svg_device, limitsize = FALSE)
    ggsave(paste0(base, ".png"), p, width = width, height = height,
           device = ragg::agg_png, dpi = figure3b_supp_settings$png_dpi,
           limitsize = FALSE)
    message("Wrote ", base)
  }

  four_sgb_ko <- c('SGB_Aitchison', 'SGB_Jaccard',
                   'KO_abundance_Aitchison', 'KO_presence_Jaccard')
  if (identical(Sys.getenv('FIGURE4_SPLIT_SGB_KO', '1'), '1')) {
    save_figure(make_figure(c('SGB_Aitchison', 'SGB_Jaccard'),
                            figure3b_supp_settings$pair_column_widths),
                'Figure4_SGB_Aitchison_Jaccard',
                figure3b_supp_settings$pair_width_in,
                figure3b_supp_settings$pair_height_in)
    save_figure(make_figure(c('KO_abundance_Aitchison', 'KO_presence_Jaccard'),
                            figure3b_supp_settings$pair_column_widths),
                'Figure4_KO_Aitchison_Jaccard',
                figure3b_supp_settings$pair_width_in,
                figure3b_supp_settings$pair_height_in)
  } else if (identical(Sys.getenv('FIGURE3B_SUPP_ONLY_FOUR_SGB_KO'), '1')) {
    save_figure(make_figure(four_sgb_ko,
                            figure3b_supp_settings$four_column_widths),
                'Figure4b_four_SGB_KO_distances_diet',
                figure3b_supp_settings$sgb_ko_four_width_in,
                figure3b_supp_settings$sgb_ko_four_height_in)
  } else if (identical(Sys.getenv("FIGURE3B_SUPP_ONLY_PAIR"), "1")) {
    save_figure(make_figure(c("SGB_Aitchison", "SGB_Jaccard"),
                            figure3b_supp_settings$pair_column_widths),
                "Figure4b_SGB_Aitchison_Jaccard_pair_diet",
                figure3b_supp_settings$pair_width_in,
                figure3b_supp_settings$pair_height_in)
  } else {
  save_figure(make_figure(four, figure3b_supp_settings$four_column_widths),
              "Figure4b_four_community_distances_diet",
              figure3b_supp_settings$four_width_in,
              figure3b_supp_settings$four_height_in)
  save_figure(make_figure(six, figure3b_supp_settings$six_column_widths),
              "Figure4b_six_distances_diet",
              figure3b_supp_settings$six_width_in,
              figure3b_supp_settings$six_height_in)
  save_figure(make_figure(c("weighted_UniFrac", "SGB_Aitchison"),
                          figure3b_supp_settings$pair_column_widths),
              "Figure4b_abundance_pair_diet",
              figure3b_supp_settings$pair_width_in,
              figure3b_supp_settings$pair_height_in)
  save_figure(make_figure(c("unweighted_UniFrac", "SGB_Jaccard"),
                          figure3b_supp_settings$pair_column_widths),
              "Figure4b_presence_pair_diet",
              figure3b_supp_settings$pair_width_in,
              figure3b_supp_settings$pair_height_in)
  save_figure(make_figure(c("SGB_Aitchison", "SGB_Jaccard"),
                          figure3b_supp_settings$pair_column_widths),
              "Figure4b_SGB_Aitchison_Jaccard_pair_diet",
              figure3b_supp_settings$pair_width_in,
              figure3b_supp_settings$pair_height_in)
  save_figure(make_figure(four_sgb_ko,
                          figure3b_supp_settings$four_column_widths),
              'Figure4b_four_SGB_KO_distances_diet',
              figure3b_supp_settings$sgb_ko_four_width_in,
              figure3b_supp_settings$sgb_ko_four_height_in)
  }
})
