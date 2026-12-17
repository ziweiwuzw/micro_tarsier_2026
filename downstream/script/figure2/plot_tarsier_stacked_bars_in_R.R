# Run directly in R:
# source("./script/figure2/plot_tarsier_stacked_bars_in_R.R")
local({
  output_dir <- Sys.getenv("FIGURE1_PLOT_DIR", "./Figure2")
  data_dir <- Sys.getenv("FIGURE1_DATA_DIR", "./data/figure2")
  meta_dir <- file.path(dirname(data_dir), "meta")
  tpm_file <- file.path(meta_dir, "sample_x_sgb_tpm.tsv")
  taxonomy_file <- file.path(meta_dir, "sgb_taxonomy_gtdbtk.tsv")
  samples <- c("FBGK1J", "FBGK2B", "FBGK7J", "FBGK8J")

  # Figure settings. Change these values and source the script again in R.
  main_genus_n <- 25L
  main_genus_normalize_selected <- FALSE  # full-community percentages, including Other genera
  supplementary_genus_n <- 25L
  family_top_n <- 25L
  top_width <- 8.8
  top_height <- 6.6
  genus_bar_width <- 0.76
  # C: Modern scientific. Named in the current mean-abundance legend order.
  # Shared by the Top25 and Top15 versions; edit colours here directly in R.
  genus_colors <- c(
    "Ornithospirochaeta" = "#648DAA",
    "Bacteroides" = "#7DAFB0",
    "Parabacteroides" = "#A6BD9B",
    "Unclassified genus" = "#B4C7C8",
    "Blautia_A" = "#9AB38F",
    "Tidjanibacter" = "#D59E78",
    "Phocaeicola" = "#BFCDE0",
    "Faecalitalea" = "#D4B3CC",
    "Alistipes" = "#9396BC",
    "Marvinbryantia" = "#DCC7A1",
    "Odoribacter" = "#D8AB7B",
    "Faecalimonas" = "#94A5B9",
    "MD308" = "#DDD7D3",
    "Fimenecus" = "#BF97B3",
    "Alitiscatomonas" = "#AFA4CF",
    "Fusobacterium_B" = "#779FBE",
    "Merdiplasma" = "#CEB0B0",
    "Ventrisoma" = "#D1B188",
    "Sarcina" = "#CDBA76",
    "MGBC120929" = "#8EBBB4",
    "Alloprevotella" = "#BBCCD6",
    "Scatousia" = "#B8B2CB",
    "CAG-449" = "#D5B4CA",
    "Limadaptatus" = "#9EA6B7",
    "Choladousia" = "#D9CEBA",
    "Other genera" = "#D6D9DD")
  other_genera_colour <- genus_colors[["Other genera"]]
  # Standalone Figure 1b defaults; the combined Figure 1 supplies its own values.
  font_settings <- getOption("figure1_font_settings", list(
    font_family = "Helvetica",
    b = list(axis_text_pt = 10.0, axis_title_pt = 11.0,
             legend_text_pt = 8.6, legend_title_pt = 10.0)))
  axis_text_pt <- font_settings$b$axis_text_pt
  axis_title_pt <- font_settings$b$axis_title_pt
  legend_text_pt <- font_settings$b$legend_text_pt
  legend_title_pt <- font_settings$b$legend_title_pt
  font_family <- font_settings$font_family
  unclassified_colour <- "#8B9098"
  other_colour <- "#D9DEE3"

  for (pkg in c("data.table", "ggplot2", "svglite", "ragg")) {
    if (!requireNamespace(pkg, quietly = TRUE)) stop("Missing R package: ", pkg)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  tpm <- data.table::fread(tpm_file)
  sgb_ids <- setdiff(names(tpm), "sample_id")
  if (nrow(tpm) != 547L || length(sgb_ids) != 2978L ||
      !all(samples %in% tpm$sample_id) || anyDuplicated(tpm$sample_id)) {
    stop("Expected 547 samples, 2,978 SGBs, and all four focal samples")
  }
  taxonomy <- data.table::fread(taxonomy_file,
                                select = c("sgb_id", "phylum", "family", "genus"))
  if (anyDuplicated(taxonomy$sgb_id) ||
      !setequal(taxonomy$sgb_id, sgb_ids)) {
    stop("GTDB taxonomy and representative SGB TPM columns do not match")
  }
  taxonomy[, family := sub("^f__", "", family)]
  taxonomy[, genus := sub("^g__", "", genus)]
  taxonomy[, phylum := sub("^p__", "", phylum)]
  taxonomy[is.na(family) | family == "", family := "Unclassified family"]
  taxonomy[is.na(genus) | genus == "", genus := "Genus unclassified"]

  focal <- tpm[sample_id %in% samples, c("sample_id", sgb_ids), with = FALSE]
  focal[, sample_id := factor(sample_id, levels = samples)]
  long <- data.table::melt(focal, id.vars = "sample_id",
                           variable.name = "sgb_id", value.name = "tpm",
                           variable.factor = FALSE)
  if (anyNA(long$tpm) || any(long$tpm < 0)) stop("Invalid TPM value")
  long <- merge(long, taxonomy, by = "sgb_id", sort = FALSE, all.x = TRUE)
  if (nrow(long) != 4L * 2978L || anyNA(long$genus) || anyNA(long$family)) {
    stop("Incomplete SGB taxonomy join")
  }
  totals <- long[, .(total_tpm = sum(tpm)), by = sample_id]
  if (any(abs(totals$total_tpm - 1e6) > 5)) {
    stop("Unexpected sample TPM total")
  }

  # Classic grouped gradients inspired by the supplied example. The groups
  # reflect the actual GTDB phyla of these SGBs rather than the example's
  # bacterial/fungal labels.
  blue_anchors <- c("#084594", "#2171B5", "#4292C6", "#9ECAE1")
  warm_anchors <- c("#800026", "#A24553", "#C58B80", "#E7D0AD", "#FFFFCC")
  phylum_group <- function(phylum) {
    ifelse(phylum == "Bacteroidota", "Bacteroidota",
    ifelse(grepl("^Bacillota", phylum), "Bacillota",
    ifelse(phylum == "Spirochaetota", "Spirochaetota", "Other phyla")))
  }
  group_order <- c("Bacillota", "Bacteroidota", "Spirochaetota",
                   "Other phyla", "Unclassified", "Other")
  colour_for_taxa <- function(keep, rank) {
    taxon_phylum <- long[, .(tpm = sum(tpm)),
                         by = c(rank, "phylum")]
    data.table::setnames(taxon_phylum, rank, "taxon")
    data.table::setorder(taxon_phylum, taxon, -tpm, phylum)
    taxon_phylum <- taxon_phylum[!duplicated(taxon)]
    groups <- phylum_group(taxon_phylum$phylum[
      match(keep, taxon_phylum$taxon)])
    groups[grepl("^Unclassified|unclassified$", keep)] <- "Unclassified"
    if (anyNA(groups)) stop("Cannot assign GTDB phylum group")
    names(groups) <- keep
    colours <- stats::setNames(rep(NA_character_, length(keep)), keep)
    for (g in c("Bacillota", "Bacteroidota")) {
      taxa <- keep[groups[keep] == g]
      if (length(taxa)) {
        anchors <- if (g == "Bacillota") warm_anchors else blue_anchors
        ramp <- grDevices::colorRampPalette(anchors)(length(taxa))
        colours[taxa] <- ramp
      }
    }
    others <- keep[groups[keep] == "Other phyla"]
    if (length(others)) colours[others] <-
      grDevices::colorRampPalette(c("#5B4F9A", "#9B8CC3"))(length(others))
    spiro <- keep[groups[keep] == "Spirochaetota"]
    if (length(spiro)) colours[spiro] <-
      grDevices::colorRampPalette(c("#138A85", "#8CCAC5"))(length(spiro))
    colours[groups[keep] == "Unclassified"] <- unclassified_colour
    if (anyNA(colours)) stop("Missing taxon colour")
    list(colours = colours, groups = groups)
  }

  export_plot <- function(plot, stem, width, height) {
    grDevices::pdf(file.path(output_dir, paste0(stem, ".pdf")),
                   width = width, height = height, family = font_family,
                   useDingbats = FALSE)
    print(plot); grDevices::dev.off()
    svglite::svglite(file.path(output_dir, paste0(stem, ".svg")),
                     width = width, height = height,
                     system_fonts = list(sans = font_family))
    print(plot); grDevices::dev.off()
    ragg::agg_png(file.path(output_dir, paste0(stem, ".png")),
                  width = width, height = height, units = "in", res = 300)
    print(plot); grDevices::dev.off()
  }

  make_plot <- function(data, colours, rank_label, show_legend,
                        y_max = 100) {
    is_genus <- rank_label == "Genus"
    p <- ggplot2::ggplot(
      data, ggplot2::aes(x = sample_id, y = percent, fill = taxon)) +
      ggplot2::geom_col(width = if (is_genus) genus_bar_width else 0.86,
                        colour = if (is_genus) NA else "#333333", linewidth = 0.12) +
      ggplot2::scale_fill_manual(
        values = colours, breaks = rev(levels(data$taxon)),
        name = rank_label,
        guide = if (show_legend)
          ggplot2::guide_legend(ncol = 1,
                                override.aes = list(colour = if (is_genus) NA else "#333333",
                                                    linewidth = 0.2))
        else "none") +
      ggplot2::scale_y_continuous(
        breaks = if (y_max == 100) seq(0, 100, 25)
                 else seq(0, y_max, 20),
        labels = function(x) paste0(x, "%"),
        expand = ggplot2::expansion(mult = c(0, 0))) +
      ggplot2::coord_cartesian(ylim = c(0, y_max)) +
      ggplot2::labs(x = "Sample", y = "Relative abundance (%)") +
      ggplot2::theme_bw(base_family = font_family,
                         base_size = axis_text_pt) +
      ggplot2::theme(
        axis.text = ggplot2::element_text(size = axis_text_pt,
                                          colour = "black"),
        axis.title = ggplot2::element_text(size = axis_title_pt,
                                           colour = "black"),
        panel.grid.major.x = if (is_genus) ggplot2::element_blank() else
          ggplot2::element_line(colour = "#E7E7E7",
                                                    linewidth = 0.28),
        panel.grid.major.y = ggplot2::element_line(colour = "#E7E7E7",
                                                    linewidth = 0.28),
        panel.grid.minor = ggplot2::element_blank(),
        panel.border = if (is_genus) ggplot2::element_blank() else
          ggplot2::element_rect(colour = "#333333", linewidth = 0.45),
        axis.line = if (is_genus) ggplot2::element_line(colour = "#555555", linewidth = 0.3)
          else ggplot2::element_blank(),
        legend.position = if (show_legend) "right" else "none",
        legend.justification = "center",
        legend.title = ggplot2::element_text(size = legend_title_pt,
                                              face = "bold"),
        legend.text = ggplot2::element_text(size = legend_text_pt),
        legend.key.size = grid::unit(0.32, "cm"),
        legend.spacing.x = grid::unit(0.10, "cm"),
        legend.spacing.y = grid::unit(0.02, "cm"),
        plot.margin = ggplot2::margin(8, 10, 5, 7))
    p
  }

  for (rank in c("genus", "family")) {
    abundance <- long[, .(tpm = sum(tpm)), by = c("sample_id", rank)]
    data.table::setnames(abundance, rank, "taxon")
    abundance[, percent := 100 * tpm /
                totals$total_tpm[match(sample_id, totals$sample_id)]]
    observed <- abundance[, .(mean_tpm = mean(tpm), mean_percent = mean(percent)),
                           by = taxon][mean_tpm > 0][order(-mean_percent, taxon)]
    abundance <- abundance[taxon %in% observed$taxon]
    stopifnot(all(abs(abundance[, sum(percent), by = sample_id]$V1 - 100) < 1e-6))
    unclassified_label <- if (rank == "genus") "Genus unclassified" else "Unclassified family"
    other_label <- if (rank == "genus") "Other genera" else "Other families"
    counts <- if (rank == "genus") unique(c(main_genus_n, supplementary_genus_n)) else family_top_n
    # One palette from the full displayed set preserves taxon colours between versions.
    palette_keep <- head(observed$taxon, max(counts))
    colour_info <- colour_for_taxa(palette_keep, rank)
    if (rank == "genus") {
      colour_keys <- ifelse(palette_keep == unclassified_label,
                            "Unclassified genus", palette_keep)
      if (!all(colour_keys %in% names(genus_colors)))
        stop("Missing named genus colour: ", paste(setdiff(colour_keys, names(genus_colors)), collapse = ", "))
      colour_info$colours <- stats::setNames(unname(genus_colors[colour_keys]), palette_keep)
    }
    for (top_n in counts) {
      # Rank all genus-level categories together; unclassified is retained only
      # when it is among the top n. Other genera retains the remaining community share.
      keep <- head(observed$taxon, top_n)
      is_main <- rank == "genus" && top_n == main_genus_n
      top <- data.table::copy(abundance)
      if (is_main && main_genus_normalize_selected) {
        top <- top[taxon %in% keep]
        top[, percent := 100 * tpm / sum(tpm), by = sample_id]
        displayed <- keep
        top_colours <- colour_info$colours[keep]
      } else {
        top[!taxon %in% keep, taxon := other_label]
        top <- top[, .(tpm = sum(tpm), percent = sum(percent)), by = .(sample_id, taxon)]
        displayed <- c(keep, other_label)
        top_colours <- c(colour_info$colours[keep], stats::setNames(if (rank == "genus") other_genera_colour else other_colour, other_label))
      }
      stopifnot(setequal(displayed, unique(top$taxon)),
        all(abs(top[, sum(percent), by = sample_id]$V1 - 100) < 1e-6))
      # ggplot stacks in reverse factor order: the first legend item is at the bottom.
      top[, taxon := factor(taxon, levels = rev(displayed))]
      top_stem <- if (rank == "genus") {
        paste0(if (top_n == main_genus_n) "Panel_b_genus" else "Supplement_genus", top_n)
      } else paste0("Supplement_family", top_n)
      top_plot <- make_plot(top, top_colours,
                           if (rank == "genus") "Genus" else "Family", TRUE, 100)
      saveRDS(top_plot, file.path(output_dir, paste0(top_stem, "_plot.rds")))
      export_plot(top_plot, top_stem, top_width, top_height)
      if (is_main && main_genus_n == supplementary_genus_n) {
        supplementary_stem <- paste0("Supplement_genus", top_n)
        saveRDS(top_plot, file.path(output_dir, paste0(supplementary_stem, "_plot.rds")))
        export_plot(top_plot, supplementary_stem, top_width, top_height)
      }
      data.table::fwrite(data.table::data.table(
        taxon = displayed, colour = unname(top_colours[displayed]),
        mean_percent = vapply(displayed, function(z)
          mean(top$percent[top$taxon == z]), numeric(1)),
        phylum_group = if (is_main && main_genus_normalize_selected) unname(colour_info$groups[keep]) else
          c(unname(colour_info$groups[keep]), "Other")),
        file.path(output_dir, paste0("stacked_", rank, "_top", top_n, "_colour_key.tsv")), sep = "\t")
    }
  }
})
