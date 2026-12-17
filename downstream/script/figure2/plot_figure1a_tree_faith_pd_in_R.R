# Source this file in R to redraw Figure 1a with an aligned host tree.
# The Faith PD values are the existing 250k count-positive sample means.
local({
  out_dir <- Sys.getenv("FIGURE1_PLOT_DIR", "./Figure2")
  data_dir <- Sys.getenv("FIGURE1_DATA_DIR", "./data/figure2")
  assets <- file.path(data_dir, "assets")
  pd_file <- file.path(data_dir, "figure1a_bacterial_pd_sample_means.tsv")
  meta_dir <- file.path(dirname(data_dir), "meta")
  tree_file <- file.path(meta_dir, "Primates_32_species_pruned.nwk")
  order_file <- file.path(meta_dir, "species_plot_order.csv")

  # User settings: all figure text sizes are in points; symbols use ggplot size.
  figure_width <- 16.25
  figure_height <- 14.5
  # Standalone Figure 1a defaults; the combined Figure 1 supplies its own values.
  font_settings <- getOption("figure1_font_settings", list(
    font_family = "Helvetica",
    a = list(species_text_pt = 16.0, group_text_pt = 13.5,
             axis_text_pt = 14.0, tree_axis_text_pt = 14.0,
             tree_axis_title_pt = 15.0,
             base_text_pt = 10.0)))
  species_text_pt <- font_settings$a$species_text_pt
  other_pd_point_colour <- "#BDBDBD"  # all non-tarsier Faith PD sample points
  group_text_pt <- font_settings$a$group_text_pt
  axis_text_pt <- font_settings$a$axis_text_pt
  tree_axis_text_pt <- font_settings$a$tree_axis_text_pt
  tree_axis_title_pt <- font_settings$a$tree_axis_title_pt
  pd_axis_title_pt <- if (is.null(font_settings$a$pd_axis_title_pt)) tree_axis_title_pt else font_settings$a$pd_axis_title_pt
  base_text_pt <- font_settings$a$base_text_pt
  font_family <- font_settings$font_family
  # The combined script exposes these controls alongside the font settings.
  silhouette_scale <- font_settings$a$silhouette_scale
  if (is.null(silhouette_scale)) silhouette_scale <- 1.0
  silhouette_scale_by_group <- font_settings$a$silhouette_scale_by_group
  if (is.null(silhouette_scale_by_group)) silhouette_scale_by_group <- c(
    Cercopithecinae = 1.0, Colobinae = 1.0, Hominidae = 0.9,
    Hylobatidae = 1.0, Cebidae = 1.0, Tarsiidae = 0.9,
    Indriidae = 0.95, Lemuridae = 1.0,
    Cheirogaleidae = 1.2, Lorisidae = 0.9)
  required_silhouette_groups <- c("Cercopithecinae", "Colobinae", "Hominidae",
    "Hylobatidae", "Cebidae", "Tarsiidae", "Indriidae", "Lemuridae",
    "Cheirogaleidae", "Lorisidae")
  if (!is.numeric(silhouette_scale) || length(silhouette_scale) != 1L ||
      !is.finite(silhouette_scale) || silhouette_scale <= 0 ||
      !is.numeric(silhouette_scale_by_group) ||
      !all(required_silhouette_groups %in% names(silhouette_scale_by_group)) ||
      any(!is.finite(silhouette_scale_by_group)) ||
      any(silhouette_scale_by_group <= 0))
    stop("Silhouette sizes must be positive numbers with all ten group names")
  focal_colour <- "#C132A2"
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  pkgs <- c("ape", "ggtree", "ggplot2", "data.table", "magick", "png", "svglite", "ragg", "systemfonts")
  for (pkg in pkgs) if (!requireNamespace(pkg, quietly = TRUE))
    stop("Missing R package: ", pkg)
  mm <- 72.27 / 25.4
  pd <- data.table::fread(pd_file, data.table = FALSE)
  tip_meta <- utils::read.csv(order_file, stringsAsFactors = FALSE)
  host_tree <- ape::read.tree(tree_file)
  pd$Species_tree <- pd$host_species
  pd$Species_tree[pd$host_species == "Rhinopithecus_roxellanae"] <-
    "Rhinopithecus_roxellana"
  if (nrow(pd) != 546L || length(unique(pd$host_species)) != 32L ||
      nrow(tip_meta) != 32L || ape::Ntip(host_tree) != 32L ||
      !setequal(unique(pd$Species_tree), tip_meta$Species_tree) ||
      !setequal(host_tree$tip.label, tip_meta$Species_tree))
    stop("Faith PD species, tree tips, or expected sample counts do not match")
  if (anyNA(pd$bacterial_faith_pd) || any(pd$bacterial_faith_pd < 0) ||
      anyDuplicated(pd$sample_id)) stop("Invalid Faith PD input")

  # Use the same ladderized tree and two-row focal gap as the supplied R code.
  # ggtree may pass obsolete optional arguments to ggplot2::fortify(); the
  # resulting compatibility warnings do not affect the tree coordinates.
  old_lifecycle_verbosity <- getOption("lifecycle_verbosity")
  options(lifecycle_verbosity = "quiet")
  td <- tryCatch(
    withCallingHandlers(
      as.data.frame(ggtree::ggtree(host_tree, layout = "rectangular",
                                   ladderize = TRUE)$data),
      warning = function(w) {
        msg <- conditionMessage(w)
        if (grepl("Arguments in `...` must be used", msg, fixed = TRUE) ||
            grepl("aes_() was deprecated", msg, fixed = TRUE))
          invokeRestart("muffleWarning")
      }),
    finally = options(lifecycle_verbosity = old_lifecycle_verbosity))
  focal_tree <- "Cephalopachus_bancanus"
  focal_y0 <- td$y[td$isTip & td$label == focal_tree]
  if (length(focal_y0) != 1L) stop("Focal host is missing from the tree")
  stretch_y <- function(y) y + ifelse(y > focal_y0, 2, ifelse(y == focal_y0, 1, 0))
  td$y <- stretch_y(td$y)
  tips <- td[td$isTip, c("label", "x", "y"), drop = FALSE]
  tip_meta <- tip_meta[match(tips$label, tip_meta$Species_tree), , drop = FALSE]
  if (anyNA(tip_meta$Species_tree)) stop("Cannot match tree tips to taxonomy")
  tips <- cbind(tips, tip_meta[, c("Species", "Species_tree", "Primate_group", "Family", "Diet")])
  colobine_genera <- c("Colobus", "Trachypithecus", "Pygathrix", "Rhinopithecus")
  cercopithecine_genera <- c("Chlorocebus", "Papio", "Macaca")
  monkey_genus <- sub("_.*$", "", tips$Species_tree)
  if (!setequal(monkey_genus[tips$Family == "Cercopithecidae"],
                c(colobine_genera, cercopithecine_genera)))
    stop("Unexpected Cercopithecidae genus in host tree")
  tips$Subfamily <- NA_character_
  tips$Subfamily[monkey_genus %in% colobine_genera] <- "Colobinae"
  tips$Subfamily[monkey_genus %in% cercopithecine_genera] <- "Cercopithecinae"
  tips$Colour_group <- ifelse(is.na(tips$Subfamily), tips$Family, tips$Subfamily)
  tips$display_species <- tips$Species_tree
  tips$display_species[tips$Species_tree == "Rhinopithecus_roxellana"] <-
    "Rhinopithecus_roxellanae"
  pd$y <- tips$y[match(pd$Species_tree, tips$Species_tree)]
  if (anyNA(pd$y)) stop("Cannot align Faith PD to tree tips")
  pd$host_genus <- sub("_.*$", "", pd$host_species)
  pd$plot_y <- pd$y + (((seq_len(nrow(pd)) * 37L) %% 23L) / 22 - 0.5) * 0.32
  focal <- pd$host_species == focal_tree
  if (sum(focal) != 4L) stop("Expected four tarsier samples")
  pd$plot_y[focal] <- pd$y[focal] + c(-0.24, -0.08, 0.08, 0.24)

  # Single shared coordinate system guarantees tip-to-boxplot alignment.
  tree_left <- 3.05; tree_right <- 6.05
  group_label_right <- 2.08
  group_strip_left <- 2.23
  group_strip_width <- 0.45
  alpha_label_right <- 9.20
  pd_left <- 9.75; pd_right <- 15.75; pd_max <- 300
  plot_xmax <- 16.05
  # Optional geometry overrides used by the publication-size alternate.
  layout_overrides <- getOption("figure1_a_layout", list())
  for (setting in intersect(names(layout_overrides), c("tree_left", "tree_right",
      "group_label_right", "group_strip_left", "group_strip_width",
      "alpha_label_right", "pd_left", "pd_right")))
    assign(setting, layout_overrides[[setting]])
  tree_max <- max(td$x, na.rm = TRUE)
  if (!is.finite(tree_max) || tree_max <= 0) stop("Invalid tree branch lengths")
  tree_to_plot <- function(x) tree_left + x / tree_max * (tree_right - tree_left)
  # The supplied Craig/Kumar/Hedges time tree has an approximately 71.2 Ma
  # root-to-tip depth. Convert its root-to-tip coordinates to Ma before present.
  tree_axis <- data.frame(age_ma = c(70, 50, 30, 10, 0))
  tree_axis$x <- tree_to_plot(tree_max - tree_axis$age_ma)
  td$plot_x <- tree_to_plot(td$x)
  tips$plot_x <- tree_to_plot(tips$x)
  # Right-align species names with a clear gap before the Faith PD panel.
  # The fixed canvas is retained when font sizes change: labels shift
  # only as much as needed, and the Faith PD plotting span can contract.
  plot_units_per_in <- plot_xmax / (figure_width - 0.40)
  focal_tip <- tips$Species_tree == focal_tree
  measure_label_width <- function(size_pt) {
    width <- systemfonts::string_width(
      gsub("_", " ", tips$display_species), family = font_family,
      italic = TRUE, size = size_pt) / 72 * plot_units_per_in
    width[focal_tip] <- systemfonts::string_width(
      gsub("_", " ", tips$display_species[focal_tip]),
      family = font_family, weight = "bold", italic = TRUE,
      size = size_pt) / 72 * plot_units_per_in
    width
  }
  tree_label_gap <- 0.10
  label_pd_gap <- 0.37
  min_pd_width <- 4.40
  max_anchor <- pd_right - min_pd_width - label_pd_gap
  max_label_width <- max_anchor - tree_right - tree_label_gap
  requested_species_pt <- species_text_pt
  tips$label_width <- measure_label_width(species_text_pt)
  if (max(tips$label_width) > max_label_width || species_text_pt > 24) {
    species_text_pt <- min(24, species_text_pt * max_label_width /
                       max(tips$label_width))
    tips$label_width <- measure_label_width(species_text_pt)
    message(sprintf("Figure 1a: species font %.1f pt exceeds the space on the fixed canvas; using %.1f pt.",
                    requested_species_pt, species_text_pt))
  }
  alpha_label_right <- max(alpha_label_right,
                           tree_right + tree_label_gap + max(tips$label_width))
  pd_left <- max(pd_left, alpha_label_right + label_pd_gap)
  tips$label_x <- alpha_label_right - tips$label_width
  pd_to_plot <- function(x) pd_left + x / pd_max * (pd_right - pd_left)
  pd$plot_pd <- pd_to_plot(pd$bacterial_faith_pd)

  parent_idx <- match(td$parent, td$node)
  edges <- td[!is.na(parent_idx) & td$node != td$parent, c("node", "parent", "plot_x", "y", "label", "isTip")]
  edge_parent <- td[parent_idx[!is.na(parent_idx) & td$node != td$parent], , drop = FALSE]
  edges$parent_x <- edge_parent$plot_x
  edges$focal <- edges$isTip & edges$label == focal_tree
  children <- split(td$y[!is.na(parent_idx) & td$node != td$parent],
                    td$parent[!is.na(parent_idx) & td$node != td$parent])
  nodes <- td[match(as.integer(names(children)), td$node), , drop = FALSE]
  verticals <- data.frame(x = nodes$plot_x,
                          ymin = vapply(children, min, numeric(1)),
                          ymax = vapply(children, max, numeric(1)))

  # Family and major-group runs follow the supplied 32-species tree script.
  tips <- tips[order(tips$y), , drop = FALSE]
  make_runs <- function(column) {
    z <- tips[[column]]
    k <- cumsum(c(TRUE, z[-1] != z[-length(z)]))
    d <- do.call(rbind, lapply(split(seq_len(nrow(tips)), k), function(i)
      data.frame(category = z[i[1]], ymin = min(tips$y[i]) - 0.50,
                 ymax = max(tips$y[i]) + 0.50,
                 y = mean(range(tips$y[i])))))
    rownames(d) <- NULL
    i <- which(d$category %in% c("Tarsier", "Tarsiidae"))
    if (length(i)) {
      d$ymin[i] <- min(tips$y[tips$Species_tree == focal_tree]) - 1.45
      d$ymax[i] <- max(tips$y[tips$Species_tree == focal_tree]) + 1.45
    }
    d
  }
  groups <- make_runs("Primate_group")
  families <- make_runs("Colour_group")
  if (nrow(groups) != 7L || nrow(families) != 10L)
    stop("Expected seven main groups and ten family/subfamily clades")

  genus_cols <- c(Pan = "#E64B35", Gorilla = "#B51F3D", Nomascus = "#E48532",
    Papio = "#F0A33A", Macaca = "#D9A843", Chlorocebus = "#9BAE42",
    Colobus = "#4A9B65", Trachypithecus = "#2B9C89", Pygathrix = "#21A6A2",
    Rhinopithecus = "#287CAE", Cebus = "#3968B0", Cephalopachus = "#C132A2",
    Prolemur = "#36884F", Hapalemur = "#73AD56", Eulemur = "#79B58B",
    Microcebus = "#5F72A8", Propithecus = "#7E5CB2", Indri = "#AA77BE",
    Xanthonycticebus = "#97668D")
  # Each strip has a representative hue; the two monkey subfamilies are separate.
  family_color_genus <- c(Cebidae = "Cebus", Tarsiidae = "Cephalopachus",
    Colobinae = "Colobus", Cercopithecinae = "Macaca", Lemuridae = "Prolemur",
    Hominidae = "Gorilla", Indriidae = "Propithecus",
    Cheirogaleidae = "Microcebus", Hylobatidae = "Nomascus",
    Lorisidae = "Xanthonycticebus")
  white_contrast <- function(colour) {
    channels <- grDevices::col2rgb(colour)[, 1] / 255
    linear <- ifelse(channels <= 0.04045, channels / 12.92,
                     ((channels + 0.055) / 1.055)^2.4)
    1.05 / (sum(linear * c(0.2126, 0.7152, 0.0722)) + 0.05)
  }
  legible_strip_colour <- function(colour) {
    channels <- grDevices::col2rgb(colour)[, 1] / 255
    while (white_contrast(grDevices::rgb(channels[1], channels[2], channels[3])) < 4.5)
      channels <- channels * 0.94
    grDevices::rgb(channels[1], channels[2], channels[3])
  }
  family_cols <- stats::setNames(
    vapply(unname(genus_cols[family_color_genus]), legible_strip_colour,
           character(1)), names(family_color_genus))
  focal_colour <- family_cols[["Tarsiidae"]]
  blend_colours <- function(colours) {
    channels <- grDevices::col2rgb(colours) / 255
    blended <- rowMeans(channels)
    grDevices::rgb(blended[1], blended[2], blended[3])
  }
  group_families <- split(tips$Colour_group, tips$Primate_group)
  group_base_cols <- stats::setNames(vapply(names(group_families), function(g)
    legible_strip_colour(blend_colours(
      family_cols[unique(group_families[[g]])])), character(1)),
    names(group_families))
  # Group strips use the merged family hues; background shades are chosen
  # separately to match each hue without a fixed lightening formula.
  group_strip_cols <- group_base_cols
  group_background_cols <- c(
    "Old World monkey" = "#EEF3E6",
    "Great ape" = "#F9E8EC",
    "Gibbon (lesser ape)" = "#FAF0E7",
    "New World monkey" = "#E9F0FA",
    "Tarsier" = "#FAEAF7",
    "Lemur" = "#E9EDF4",
    "Lorises" = "#F3EAF2")
  group_label_cols <- c(
    "Old World monkey" = "#536732",
    "Great ape" = "#B51F3D",
    "Gibbon (lesser ape)" = "#8E4F1C",
    "New World monkey" = "#3968B0",
    "Tarsier" = "#A5268B",
    "Lemur" = "#4B5D7B",
    "Lorises" = "#7E4F76")
  if (!setequal(groups$category, names(group_strip_cols)) ||
      !setequal(groups$category, names(group_background_cols)) ||
      !setequal(groups$category, names(group_label_cols)) ||
      anyDuplicated(unname(group_strip_cols)) ||
      anyDuplicated(unname(group_background_cols)))
    stop("Primate-group strip or background colours are missing or duplicated")
  # Give every species a distinct shade within its strip's colour family.
  # The centre hue is the strip colour, while hue, saturation and value vary
  # smoothly across species; Colobinae stays in the green range.
  species_cols <- stats::setNames(rep(NA_character_, nrow(tips)), tips$Species_tree)
  for (group in names(family_cols)) {
    species <- sort(tips$Species_tree[tips$Colour_group == group])
    representative <- species[sub("_.*$", "", species) == family_color_genus[[group]]][1]
    if (is.na(representative)) stop("Missing palette representative for ", group)
    variants <- setdiff(species, representative)
    base_rgb <- grDevices::col2rgb(family_cols[[group]])[, 1] / 255
    hsv <- grDevices::rgb2hsv(base_rgb[1], base_rgb[2], base_rgb[3],
                              maxColorValue = 1)[, 1]
    if (length(variants)) {
      u <- seq(-1, 1, length.out = length(variants))
      u[abs(u) < 1e-8] <- 0.2
      species_cols[variants] <- grDevices::hsv(
        h = (hsv[1] + 0.035 * u) %% 1,
        s = pmin(1, pmax(0.45, hsv[2] + 0.12 * u)),
        v = pmin(0.96, pmax(0.46, hsv[3] + 0.19 * u)))
    }
    species_cols[representative] <- family_cols[[group]]
  }
  if (anyDuplicated(unname(species_cols)))
    stop("Species palette contains duplicate colours")
  pd_box_fills <- stats::setNames(rep("white", length(species_cols)), names(species_cols))
  pd_box_fills[[focal_tree]] <- focal_colour
  if (!all(families$category %in% names(family_cols)) ||
      !all(pd$host_genus %in% names(genus_cols))) stop("Missing palette mapping")
  pd$Family <- tips$Family[match(pd$Species_tree, tips$Species_tree)]
  pd$Colour_group <- tips$Colour_group[match(pd$Species_tree, tips$Species_tree)]
  if (anyNA(pd$Family) || anyNA(pd$Colour_group))
    stop("Cannot match sample to host family/subfamily")
  groups$fill <- unname(group_strip_cols[groups$category])
  groups$background <- unname(group_background_cols[groups$category])
  groups$text_colour <- unname(group_label_cols[groups$category])
  group_display_names <- c(
    `Old World monkey` = "Old World monkeys", `Great ape` = "Great apes",
    `Gibbon (lesser ape)` = "Gibbons", Gibbon = "Gibbons",
    `New World monkey` = "New World monkeys", Tarsier = "Tarsiers",
    Lemur = "Lemurs", Lorises = "Lorises")
  groups$display <- unname(group_display_names[groups$category])
  if (anyNA(groups$display)) stop("Missing plural primate-group label")
  # Match one representative silhouette to each family/subfamily branch.
  # A one-species taxon uses the parent of that tip as its branch anchor.
  taxon_anchor <- function(taxon) {
    members <- tips$Species_tree[tips$Colour_group == taxon]
    node <- if (length(members) > 1L) ape::getMRCA(host_tree, members) else {
      tip_node <- td$node[td$isTip & td$label == members]
      td$parent[match(tip_node, td$node)]
    }
    anchor <- td[td$node == node, , drop = FALSE]
    if (nrow(anchor) != 1L) stop("Cannot locate ancestor for ", taxon)
    data.frame(category = taxon, node_x = anchor$plot_x,
               node_y = if (length(members) == 1L)
                 tips$y[tips$Species_tree == members] else anchor$y)
  }
  family_anchor <- do.call(rbind, lapply(families$category, taxon_anchor))
  if (nrow(family_anchor) != nrow(families)) stop("Missing family silhouettes")
  group_label_width <- systemfonts::string_width(
    groups$display, family = font_family,
    weight = "bold", size = group_text_pt) / 72 * plot_units_per_in
  if (any(group_label_right - group_label_width < 0.08) ||
      group_label_right >= group_strip_left - 0.10 ||
      group_strip_left + group_strip_width >= tree_left - 0.20)
    stop("Primate-group labels or strip overlap the figure margins or host tree")

  # SVG assets are loaded at high resolution; their white background becomes
  # transparent and all non-white pixels are rendered in the same black ink.
  read_black_silhouette <- function(svg, rotation_degrees = 0) {
    raster <- magick::image_resize(magick::image_read(svg), "1000x1000")
    if (rotation_degrees != 0) {
      raster <- magick::image_rotate(raster, degrees = rotation_degrees)
      raster <- magick::image_background(raster, "white", flatten = TRUE)
    }
    tmp <- tempfile(fileext = ".png")
    on.exit(unlink(tmp), add = TRUE)
    magick::image_write(raster, tmp, format = "png")
    x <- png::readPNG(tmp)
    grey <- if (length(dim(x)) == 2L) x else if (dim(x)[3] == 2L)
      x[, , 1] else (x[, , 1] + x[, , 2] + x[, , 3]) / 3
    alpha <- 1 - grey
    alpha[alpha < 0] <- 0
    alpha[alpha > 1] <- 1
    keep_y <- which(rowSums(alpha > 0.02) > 0)
    keep_x <- which(colSums(alpha > 0.02) > 0)
    if (!length(keep_x) || !length(keep_y)) stop("Empty silhouette: ", svg)
    alpha <- alpha[range(keep_y)[1]:range(keep_y)[2],
                   range(keep_x)[1]:range(keep_x)[2], drop = FALSE]
    rgba <- array(0, dim = c(nrow(alpha), ncol(alpha), 4L))
    rgba[, , 4] <- alpha
    rgba
  }
  icon_files <- c(Cercopithecinae = "OldWorld_Macaca.svg",
    Colobinae = "Colobinae_Rhinopithecus.svg",
    Hominidae = "GreatApe_Gorilla.svg",
    Hylobatidae = "Gibbon_Nomascus.svg",
    Cebidae = "Cebus_imitator.svg",
    Tarsiidae = "Tarsier_Carlito_syrichta.svg",
    Indriidae = "Indriidae_Propithecus.svg",
    Lemuridae = "Lemur_Lemur.svg",
    Cheirogaleidae = "Cheirogaleidae_Microcebus_murinus.svg",
    Lorisidae = "Loris_Nycticebus.svg")
  if (!setequal(names(icon_files), families$category) ||
      !all(file.exists(file.path(assets, icon_files))))
    stop("Every family/subfamily needs one silhouette in assets/")

  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = groups,
      ggplot2::aes(xmin = 0, xmax = plot_xmax, ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = groups$background, colour = NA) +
    ggplot2::geom_segment(data = data.frame(tick = seq(0, 300, 50)),
      ggplot2::aes(x = pd_to_plot(tick), xend = pd_to_plot(tick),
                   y = 0.42, yend = 35.0),
      inherit.aes = FALSE, colour = "#EBEDF0", linewidth = 0.27) +
    ggplot2::geom_segment(data = verticals,
      ggplot2::aes(x = x, xend = x, y = ymin, yend = ymax),
      inherit.aes = FALSE, colour = "#54585C", linewidth = 0.33) +
    ggplot2::geom_segment(data = edges[!edges$focal, ],
      ggplot2::aes(x = parent_x, xend = plot_x, y = y, yend = y),
      inherit.aes = FALSE, colour = "#54585C", linewidth = 0.33) +
    ggplot2::geom_segment(data = edges[edges$focal, ],
      ggplot2::aes(x = parent_x, xend = plot_x, y = y, yend = y),
      inherit.aes = FALSE, colour = focal_colour, linewidth = 0.9) +
    ggplot2::geom_segment(data = tips,
      ggplot2::aes(x = plot_x, xend = label_x - 0.10, y = y, yend = y),
      inherit.aes = FALSE, colour = "#D3D6D9", linewidth = 0.18,
      linetype = "dotted") +
    ggplot2::geom_rect(data = groups,
      ggplot2::aes(xmin = group_strip_left,
                   xmax = group_strip_left + group_strip_width,
                   ymin = ymin, ymax = ymax),
      inherit.aes = FALSE, fill = groups$fill, colour = NA) +
    ggplot2::geom_text(data = groups,
      ggplot2::aes(x = group_label_right, y = y, label = display),
      inherit.aes = FALSE, hjust = 1, fontface = "bold",
      size = group_text_pt / mm, family = font_family,
      colour = groups$text_colour) +
    ggplot2::geom_text(data = tips[tips$Species_tree != focal_tree, ],
      ggplot2::aes(x = label_x, y = y,
                   label = gsub("_", " ", display_species)),
      inherit.aes = FALSE, hjust = 0, fontface = "italic",
      size = species_text_pt / mm, family = font_family, colour = "#202428") +
    ggplot2::geom_text(data = tips[tips$Species_tree == focal_tree, ],
      ggplot2::aes(x = label_x, y = y,
                   label = gsub("_", " ", display_species)),
      inherit.aes = FALSE, hjust = 0, fontface = "bold.italic",
      size = species_text_pt / mm, family = font_family, colour = focal_colour) +
    ggplot2::geom_boxplot(data = pd,
      ggplot2::aes(x = plot_pd, y = y, group = host_species,
                   fill = Species_tree),
      inherit.aes = FALSE, orientation = "y", width = 0.52,
      alpha = 0.25, colour = "#6C7378", linewidth = 0.34,
      outlier.shape = NA, show.legend = FALSE) +
    ggplot2::geom_point(data = pd[!focal, ],
      ggplot2::aes(x = plot_pd, y = plot_y),
      inherit.aes = FALSE, colour = other_pd_point_colour, alpha = 1, size = 1.45,
      show.legend = FALSE) +
    ggplot2::geom_point(data = pd[focal, ],
      ggplot2::aes(x = plot_pd, y = plot_y),
      inherit.aes = FALSE, shape = 21, size = 3.0,
      fill = focal_colour, colour = "#202020", stroke = 0.7,
      show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = pd_box_fills) +
    ggplot2::coord_cartesian(xlim = c(0, plot_xmax), ylim = c(-2.35, 35.0),
                             expand = FALSE, clip = "off") +
    ggplot2::theme_void(base_family = font_family, base_size = base_text_pt) +
    ggplot2::theme(plot.margin = ggplot2::margin(12, 14, 10, 14))

  # Draw ten taxon silhouettes. Tarsiidae and Hominidae share one x centre.
  silhouette_images <- vector("list", nrow(families))
  silhouette_placement <- vector("list", nrow(families))
  for (i in seq_len(nrow(families))) {
    taxon <- families$category[i]
    rotation_degrees <- 0
    img <- read_black_silhouette(
      file.path(assets, icon_files[[taxon]]),
      rotation_degrees = rotation_degrees)
    silhouette_images[[i]] <- img
    aspect <- dim(img)[2] / dim(img)[1]
    size_multiplier <- silhouette_scale * silhouette_scale_by_group[[taxon]]
    if (!is.finite(size_multiplier) || size_multiplier <= 0)
      stop("Invalid silhouette scale for ", taxon)
    row_height <- if (taxon == "Tarsiidae") 2.80 else if (
      taxon %in% c("Colobinae", "Cercopithecinae")) 1.52 else
      min(1.65, max(0.95, families$ymax[i] - families$ymin[i] - 0.25))
    row_height <- row_height * size_multiplier
    max_width <- if (taxon %in% c("Colobinae", "Cercopithecinae")) 0.68 else 0.70
    x_width <- min(max_width * size_multiplier, aspect * row_height / 2.75)
    row_height <- x_width * 2.75 / aspect
    anchor <- family_anchor[families$category == taxon, ]
    icon_right <- anchor$node_x - if (taxon == "Tarsiidae") 0.02 else 0.10
    silhouette_placement[[i]] <- data.frame(taxon = taxon,
      rotation_degrees = rotation_degrees,
      xmin = icon_right - x_width, xmax = icon_right,
      ymin = anchor$node_y - row_height / 2,
      ymax = anchor$node_y + row_height / 2)
  }
  silhouette_placement <- do.call(rbind, silhouette_placement)
  tarsier_i <- which(silhouette_placement$taxon == "Tarsiidae")
  hominid_i <- which(silhouette_placement$taxon == "Hominidae")
  aligned_x <- mean(unlist(silhouette_placement[hominid_i, c("xmin", "xmax")]))
  tarsier_width <- silhouette_placement$xmax[tarsier_i] -
    silhouette_placement$xmin[tarsier_i]
  silhouette_placement$xmin[tarsier_i] <- aligned_x - tarsier_width / 2
  silhouette_placement$xmax[tarsier_i] <- aligned_x + tarsier_width / 2
  if (aligned_x <= edges$parent_x[edges$focal] ||
      aligned_x >= edges$plot_x[edges$focal])
    stop("Aligned tarsier silhouette falls outside its branch")
  for (i in seq_len(nrow(silhouette_placement))) {
    pos <- silhouette_placement[i, ]
    p <- p + ggplot2::annotation_custom(
      grid::rasterGrob(silhouette_images[[i]], interpolate = TRUE),
      xmin = pos$xmin, xmax = pos$xmax,
      ymin = pos$ymin, ymax = pos$ymax)
  }

  # Dedicated host time and Faith PD axes; the top column headers are omitted.
  p <- p +
    ggplot2::annotate("segment", x = tree_left, xend = tree_right,
      y = 0.42, yend = 0.42, colour = "#333333", linewidth = 0.48) +
    ggplot2::geom_segment(data = tree_axis,
      ggplot2::aes(x = x, xend = x, y = 0.42, yend = 0.25),
      inherit.aes = FALSE, colour = "#333333", linewidth = 0.42) +
    ggplot2::geom_text(data = tree_axis,
      ggplot2::aes(x = x, y = 0.17, label = age_ma),
      inherit.aes = FALSE, vjust = 1, size = tree_axis_text_pt / mm,
      family = font_family, colour = "#2D3235") +
    ggplot2::annotate("text", x = mean(c(tree_left, tree_right)), y = -0.72,
      label = "Time (Ma)", size = tree_axis_title_pt / mm,
      family = font_family, colour = "#2D3235") +
    ggplot2::annotate("segment", x = pd_left, xend = pd_right,
      y = 0.42, yend = 0.42, colour = "#333333", linewidth = 0.48) +
    ggplot2::geom_segment(data = data.frame(tick = seq(0, 300, 50)),
      ggplot2::aes(x = pd_to_plot(tick), xend = pd_to_plot(tick),
                   y = 0.42, yend = 0.25),
      inherit.aes = FALSE, colour = "#333333", linewidth = 0.42) +
    ggplot2::geom_text(data = data.frame(tick = seq(0, 300, 50)),
      ggplot2::aes(x = pd_to_plot(tick), y = 0.17, label = tick),
      inherit.aes = FALSE, vjust = 1, size = axis_text_pt / mm,
      family = font_family, colour = "#2D3235") +
    ggplot2::annotate("text", x = mean(c(pd_left, pd_right)), y = -0.72,
      label = "Faith's PD", size = pd_axis_title_pt / mm,
      family = font_family, colour = "#2D3235")

  base <- file.path(out_dir, "Panel_a_background")
  saveRDS(p, paste0(base, "_plot.rds"))
  pdf_file <- paste0(base, ".pdf")
  pdf_errors <- character()
  pdf_saved <- FALSE
  editable_pdf <- function(filename, width, height, ...) {
    grDevices::cairo_pdf(filename, width = width, height = height,
                         family = font_family, ...)
  }
  if (Sys.getenv("FIGURE1A_PDF_DEVICE") != "portable" &&
      isTRUE(capabilities("cairo"))) {
    pdf_saved <- tryCatch({
      ggplot2::ggsave(pdf_file, plot = p, device = editable_pdf,
                      width = figure_width, height = figure_height,
                      bg = "white")
      TRUE
    }, error = function(e) {
      pdf_errors <<- c(pdf_errors, conditionMessage(e))
      FALSE
    })
  }
  if (!pdf_saved && Sys.getenv("FIGURE1A_PDF_DEVICE") != "portable" &&
      isTRUE(capabilities("aqua"))) {
    quartz_pdf <- function(filename, width, height, ...) {
      grDevices::quartz(type = "pdf", file = filename,
                        width = width, height = height)
    }
    pdf_saved <- tryCatch({
      ggplot2::ggsave(pdf_file, plot = p, device = quartz_pdf,
                      width = figure_width, height = figure_height)
      TRUE
    }, error = function(e) {
      pdf_errors <<- c(pdf_errors, conditionMessage(e))
      FALSE
    })
  }
  if (!pdf_saved) {
    pdf_saved <- tryCatch({
      portable_grob <- ggplot2::ggplotGrob(p)
      pdf_font <- function(g) {
        if (!is.null(g$gp$fontfamily)) g$gp$fontfamily <- "Helvetica"
        if (!is.null(g$children))
          for (j in seq_along(g$children))
            g$children[[j]] <- pdf_font(g$children[[j]])
        if (!is.null(g$grobs)) g$grobs <- lapply(g$grobs, pdf_font)
        g
      }
      portable_grob <- pdf_font(portable_grob)
      ggplot2::ggsave(pdf_file, plot = portable_grob,
                      device = grDevices::pdf, family = "Helvetica",
                      width = figure_width, height = figure_height,
                      bg = "white", useDingbats = FALSE)
      file.exists(pdf_file) && file.info(pdf_file)$size > 0
    }, error = function(e) {
      pdf_errors <<- c(pdf_errors, paste("Portable PDF:", conditionMessage(e)))
      FALSE
    })
  }
  if (!pdf_saved || !file.exists(pdf_file) || file.info(pdf_file)$size <= 0)
    stop("PDF export failed: ", paste(pdf_errors, collapse = " | "))
  svglite::svglite(paste0(base, ".svg"), width = figure_width,
                   height = figure_height)
  print(p); grDevices::dev.off()
  ragg::agg_png(paste0(base, ".png"), width = figure_width,
                height = figure_height, units = "in", res = 600)
  print(p); grDevices::dev.off()
  data.table::fwrite(pd[, c("sample_id", "host_species", "Family", "Colour_group",
                           "bacterial_faith_pd", "y")],
                     file.path(out_dir, "faith_pd_plot_coordinates.tsv"), sep = "\t")
  data.table::fwrite(tips[, c("Species_tree", "Primate_group", "Family", "Subfamily",
                              "Colour_group", "Diet", "y")],
                     file.path(out_dir, "tree_tip_plot_order.tsv"), sep = "\t")
  data.table::fwrite(data.frame(Family_or_subfamily = names(family_cols),
    representative_genus = unname(family_color_genus),
    colour = unname(family_cols)),
    file.path(out_dir, "family_colour_palette.tsv"), sep = "\t")
  data.table::fwrite(data.frame(Host_genus = names(genus_cols),
    representative_colour = unname(genus_cols)),
    file.path(out_dir, "host_genus_legend_palette.tsv"), sep = "\t")
  data.table::fwrite(data.frame(Primate_group = names(group_strip_cols),
    Family_or_subfamily = vapply(names(group_strip_cols), function(g)
      paste(unique(group_families[[g]]), collapse = "; "), character(1)),
    strip_colour = unname(group_strip_cols),
    background_colour = unname(group_background_cols[names(group_strip_cols)]),
    label_colour = unname(group_label_cols[names(group_strip_cols)])),
    file.path(out_dir, "primate_group_strip_palette.tsv"), sep = "\t")
  data.table::fwrite(data.frame(Species_tree = names(species_cols),
    Family_or_subfamily = tips$Colour_group[match(names(species_cols), tips$Species_tree)],
    colour = unname(species_cols)),
    file.path(out_dir, "species_colour_palette.tsv"), sep = "\t")
  silhouette_placement$asset_file <- unname(icon_files[silhouette_placement$taxon])
  data.table::fwrite(silhouette_placement,
    file.path(out_dir, "silhouette_plot_positions.tsv"), sep = "\t")
  message("Wrote aligned Figure 1a: ", nrow(pd), " samples and ", nrow(tips),
          " host species; output: ", out_dir)
})
