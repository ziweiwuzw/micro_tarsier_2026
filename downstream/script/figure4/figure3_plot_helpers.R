# Figure 3 plotting helpers extracted from the SGB-level Figure 1 plotting code.
# Only the functions and colour definitions used by Figure 3 are retained.

write_tsv <- function(x, name) data.table::fwrite(x, file.path(out, name), sep = "\t")

focus_species <- "Cephalopachus_bancanus"

representative_species <- c("Macaca_fuscata", "Rhinopithecus_bieti", "Gorilla_gorilla", "Nomascus_siki", "Propithecus_verreauxi", "Cephalopachus_bancanus", "Hapalemur_aureus", "Xanthonycticebus_pygmaeus", "Indri_indri", "Nomascus_concolor", "Pan_troglodytes", "Cebus_capucinus")

genus_cols <- c(Pan = "#E64B35", Gorilla = "#B51F3D", Nomascus = "#E48532", Papio = "#F0A33A", Macaca = "#D9A843", Chlorocebus = "#9BAE42", Colobus = "#4A9B65", Trachypithecus = "#2B9C89", Pygathrix = "#21A6A2", Rhinopithecus = "#287CAE", Cebus = "#3968B0", Cephalopachus = "#C132A2", Prolemur = "#36884F", Hapalemur = "#73AD56", Eulemur = "#79B58B", Microcebus = "#5F72A8", Propithecus = "#7E5CB2", Indri = "#AA77BE", Xanthonycticebus = "#97668D")

diet_cols <- c(Folivore = "#00A087", Omnivore = "#3C5488FF", Insectivore = "#E64B35", Frugivore = "#8491B4FF", Other_herbivores = "#7E6148")

diet_symbols <- c(Folivore = "▲", Omnivore = "●", Insectivore = "■", Frugivore = "◆", Other_herbivores = "✦")

diet_symbol_pt <- c(Folivore = 8.5, Omnivore = 10, Insectivore = 9.5, Frugivore = 9.5, Other_herbivores = 9.5)

tangle <- function(micro_tree, colour_mode, inward_labels = TRUE, x_limits = c(-0.25, 1.25), support_targets = FALSE, tree_gap_shift = 0, support_min = NULL, host_left = FALSE) {
    tree_font_mm <- getOption("figure.plot.tree_font_mm", 4.8)
    tree_legend_pt <- getOption("figure.plot.tree_legend_pt", 14)
    if (!is.numeric(tree_font_mm) || length(tree_font_mm) != 1L || !is.finite(tree_font_mm) || tree_font_mm <= 0 || !is.numeric(tree_legend_pt) || length(tree_legend_pt) != 1L || !is.finite(tree_legend_pt) || tree_legend_pt <= 0 || !is.numeric(tree_gap_shift) || length(tree_gap_shift) != 1L || !is.finite(tree_gap_shift) || tree_gap_shift < 0 || tree_gap_shift > 0.08 || !is.numeric(x_limits) || length(x_limits) != 2L || any(!is.finite(x_limits)) || x_limits[1] >= 0 || x_limits[2] <= 1)
        stop("Invalid tree font size or horizontal limits")
    for (pair in getOption("figure.micro_rotate", list())) {
        if (!all(pair %in% micro_tree$tip.label))
            stop("Rotation species absent from this tree")
        node <- ape::getMRCA(micro_tree, pair)
        micro_tree <- ape::rotate(micro_tree, node = node)
    }
    host_plot_tree <- ape::keep.tip(host_tree, micro_tree$tip.label)
    host_diet_table <- unique(meta[, c("host_species", "diet_group")])
    host_diet <- stats::setNames(host_diet_table$diet_group, host_diet_table$host_species)
    if (anyNA(host_diet[host_plot_tree$tip.label]))
        stop("Host-tree tip lacks diet")
    h <- as.data.frame(ggtree::ggtree(host_plot_tree, branch.length = "none", ladderize = FALSE)$data)
    h$branch_category <- vapply(h$node, function(node) {
        tips_below <- if (node <= length(host_plot_tree$tip.label))
            node
        else phangorn::Descendants(host_plot_tree, node, type = "tips")[[1]]
        diets_below <- unique(unname(host_diet[host_plot_tree$tip.label[tips_below]]))
        if (length(diets_below) == 1L)
            diets_below
        else "Mixed"
    }, character(1))
    host_order <- h$label[h$isTip][order(h$y[h$isTip])]
    tip_order <- function(tr) {
        n_tip <- length(tr$tip.label)
        root <- setdiff(tr$edge[, 1], tr$edge[, 2])[1]
        children <- split(tr$edge[, 2], tr$edge[, 1])
        visit <- function(node) {
            if (node <= n_tip)
                return(tr$tip.label[node])
            unlist(lapply(children[[as.character(node)]], visit), use.names = FALSE)
        }
        visit(root)
    }
    crossing_score <- function(tr) {
        position <- match(tip_order(tr), host_order)
        sum(vapply(seq_len(length(position) - 1L), function(i) sum(position[(i + 1L):length(position)] < position[i]), numeric(1)))
    }
    rotate_micro_for_host <- function(tr) {
        best_score <- crossing_score(tr)
        repeat {
            improved <- FALSE
            internal_nodes <- (length(tr$tip.label) + 1L):(length(tr$tip.label) + tr$Nnode)
            for (node in internal_nodes) {
                n_child <- sum(tr$edge[, 1] == node)
                if (n_child < 2L)
                  next
                for (i in seq_len(n_child - 1L)) {
                  for (j in (i + 1L):n_child) {
                    candidate <- ape::rotate(tr, node = node, polytom = c(i, j))
                    candidate_score <- crossing_score(candidate)
                    if (candidate_score < best_score) {
                      tr <- candidate
                      best_score <- candidate_score
                      improved <- TRUE
                    }
                  }
                }
            }
            if (!improved)
                break
        }
        tr
    }
    micro_tree <- shortest_microbiome_embedding(micro_tree, host_order)
    m <- as.data.frame(ggtree::ggtree(micro_tree, branch.length = "none", ladderize = FALSE)$data)
    tree_span <- if (inward_labels)
        0.14
    else 0.4
    micro_span <- getOption("figure.plot.micro_tree_span", tree_span)
    host_span <- getOption("figure.plot.host_tree_span", tree_span)
    micro_offset <- getOption("figure.plot.micro_tree_offset", 0)
    if (any(!is.finite(c(micro_span, host_span))) || any(c(micro_span, host_span) <= 0) || any(c(micro_span, host_span) >= 0.4) || length(micro_offset) != 1L || !is.finite(micro_offset) || micro_offset < 0 || micro_offset > 0.12)
        stop("Tree spans or microbiome-tree offset are invalid")
    h$x <- 1 - host_span * h$x/max(h$x)
    h$y <- (h$y - 0.5)/length(micro_tree$tip.label)
    m$x <- micro_span * m$x/max(m$x)
    m$y <- (m$y - 0.5)/length(micro_tree$tip.label)
    m$x <- m$x + micro_offset + tree_gap_shift
    h$x <- h$x - tree_gap_shift
    if (host_left) {
        h$x <- 1 - h$x
        m$x <- 1 - m$x
    }
    support_labels <- data.frame(x = numeric(), y = numeric(), label = character())
    if (support_targets || !is.null(support_min)) {
        n_tip <- length(micro_tree$tip.label)
        root_node <- setdiff(micro_tree$edge[, 1], micro_tree$edge[, 2])[1]
        target_species <- intersect(micro_tree$tip.label, names(host_diet)[host_diet %in% c("Omnivore", "Insectivore")])
        parent_by_child <- stats::setNames(micro_tree$edge[, 1], micro_tree$edge[, 2])
        ancestors <- function(species) {
            node <- match(species, micro_tree$tip.label)
            path <- integer()
            repeat {
                parent <- parent_by_child[[as.character(node)]]
                if (is.null(parent) || parent == root_node)
                  break
                if (parent > n_tip)
                  path <- c(path, parent)
                node <- parent
            }
            path
        }
        selected_nodes <- if (is.null(support_min))
            unique(unlist(lapply(target_species, ancestors), use.names = FALSE))
        else {
            if (length(support_min) != 1L || !is.finite(support_min) || support_min < 0 || support_min > 100)
                stop("support_min must be between 0 and 100")
            nodes <- (n_tip + 1L):(n_tip + micro_tree$Nnode)
            nodes <- setdiff(nodes, root_node)
            values <- suppressWarnings(as.numeric(micro_tree$node.label[nodes - n_tip]))
            nodes[!is.na(values) & values >= support_min]
        }
        support_labels <- m[m$node %in% selected_nodes, c("node", "x", "y"), drop = FALSE]
        support_labels$label <- micro_tree$node.label[support_labels$node - n_tip]
        support_labels <- support_labels[!is.na(support_labels$label) & support_labels$label != "", , drop = FALSE]
        fixed_support <- isTRUE(getOption("figure.plot.support_fixed", FALSE))
        if (fixed_support) {
            # Keep each number on its node's horizontal level. Move crowded
            # labels into short lanes and connect them to the exact node.
            support_labels$node_x <- support_labels$x
            support_labels$node_y <- support_labels$y
            support_labels$x <- support_labels$node_x - 0.008
            widths <- ifelse(nchar(support_labels$label) == 3L, 0.040, 0.028)
            order_ids <- if (nrow(support_labels)) order(-support_labels$y, -support_labels$node_x) else integer()
            placed <- integer()
            for (i in order_ids) {
                repeat {
                    collides <- placed[
                        abs(support_labels$y[placed] - support_labels$y[i]) < 0.034 &
                        support_labels$x[i] - widths[i] < support_labels$x[placed] + 0.010 &
                        support_labels$x[i] > support_labels$x[placed] - widths[placed] - 0.010]
                    if (!length(collides)) break
                    support_labels$x[i] <- min(support_labels$x[collides] - widths[collides]) - 0.014
                }
                placed <- c(placed, i)
            }
        } else {
            support_labels$x <- support_labels$x + (if (host_left) 1 else -1) *
                if (is.null(support_min)) 0.025 else 0.055
            support_labels$y <- support_labels$y + 0.008
        }
    }
    segments <- function(d) {
        child <- d[d$node != d$parent, c("node", "parent", "x", "y")]
        par <- d[, c("node", "x", "y")]
        names(par) <- c("parent", "px", "py")
        e <- merge(child, par, by = "parent", sort = FALSE)
        rbind(data.frame(x = e$px, xend = e$x, y = e$y, yend = e$y, node = e$node), data.frame(x = e$px, xend = e$px, y = e$py, yend = e$y, node = e$parent))
    }
    host_segments <- segments(h)
    host_segments$category <- h$branch_category[match(host_segments$node, h$node)]
    if (anyNA(host_segments$category))
        stop("Host branch diet mapping failed")
    conn <- merge(h[h$isTip, c("label", "x", "y")], m[m$isTip, c("label", "x", "y")], by = "label", suffixes = c("_host", "_micro"))
    label_width <- getOption("figure.plot.tree_label_char_width", 0.0105) *
        nchar(gsub("_", " ", conn$label)) + 0.018
    if (inward_labels) {
        if (host_left) {
            conn$x_host <- conn$x_host + 0.022 + label_width
            conn$x_micro <- conn$x_micro - 0.022 - label_width
        } else {
            conn$x_micro <- conn$x_micro + 0.022 + label_width
            conn$x_host <- conn$x_host - 0.012 - label_width
        }
    }
    else {
        conn$x_micro <- conn$x_micro - 0.012
        conn$x_host <- conn$x_host + 0.012
    }
    host_tips <- h[h$isTip, c("label", "x", "y")]
    micro_tips <- m[m$isTip, c("label", "x", "y")]
    host_tips$colour_key <- unname(host_diet[host_tips$label])
    micro_tips$colour_key <- unname(host_diet[micro_tips$label])
    if (anyNA(host_tips$colour_key) || anyNA(micro_tips$colour_key))
        stop("Tree tip colour mapping failed")
    diet_shapes <- c(Folivore = 17, Omnivore = 16, Insectivore = 15, Frugivore = 18, Other_herbivores = 8)
    host_tips$shape_key <- host_tips$colour_key
    micro_tips$shape_key <- micro_tips$colour_key
    tips <- rbind(host_tips, micro_tips)
    colours <- c(diet_cols, genus_cols, Mixed = "#555555")
    support_layer <- if (isTRUE(getOption("figure.plot.support_fixed", FALSE))) {
        list(
            ggplot2::geom_segment(data = support_labels,
                ggplot2::aes(x = x + 0.003, y = y, xend = node_x, yend = node_y),
                inherit.aes = FALSE, linewidth = 0.22, colour = "#777777",
                show.legend = FALSE),
            ggplot2::geom_label(data = support_labels,
                ggplot2::aes(x = x, y = y, label = label),
                inherit.aes = FALSE,
                size = getOption("figure.plot.tree_support_mm", 5.6),
                hjust = 1, vjust = 0.5, fontface = "plain",
                colour = "#222222", fill = "white", label.size = NA,
                label.padding = grid::unit(0.015, "lines"), show.legend = FALSE)
        )
    } else {
        ggrepel::geom_text_repel(data = support_labels,
        ggplot2::aes(x = x, y = y, label = label), inherit.aes = FALSE, size = getOption("figure.plot.tree_support_mm", 5.6), hjust = 1, fontface = "plain", colour = "#222222", box.padding = if (is.null(support_min))
            0.15
        else 0.45, point.padding = if (is.null(support_min))
            0.02
        else 0.12, force = if (is.null(support_min))
            5
        else 20, direction = "both", max.overlaps = Inf, min.segment.length = 0, segment.colour = NA, seed = 20261110, show.legend = FALSE)
    }
    p <- ggplot2::ggplot() + ggplot2::geom_segment(data = conn, ggplot2::aes(x_host, y_host, xend = x_micro, yend = y_micro), linetype = "dashed", colour = "#C4C4C4", linewidth = 0.22) + ggplot2::geom_segment(data = host_segments, ggplot2::aes(x, y, xend = xend, yend = yend, colour = category), linewidth = 0.55, show.legend = FALSE) + ggplot2::geom_segment(data = segments(m), ggplot2::aes(x, y, xend = xend, yend = yend), colour = "#333333", linewidth = 0.3) + support_layer + ggplot2::geom_point(data = host_tips, ggplot2::aes(x, y, colour = colour_key, shape = shape_key), size = 3.2, show.legend = FALSE) + ggplot2::geom_point(data = micro_tips, ggplot2::aes(x = x + if (host_left) -0.006 else 0.006, y, colour = colour_key, shape = shape_key), size = 3.2) + ggplot2::geom_point(data = tips[tips$label == focus_species & tips$x > 0.5, , drop = FALSE], ggplot2::aes(x,
        y, colour = colour_key, shape = shape_key), size = 4.2, show.legend = FALSE) + ggplot2::geom_label(data = transform(tips[tips$label == focus_species & tips$x < 0.5, , drop = FALSE], label_x = x + 0.022, label_hjust = 0), ggplot2::aes(x = label_x, y, label = gsub("_", " ", label), hjust = label_hjust, colour = colour_key), size = tree_font_mm, nudge_y = 0.012, fontface = "bold.italic", label.size = NA, label.padding = grid::unit(0.05, "lines"), fill = "#FFF0D9", show.legend = FALSE) + ggplot2::geom_label(data = transform(tips[tips$label ==
        focus_species & tips$x > 0.5, , drop = FALSE], label_x = if (inward_labels)
        x - if (host_left) 0.022 else 0.012
    else x + 0.012, label_hjust = if (inward_labels)
        1
    else 0), ggplot2::aes(x = label_x, y, label = gsub("_", " ", label), hjust = label_hjust, colour = colour_key), size = tree_font_mm, nudge_y = 0.012, fontface = "bold.italic", label.size = NA, label.padding = grid::unit(0.05, "lines"), fill = "#FFF0D9", show.legend = FALSE) + ggplot2::geom_label(data = tips[tips$x < 0.5 & tips$label != focus_species, , drop = FALSE], ggplot2::aes(x = if (inward_labels)
        x + 0.022
    else x - 0.012, y, label = gsub("_", " ", label), colour = colour_key), hjust = if (inward_labels)
        0
    else 1, size = tree_font_mm, nudge_y = 0.012, fontface = "italic", label.size = NA, label.padding = grid::unit(0.05, "lines"), fill = "white", show.legend = FALSE) + ggplot2::geom_label(data = tips[tips$x > 0.5 & tips$label != focus_species, , drop = FALSE], ggplot2::aes(x = if (inward_labels)
        x - if (host_left) 0.022 else 0.012
    else x + 0.012, y, label = gsub("_", " ", label), colour = colour_key), hjust = if (inward_labels)
        1
    else 0, size = tree_font_mm, nudge_y = 0.012, fontface = "italic", label.size = NA, label.padding = grid::unit(0.05, "lines"), fill = "white", show.legend = FALSE) + ggplot2::scale_colour_manual(values = colours, breaks = sort(names(diet_cols)), labels = function(z) gsub("_", " ", z), name = "Host diet") + ggplot2::scale_shape_manual(values = diet_shapes, breaks = sort(names(diet_cols)), labels = function(z) gsub("_", " ", z), name = "Host diet") + ggplot2::guides(colour = "none", shape = ggplot2::guide_legend(nrow = 1,
        byrow = TRUE, override.aes = list(colour = unname(diet_cols[sort(names(diet_cols))]), size = 2.8, alpha = 1))) + ggplot2::annotate("text", x = 0.2, y = 1.035, label = if (host_left) "Host tree" else "Microbiome tree", size = tree_font_mm) + ggplot2::annotate("text", x = 0.8, y = 1.035, label = if (host_left) "Microbiome tree" else "Host tree", size = tree_font_mm) + ggplot2::coord_cartesian(xlim = x_limits, ylim = c(0, 1.055), clip = "off") + ggplot2::theme_void() + ggplot2::theme(legend.position = "bottom", legend.text = ggplot2::element_text(size = tree_legend_pt),
        legend.title = ggplot2::element_text(size = tree_legend_pt), plot.background = ggplot2::element_rect(fill = "white", colour = NA), panel.background = ggplot2::element_rect(fill = "white", colour = NA))
    # Species names are neutral; tip symbols and the diet legend keep diet colours.
    for (i in seq_along(p$layers)) {
        if (inherits(p$layers[[i]]$geom, "GeomLabel")) {
            p$layers[[i]]$mapping$colour <- NULL
            p$layers[[i]]$aes_params$colour <- "#222222"
        }
    }
    p
}

plot_ord <- function(x, title, mode, show_legend = FALSE, label_size = 5.5, highlight_focal_points = TRUE) {
    key <- if (mode == "diet")
        "diet_group"
    else "host_genus"
    colours <- if (mode == "diet")
        diet_cols
    else genus_cols
    cent <- aggregate(cbind(PCoA1, PCoA2) ~ host_species, x, mean)
    focal <- cent[cent$host_species == focus_species, c("PCoA1", "PCoA2")]
    cent$centroid_distance <- sqrt((cent$PCoA1 - focal$PCoA1)^2 + (cent$PCoA2 - focal$PCoA2)^2)
    nearest <- head(cent[cent$host_species != focus_species, ][order(cent[cent$host_species != focus_species, "centroid_distance"]), ], 3)
    cent$label <- gsub("_", " ", cent$host_species)
    nearest$label <- gsub("_", " ", nearest$host_species)
    safe_title <- gsub("[^A-Za-z0-9._-]+", "_", title)
    safe_title <- gsub("^_+|_+$", "", safe_title)
    write_tsv(nearest[, c("host_species", "centroid_distance")], paste0("nearest_to_Cephalopachus_", safe_title, ".tsv"))
    nearest_points <- x[x$host_species %in% nearest$host_species, , drop = FALSE]
    cent$n <- as.integer(table(x$host_species)[cent$host_species])
    cent <- cent[cent$host_species %in% representative_species, ]
    diet_by_species <- unique(x[, c("host_species", "diet_group")])
    if (anyDuplicated(diet_by_species$host_species))
        stop("A host species has more than one diet group")
    cent$diet_group <- as.character(diet_by_species$diet_group[match(cent$host_species, diet_by_species$host_species)])
    if (anyNA(cent$diet_group) || !all(cent$diet_group %in% names(diet_cols)))
        stop("Missing diet colour for a PCoA species label")
    cent$label[cent$host_species == "Xanthonycticebus_pygmaeus"] <- "Xanthonycticebus pygmaeus"
    cent$is_focal <- cent$host_species == focus_species
    x_span <- diff(range(x$PCoA1, finite = TRUE))
    y_span <- diff(range(x$PCoA2, finite = TRUE))
    ko_jaccard <- identical(as.character(x$metric[1]), "KO_presence_Jaccard")
    focal_for_label <- cent[cent$is_focal, , drop = FALSE]
    if (nrow(focal_for_label) != 1L)
        stop("Expected one focal-host centroid")
    x_min <- min(x$PCoA1)
    y_min <- min(x$PCoA2)
    x_direction <- if (focal_for_label$PCoA1 < x_min + 0.35 * x_span)
        1
    else -1
    y_direction <- if (focal_for_label$PCoA2 > y_min + 0.75 * y_span)
        -1
    else 1
    cent$label_nudge_x <- 0
    cent$label_nudge_y <- 0
    upper_left <- cent$host_species %in% c("Gorilla_gorilla", "Macaca_fuscata")
    upper_left_offset <- getOption("figure.plot.gorilla_macaca_upper_left", c(0.1, 0.1))
    cent$label_nudge_x[upper_left] <- -upper_left_offset[1] * x_span
    cent$label_nudge_y[upper_left] <- upper_left_offset[2] * y_span
    bieti_lower_left <- getOption("figure.plot.bieti_lower_left", c(0.12, 0.12))
    cent$label_nudge_x[cent$host_species == "Rhinopithecus_bieti"] <- -bieti_lower_left[1] * x_span
    cent$label_nudge_y[cent$host_species == "Rhinopithecus_bieti"] <- -bieti_lower_left[2] * y_span
    cent$label_nudge_y[cent$host_species == "Nomascus_siki"] <- getOption("figure.plot.nomascus_siki_up_fraction", 0.18) * y_span
    if (isTRUE(getOption("figure.plot.supp_spread_aitchison_labels", FALSE)) &&
        identical(as.character(x$metric[1]), "SGB_Aitchison"))
        cent$label_nudge_x[cent$host_species == "Hapalemur_aureus"] <- 0.08 * x_span
    if (identical(as.character(x$metric[1]), "unweighted_UniFrac"))
        cent$label_nudge_y[cent$host_species == "Xanthonycticebus_pygmaeus"] <- -0.18 * y_span
    cent$label_nudge_x[cent$is_focal] <- x_direction * 0.08 * x_span
    cent$label_nudge_y[cent$is_focal] <- y_direction * 0.08 * y_span
    if (ko_jaccard) {
        ko_macaca_offset <- getOption("figure.plot.ko_jaccard_macaca_upper_left", c(0.3, 0.2))
        cent$label_nudge_x[cent$host_species == "Macaca_fuscata"] <- -ko_macaca_offset[1] * x_span
        cent$label_nudge_y[cent$host_species == "Macaca_fuscata"] <- ko_macaca_offset[2] * y_span
        cent$label_nudge_y[cent$host_species == "Cebus_capucinus"] <- 0.14 * y_span
        cent$label_nudge_x[cent$is_focal] <- x_min + 0.55 * x_span - focal_for_label$PCoA1
        cent$label_nudge_y[cent$is_focal] <- y_min + 0.72 * y_span - focal_for_label$PCoA2
    }
    label_padding <- getOption("figure.plot.beta_label_box_padding", 0.6)
    label_force <- getOption("figure.plot.beta_label_force", 30)
    p <- ggplot2::ggplot(x, ggplot2::aes(PCoA1, PCoA2)) + ggplot2::geom_point(ggplot2::aes(colour = .data[[key]]), size = 1, alpha = 0.62) + (if (highlight_focal_points)
        ggplot2::geom_point(data = x[x$host_species == focus_species, , drop = FALSE], ggplot2::aes(x = PCoA1, y = PCoA2), inherit.aes = FALSE, shape = 21, fill = NA, colour = "#222222", size = 3.1, stroke = 0.65, show.legend = FALSE)
    else NULL) + ggrepel::geom_label_repel(data = cent, ggplot2::aes(label = label), show.legend = FALSE, seed = 222, max.overlaps = Inf, min.segment.length = 0, size = label_size, max.iter = 50000, max.time = 10, force = label_force, force_pull = 0.05, point.padding = 0.35, fontface = ifelse(cent$is_focal, "bold.italic", "italic"), box.padding = label_padding, nudge_x = cent$label_nudge_x, nudge_y = cent$label_nudge_y, fill = ifelse(cent$is_focal, "#FFF1EF", "white"), colour = unname(diet_cols[cent$diet_group]),
        segment.colour = "#555555", segment.size = 0.5) + ggplot2::scale_colour_manual(values = colours, labels = if (mode == "diet")
        function(z) gsub("_", " ", z)
    else ggplot2::waiver()) + ggplot2::labs(title = title, x = sprintf("PCoA1 (%.1f%%)", x$PCoA1_percent[1]), y = sprintf("PCoA2 (%.1f%%)", x$PCoA2_percent[1]), colour = if (mode == "diet")
        "Host diet"
    else "Host genus") + ggplot2::theme_classic(base_size = 11, base_family = "sans") + ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"), legend.position = if (show_legend)
        "bottom"
    else "none", legend.text = ggplot2::element_text(size = 13))
    p <- p + ggplot2::guides(colour = ggplot2::guide_legend(nrow = if (mode == "host")
        2
    else 1, byrow = TRUE, override.aes = list(size = 2.3, alpha = 1)))
    if (!show_legend)
        p <- p + ggplot2::guides(colour = "none")
    p
}

# Rotate only the microbiome consensus tree to shorten host--microbiome
# connectors. The host tree and every clade of the microbiome tree stay fixed.
shortest_microbiome_embedding <- function(tree, host_order) {
  stopifnot(inherits(tree, "phylo"), setequal(tree$tip.label, host_order),
            !anyDuplicated(host_order))
  n <- length(tree$tip.label)
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  stopifnot(length(root) == 1L)
  children <- split(tree$edge[, 2], tree$edge[, 1])
  rank <- stats::setNames(seq_along(host_order), host_order)
  descendants <- vector("list", n + tree$Nnode)
  get_descendants <- function(node) {
    if (!is.null(descendants[[node]])) return(descendants[[node]])
    ans <- if (node <= n) unname(rank[tree$tip.label[node]]) else
      unlist(lapply(children[[as.character(node)]], get_descendants),
             use.names = FALSE)
    descendants[[node]] <<- ans
    ans
  }
  get_descendants(root)
  memo <- new.env(parent = emptyenv())
  better <- function(a, b) {
    for (j in seq_along(a)) {
      if (a[j] < b[j]) return(TRUE)
      if (a[j] > b[j]) return(FALSE)
    }
    FALSE
  }
  solve <- function(node, start) {
    key <- paste(node, start, sep = ":")
    if (exists(key, memo, inherits = FALSE)) return(get(key, memo))
    if (node <= n) {
      diff <- start - unname(rank[tree$tip.label[node]])
      ans <- list(score = c(abs(diff), diff^2, 0),
                  newick = tree$tip.label[node],
                  tip_order = tree$tip.label[node])
      assign(key, ans, memo)
      return(ans)
    }
    kids <- children[[as.character(node)]]
    k <- length(kids)
    stopifnot(k >= 2L, k <= 20L)
    sizes <- lengths(descendants[kids])
    if (k >= 18L) {
      # Unit-size child subtrees can be kept in host order in an optimum.
      # This reduces the KO tree's 20-way root to a tiny subset program over
      # its three non-singleton child subtrees.
      singles <- which(sizes == 1L)
      singles <- singles[order(vapply(singles, function(j)
        descendants[[kids[j]]][1L], numeric(1)))]
      blocks <- which(sizes > 1L)
      nb <- length(blocks)
      ns <- length(singles)
      masks <- bitwShiftL(1L, nb)
      state <- function(mask, s) mask * (ns + 1L) + s + 1L
      sums <- matrix(Inf, nrow = masks * (ns + 1L), ncol = 3L)
      prev_mask <- prev_s <- prev_kid <- rep(NA_integer_, nrow(sums))
      sums[state(0L, 0L), ] <- 0
      for (mask in 0:(masks - 1L)) for (s in 0:ns) {
        at <- state(mask, s)
        if (!is.finite(sums[at, 1L])) next
        present_blocks <- which(vapply(seq_len(nb), function(j)
          bitwAnd(mask, bitwShiftL(1L, j - 1L)) != 0L, logical(1)))
        placed <- c(singles[seq_len(s)], blocks[present_blocks])
        used <- s + if (length(present_blocks))
          sum(sizes[blocks[present_blocks]]) else 0L
        placed_ranks <- if (length(placed))
          unlist(descendants[kids[placed]], use.names = FALSE) else integer()
        choices <- c(if (s < ns) singles[s + 1L],
                     blocks[setdiff(seq_len(nb), present_blocks)])
        for (j in choices) {
          child_ans <- solve(kids[j], start + used)
          inversions <- if (length(placed_ranks))
            sum(outer(placed_ranks, descendants[[kids[j]]], `>`)) else 0L
          candidate <- sums[at, ] + child_ans$score + c(0, 0, inversions)
          next_s <- s + as.integer(j %in% singles)
          next_mask <- mask
          if (j %in% blocks)
            next_mask <- bitwOr(mask, bitwShiftL(1L, match(j, blocks) - 1L))
          dest <- state(next_mask, next_s)
          if (better(candidate, sums[dest, ])) {
            sums[dest, ] <- candidate
            prev_mask[dest] <- mask
            prev_s[dest] <- s
            prev_kid[dest] <- j
          }
        }
      }
      mask <- masks - 1L
      s <- ns
      final_score <- sums[state(mask, s), ]
      order <- integer()
      while (mask != 0L || s != 0L) {
        at <- state(mask, s)
        order <- c(prev_kid[at], order)
        next_mask <- prev_mask[at]
        s <- prev_s[at]
        mask <- next_mask
      }
    } else {
      all_masks <- bitwShiftL(1L, k)
      sums <- matrix(Inf, nrow = all_masks, ncol = 3L)
      prev_mask <- rep(NA_integer_, all_masks)
      prev_kid <- rep(NA_integer_, all_masks)
      sums[1L, ] <- 0
      for (mask in 0:(all_masks - 2L)) {
        if (!is.finite(sums[mask + 1L, 1L])) next
        present <- which(vapply(seq_len(k), function(j)
          bitwAnd(mask, bitwShiftL(1L, j - 1L)) != 0L, logical(1)))
        used <- if (length(present)) sum(sizes[present]) else 0L
        placed_ranks <- if (length(present))
          unlist(descendants[kids[present]], use.names = FALSE) else integer()
        for (j in setdiff(seq_len(k), present)) {
          child_ans <- solve(kids[j], start + used)
          inversions <- if (length(placed_ranks))
            sum(outer(placed_ranks, descendants[[kids[j]]], `>`)) else 0L
          candidate <- sums[mask + 1L, ] + child_ans$score +
            c(0, 0, inversions)
          next_mask <- bitwOr(mask, bitwShiftL(1L, j - 1L))
          if (better(candidate, sums[next_mask + 1L, ])) {
            sums[next_mask + 1L, ] <- candidate
            prev_mask[next_mask + 1L] <- mask
            prev_kid[next_mask + 1L] <- j
          }
        }
      }
      mask <- all_masks - 1L
      final_score <- sums[all_masks, ]
      order <- integer()
      while (mask != 0L) {
        order <- c(prev_kid[mask + 1L], order)
        mask <- prev_mask[mask + 1L]
      }
    }
    pos <- start
    parts <- character(k)
    tips <- character()
    for (a in seq_along(order)) {
      j <- order[a]
      child_ans <- solve(kids[j], pos)
      parts[a] <- child_ans$newick
      tips <- c(tips, child_ans$tip_order)
      pos <- pos + sizes[j]
    }
    label <- tree$node.label[node - n]
    if (is.na(label)) label <- ""
    ans <- list(score = final_score,
                newick = paste0("(", paste(parts, collapse = ","), ")", label),
                tip_order = tips)
    assign(key, ans, memo)
    ans
  }
  optimum <- solve(root, 1L)
  rotated <- ape::read.tree(text = paste0(optimum$newick, ";"))
  stopifnot(isTRUE(ape::all.equal.phylo(tree, rotated,
                                      use.edge.length = FALSE)),
            setequal(tree$tip.label, rotated$tip.label))
  attr(rotated, "embedding_score") <- optimum$score
  rotated
}
