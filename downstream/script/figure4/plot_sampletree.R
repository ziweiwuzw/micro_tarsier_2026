# Source this file in R or RStudio to build the count-positive sample-level trees.
# The first tree uses the new full-depth bacterial SGB TPM. The second uses the
# KO potential built from binary annotations of one representative MAG per SGB.
# Neither tree aggregates samples by host.

project <- normalizePath(Sys.getenv("TARSIER_ROOT", "."))
sample_tree_config <- list(
  input_root = project,
  tpm_file = file.path(project, "data/meta/sample_x_sgb_tpm.tsv"),
  count_file = file.path(project, "data/meta/sample_x_sgb_tpm.tsv"),
  ko_file = file.path(project, "data/figure3/inputs/SGB_x_KO_representative_binary_sparse.rds"),
  metadata = file.path(project, "data/meta/analysis_metadata.tsv"),
  genus_colours = file.path(project, "data/figure4/sampletree/host_genus_colour_input.tsv"),
  output = file.path(project, "data/figure4/sampletree")
)

required_packages <- c("data.table", "Matrix", "vegan", "ape", "ggplot2",
                       "ggtree", "ggtreeExtra", "ggnewscale", "colorspace",
                       "svglite", "ragg")
missing_packages <- required_packages[!vapply(required_packages,
                                              requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_packages)) stop("Missing R packages: ", paste(missing_packages, collapse = ", "))
library(ggplot2)
library(ggtree)

input_root <- normalizePath(sample_tree_config$input_root, mustWork = TRUE)
output_dir <- sample_tree_config$output
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
read_tsv <- function(path) data.table::fread(path, check.names = FALSE)
write_tsv <- function(x, name) data.table::fwrite(x, file.path(output_dir, name), sep = "\t")

tpm_path <- normalizePath(sample_tree_config$tpm_file, mustWork = TRUE)
count_path <- normalizePath(sample_tree_config$count_file, mustWork = TRUE)
taxonomy_path <- file.path(input_root, "data/meta/sgb_taxonomy_gtdbtk.tsv")
tpm_table <- read_tsv(tpm_path)
count_table <- read_tsv(count_path)
count_table <- count_table[match(tpm_table$sample_id, sample_id)]
taxonomy <- read_tsv(taxonomy_path)
metadata <- read_tsv(sample_tree_config$metadata)
stopifnot("sample_id" %in% names(tpm_table), "sgb_id" %in% names(taxonomy),
          "domain" %in% names(taxonomy),
          all(c("sample_id", "host_species", "diet") %in% names(metadata)))
if (anyDuplicated(tpm_table$sample_id) || anyDuplicated(metadata$sample_id))
  stop("Duplicate sample identifiers")
if (!identical(names(tpm_table), names(count_table)) ||
    !identical(tpm_table$sample_id, count_table$sample_id))
  stop("484-sample TPM and subset count tables do not align")
if (!setequal(tpm_table$sample_id, metadata$sample_id))
  stop("TPM table and host metadata have different samples")
sgb_ids <- setdiff(names(tpm_table), "sample_id")
if (anyDuplicated(sgb_ids) || !setequal(sgb_ids, taxonomy$sgb_id))
  stop("TPM SGB identifiers and taxonomy do not match")

metadata <- as.data.frame(metadata[match(tpm_table$sample_id, metadata$sample_id)])
metadata$host_genus <- sub("_.*$", "", metadata$host_species)
metadata$diet_group <- ifelse(
  metadata$diet == "Other herbivores (Frug/Fol or Frug/Gum)",
  "Other herbivores", metadata$diet)
rownames(metadata) <- metadata$sample_id

all_tpm <- as.matrix(tpm_table[, ..sgb_ids])
storage.mode(all_tpm) <- "double"
rownames(all_tpm) <- tpm_table$sample_id
all_counts <- as.matrix(count_table[, ..sgb_ids])
rownames(all_counts) <- count_table$sample_id
if (anyNA(all_counts) || any(all_counts < 0) ||
    !identical(all_counts > 0, all_tpm > 0))
  stop("New full-depth TPM and count-positive detection do not align")
rm(count_table, all_counts)
if (anyNA(all_tpm) || any(!is.finite(all_tpm)) || any(all_tpm < 0))
  stop("TPM matrix contains invalid values")
raw_tpm_sums <- rowSums(all_tpm)
if (any(raw_tpm_sums <= 0) || any(abs(raw_tpm_sums - 1e6) > 0.01))
  stop("Full-depth sample TPM totals are invalid")

bac_ids <- taxonomy$sgb_id[taxonomy$domain == "d__Bacteria"]
bac_tpm <- all_tpm[, bac_ids, drop = FALSE]
bac_sums <- rowSums(bac_tpm)
if (any(bac_sums <= 0)) stop("A sample has no count-positive bacterial SGBs")
# Full-depth TPM sums to one million across bacteria and archaea. Restore a
# unit sum after selecting bacteria so Bray-Curtis compares composition.
bac_relative <- sweep(bac_tpm, 1, bac_sums, "/")
stopifnot(all(abs(rowSums(bac_relative) - 1) < 1e-10))
sgb_distance <- vegan::vegdist(bac_relative, method = "bray")

ko_binary <- readRDS(sample_tree_config$ko_file)
stopifnot(inherits(ko_binary, "dgCMatrix"), nrow(ko_binary) == 2978L,
          ncol(ko_binary) == 7592L,
          identical(rownames(ko_binary), sgb_ids), all(ko_binary@x == 1))
ko_ids <- colnames(ko_binary)
ko_abundance <- as.matrix(all_tpm %*% ko_binary)
ko_clr <- log1p(ko_abundance)
ko_clr <- sweep(ko_clr, 1, rowMeans(ko_clr), "-")
ko_distance <- stats::dist(ko_clr, method = "euclidean")

genus_palette_table <- read_tsv(sample_tree_config$genus_colours)
genus_palette <- setNames(genus_palette_table$colour, genus_palette_table$host_genus)
if (!all(metadata$host_genus %in% names(genus_palette)))
  stop("A host genus has no established Figure 1 colour")
species_levels <- sort(unique(metadata$host_species))
species_palette <- setNames(character(length(species_levels)), species_levels)
for (genus in unique(metadata$host_genus)) {
  species <- species_levels[sub("_.*$", "", species_levels) == genus]
  shade <- if (length(species) == 1L) 0 else seq(-0.18, 0.18, length.out = length(species))
  species_palette[species] <- vapply(shade, function(amount) {
    if (amount < 0) colorspace::darken(genus_palette[[genus]], -amount)
    else colorspace::lighten(genus_palette[[genus]], amount)
  }, character(1))
}
write_tsv(data.frame(host_species = names(species_palette),
                     colour = unname(species_palette)),
          "host_species_colour_mapping.tsv")
diet_palette <- c("Folivore" = "#00A087", "Frugivore" = "#8491B4FF",
                  "Insectivore" = "#E64B35", "Omnivore" = "#3C5488FF",
                  "Other herbivores" = "#7E6148")
diet_shapes <- c("Folivore" = 17, "Frugivore" = 18,
                 "Insectivore" = 15, "Omnivore" = 16,
                 "Other herbivores" = 8)
write_tsv(data.frame(diet = names(diet_palette),
                     colour = unname(diet_palette),
                     shape = unname(diet_shapes[names(diet_palette)])),
          "diet_colour_shape_mapping.tsv")
if (!all(metadata$diet_group %in% names(diet_palette)))
  stop("A host diet has no established Figure 1 colour")

draw_tree <- function(distance, stem) {
  hc <- stats::hclust(distance, method = "average")
  if (!setequal(hc$labels, metadata$sample_id)) stop("Tree tips differ from sample IDs")
  phy <- ape::as.phylo(hc)
  ape::write.tree(phy, file.path(output_dir, paste0(stem, ".nwk")))
  saveRDS(list(distance = distance, hclust = hc),
          file.path(output_dir, paste0(stem, ".rds")))
  tip_data <- metadata[match(hc$labels, metadata$sample_id),
                       c("sample_id", "host_species", "host_genus", "diet_group")]
  tip_data$host_species <- factor(tip_data$host_species, levels = species_levels)
  tip_data$diet_group <- factor(tip_data$diet_group, levels = names(diet_palette))
  fruit_data <- data.frame(sample_id = tip_data$sample_id,
                           host_fill = tip_data$host_species)
  diet_fruit_data <- data.frame(sample_id = tip_data$sample_id,
                                diet_fill = tip_data$diet_group)
  write_tsv(tip_data[hc$order, ], paste0(stem, "_tip_order.tsv"))

  dmat <- as.matrix(distance)
  diag(dmat) <- Inf
  nearest_index <- max.col(-dmat, ties.method = "first")
  nearest <- data.frame(
    sample_id = rownames(dmat),
    host_species = metadata[rownames(dmat), "host_species"],
    nearest_sample_id = colnames(dmat)[nearest_index],
    nearest_host_species = metadata[colnames(dmat)[nearest_index], "host_species"],
    nearest_distance = dmat[cbind(seq_len(nrow(dmat)), nearest_index)])
  nearest$same_host_species <- nearest$host_species == nearest$nearest_host_species
  write_tsv(nearest, paste0(stem, "_nearest_samples.tsv"))
  species_clades <- data.frame(
    host_species = species_levels,
    n_samples = vapply(species_levels, function(sp)
      sum(metadata$host_species == sp), integer(1)))
  species_clades$monophyletic <- vapply(species_levels, function(sp) {
    tips <- metadata$sample_id[metadata$host_species == sp]
    if (length(tips) < 2L) return(NA)
    ape::is.monophyletic(phy, tips)
  }, logical(1))
  write_tsv(species_clades, paste0(stem, "_host_species_clades.tsv"))

  n_tips <- length(phy$tip.label)
  children <- split(phy$edge[, 2], phy$edge[, 1])
  clade_groups <- function(tip_groups) {
    branch_group <- rep(NA_character_, n_tips + phy$Nnode)
    branch_group[seq_len(n_tips)] <- tip_groups
    infer_group <- function(node) {
      if (!is.na(branch_group[node])) return(branch_group[node])
      child_groups <- vapply(children[[as.character(node)]], infer_group,
                             character(1))
      branch_group[node] <<- if (length(unique(child_groups)) == 1L)
        child_groups[1] else "Mixed"
      branch_group[node]
    }
    for (node in seq.int(n_tips + 1L, n_tips + phy$Nnode)) infer_group(node)
    branch_group
  }
  branch_diet <- clade_groups(metadata[phy$tip.label, "diet_group"])
  branch_species <- clade_groups(metadata[phy$tip.label, "host_species"])

  tree_theme <- ggplot2::theme_void(base_size = 21, base_family = "sans") +
    ggplot2::theme(
      plot.margin = ggplot2::margin(6, 36, 6, 6),
      plot.background = ggplot2::element_rect(fill = "white", colour = NA),
      panel.background = ggplot2::element_rect(fill = "white", colour = NA),
      legend.position = "right", legend.box = "vertical",
      legend.title = ggplot2::element_text(size = 21, face = "bold"),
      legend.text = ggplot2::element_text(size = 18.75),
      legend.key.width = grid::unit(0.60, "cm"),
      legend.key.height = grid::unit(0.90, "cm"),
      legend.spacing.y = grid::unit(0.12, "cm"))

  p <- ggtree::ggtree(phy, layout = "circular", size = 0.28,
                       mapping = ggplot2::aes(colour = branch_diet),
                       open.angle = 0)
  p$data$branch_diet <- branch_diet[p$data$node]
  p <- p %<+% tip_data +
    ggtree::geom_tippoint(ggplot2::aes(colour = diet_group, shape = diet_group),
                          size = 0.85, alpha = 0.90) +
    ggplot2::scale_colour_manual(values = c(diet_palette, Mixed = "#9299A2"),
      breaks = names(diet_palette), drop = FALSE,
      name = "Diet", guide = ggplot2::guide_legend(
        order = 1, nrow = 2, byrow = TRUE,
        override.aes = list(size = 6.3, alpha = 1,
                            shape = unname(diet_shapes)))) +
    ggplot2::scale_shape_manual(values = diet_shapes, drop = FALSE,
                                name = "Diet", guide = "none") +
    ggtreeExtra::geom_fruit(
      data = fruit_data,
      geom = geom_tile,
      mapping = ggplot2::aes(y = sample_id, x = "Host", fill = host_fill),
      offset = 0.025, pwidth = 0.035,
      width = 0.035 * max(hc$height),
      inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(
      values = species_palette, drop = FALSE,
      labels = function(x) gsub("_", " ", x),
      name = "Species",
      guide = ggplot2::guide_legend(order = 2, ncol = 2, byrow = TRUE,
                                    override.aes = list(alpha = 1))) +
    tree_theme

  p_species <- ggtree::ggtree(phy, layout = "circular", size = 0.28,
                              mapping = ggplot2::aes(colour = branch_species),
                              open.angle = 0)
  p_species$data$branch_species <- branch_species[p_species$data$node]
  p_species <- p_species %<+% tip_data +
    ggplot2::scale_colour_manual(
      values = c(species_palette, Mixed = "#9299A2"),
      breaks = species_levels, drop = FALSE,
      labels = function(x) gsub("_", " ", x), name = "Species",
      guide = ggplot2::guide_legend(order = 2, ncol = 2, byrow = TRUE,
                                    override.aes = list(linewidth = 1.1))) +
    ggnewscale::new_scale_colour() +
    ggtree::geom_tippoint(ggplot2::aes(shape = diet_group, colour = diet_group),
                          size = 0.95, alpha = 0.90) +
    ggplot2::scale_colour_manual(
      values = diet_palette, drop = FALSE, name = "Diet",
      guide = ggplot2::guide_legend(
        order = 1, nrow = 2, byrow = TRUE,
        override.aes = list(shape = unname(diet_shapes), size = 6.3, alpha = 1))) +
    ggplot2::scale_shape_manual(values = diet_shapes, drop = FALSE,
                                guide = "none") +
    ggtreeExtra::geom_fruit(
      data = diet_fruit_data,
      geom = geom_tile,
      mapping = ggplot2::aes(y = sample_id, x = "Diet", fill = diet_fill),
      offset = 0.025, pwidth = 0.035,
      width = 0.035 * max(hc$height),
      inherit.aes = FALSE) +
    ggplot2::scale_fill_manual(values = diet_palette, drop = FALSE,
                               guide = "none") +
    tree_theme

  save_figure <- function(plot, filename) {
    figure_stem <- file.path(output_dir, filename)
    grDevices::pdf(paste0(figure_stem, ".pdf"), width = 18, height = 12, useDingbats = FALSE)
    print(plot)
    grDevices::dev.off()
    svglite::svglite(paste0(figure_stem, ".svg"), width = 18, height = 12)
    print(plot)
    grDevices::dev.off()
    ragg::agg_png(paste0(figure_stem, ".png"), width = 18, height = 12,
                  units = "in", res = 300)
    print(plot)
    grDevices::dev.off()
  }
  save_figure(p_species, paste0(stem, "_strip_diet"))
  data.frame(tree = stem, samples = length(hc$labels),
             tips = length(phy$tip.label),
             same_species_nearest_n = sum(nearest$same_host_species),
             same_species_nearest_fraction = mean(nearest$same_host_species),
             monophyletic_species_n = sum(species_clades$monophyletic, na.rm = TRUE),
             focal_monophyletic = species_clades$monophyletic[
               species_clades$host_species == "Cephalopachus_bancanus"],
             max_merge_height = max(hc$height))
}

sgb_summary <- draw_tree(sgb_distance, "sample_SGB_Bray_Curtis")
ko_summary <- draw_tree(ko_distance, "sample_KO_Aitchison")
write_tsv(rbind(sgb_summary, ko_summary), "sample_tree_summary.tsv")
write_tsv(data.frame(
  item = c("full_depth_tpm", "full_depth_counts", "presence_rule", "sgb_by_ko", "bacterial_sgb_count", "all_sgb_count",
           "ko_count", "samples", "tpm_sum_min", "tpm_sum_max",
           "bacterial_tpm_sum_min", "bacterial_tpm_sum_max",
           "sgb_distance", "ko_distance", "clustering"),
  value = c(tpm_path, count_path, "KMA fragment count > 0; no four downstream detection thresholds",
            sample_tree_config$ko_file, length(bac_ids), length(sgb_ids),
            length(ko_ids), nrow(all_tpm), min(raw_tpm_sums), max(raw_tpm_sums),
            min(bac_sums), max(bac_sums),
            "Bray-Curtis on within-bacteria relative TPM",
            "Euclidean on CLR of log(TPM x representative-MAG binary KO + 1) (Aitchison)",
            "average linkage (UPGMA); one tip per sample")),
  "sample_tree_methods.tsv")
cat("Saved sample-level circular trees to ", normalizePath(output_dir), "\n", sep = "")

# Publish only final figure files in Figure4; all diagnostics remain in data/.
formal_dir <- file.path(project, "Figure4/Figure4suppment_sampletree")
dir.create(formal_dir, recursive = TRUE, showWarnings = FALSE)
for (stem in c("sample_SGB_Bray_Curtis_strip_diet",
               "sample_KO_Aitchison_strip_diet")) {
  for (ext in c("pdf", "svg", "png")) {
    name <- paste0(stem, ".", ext)
    stopifnot(file.copy(file.path(output_dir, name),
                        file.path(formal_dir, name), overwrite = TRUE))
  }
}
