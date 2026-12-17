# Rebuild Figure 3 SGB Aitchison and Jaccard from all 2,978 SGBs.
# Weighted and unweighted UniFrac are carried over from the bacterial base cache.
local({
  source_paths <- vapply(sys.frames(), function(frame)
    if (exists("ofile", envir = frame, inherits = FALSE))
      as.character(get("ofile", envir = frame)) else "", character(1))
  source_paths <- source_paths[nzchar(source_paths)]
  script_file <- if (length(source_paths)) tail(source_paths, 1L) else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
  stopifnot(length(script_file) == 1L, nzchar(script_file), file.exists(script_file))
  project <- normalizePath(file.path(dirname(normalizePath(script_file)), "../.."))
  inputs <- file.path(project, "data/figure4/inputs")
  out <- file.path(project, "data/figure4/derived")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (p in c("ape", "phangorn", "vegan", "data.table", "Matrix"))
    if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package: ", p)
  read_tsv <- function(path) data.table::fread(path, check.names = FALSE)
  write_tsv <- function(x, name) data.table::fwrite(x, file.path(out, name), sep = "\t")
  cache <- readRDS(file.path(inputs, "base_figure1_plot_cache.rds"))
  tpm <- read_tsv(file.path(project, "data/meta/sample_x_sgb_tpm.tsv"))
  counts <- read_tsv(file.path(inputs, "sample_x_sgb_fragment_count.tsv"))
  tax_path <- file.path(project, "data/meta/sgb_taxonomy_gtdbtk.tsv")
  if (!file.exists(tax_path)) stop("Missing taxonomy table: ", tax_path)
  tax <- read_tsv(tax_path)
  stopifnot(identical(names(tpm), names(counts)),
    identical(tpm$sample_id, counts$sample_id),
    setequal(tpm$sample_id, cache$meta$sample_id),
    all(c("sgb_id", "domain") %in% names(tax)))
  sgb_ids <- names(tpm)[-1L]
  if (length(sgb_ids) != 2978L || nrow(tpm) != 547L ||
      !setequal(sgb_ids, tax$sgb_id))
    stop("Unexpected SGB or sample count")
  abundance <- as.matrix(tpm[, ..sgb_ids])
  presence <- (as.matrix(counts[, ..sgb_ids]) > 0) * 1L
  storage.mode(abundance) <- "double"
  rownames(abundance) <- rownames(presence) <- tpm$sample_id
  if (anyNA(abundance) || any(abundance < 0) ||
      !identical(abundance > 0, presence > 0) ||
      any(rowSums(presence) == 0)) stop("Invalid bacterial matrices")
  clr <- function(x) {
    y <- log1p(x)
    sweep(y, 1L, rowMeans(y), "-")
  }
  metrics <- c("SGB_Aitchison", "SGB_Jaccard")
  distances <- list(
    SGB_Aitchison = stats::dist(clr(abundance)),
    SGB_Jaccard = vegan::vegdist(presence, method = "jaccard", binary = TRUE)
  )
  for (metric in metrics) {
    fit <- stats::cmdscale(distances[[metric]], k = 2L, eig = TRUE, add = TRUE)
    pct <- 100 * fit$eig[1:2] / sum(fit$eig[fit$eig > 0])
    coords <- data.frame(sample_id = rownames(fit$points),
      PCoA1 = fit$points[, 1], PCoA2 = fit$points[, 2], metric = metric,
      PCoA1_percent = pct[1], PCoA2_percent = pct[2])
    cache$ord[[metric]] <- merge(coords,
      cache$meta[, c("sample_id", "host_species", "host_genus", "diet_group", "host_group")],
      by = "sample_id", sort = FALSE)
    saveRDS(distances[[metric]], file.path(out, paste0("distance_", metric, ".rds")))
    message(metric, ": sample distances and ordination complete")
  }
  write_tsv(do.call(rbind, cache$ord[metrics]), "SGB_sample_ordination_coordinates.tsv")

  balanced_hosts <- cache$micro_trees$unweighted_UniFrac$tip.label
  host_tree <- ape::keep.tip(cache$host_tree, balanced_hosts)
  eligible <- split(cache$meta$sample_id, cache$meta$host_species)
  if (length(balanced_hosts) != 23L ||
      any(lengths(eligible[balanced_hosts]) < 3L))
    stop("Balanced host species do not match previous analysis")
  profile <- function(x, ids) {
    ix <- match(ids, rownames(x))
    z <- rowsum(x[ix, , drop = FALSE],
      cache$meta$host_species[match(ids, cache$meta$sample_id)], reorder = FALSE) / 3
    z[balanced_hosts, , drop = FALSE]
  }
  set.seed(20261110)
  draws <- replicate(1000L,
    unlist(lapply(balanced_hosts, function(h)
      sample(eligible[[h]], 3L, replace = FALSE)), use.names = FALSE),
    simplify = FALSE)
  initial_ids <- draws[[1L]]
  point_abund <- profile(abundance, initial_ids)
  point_pa <- (profile(presence, initial_ids) >= 0.5) * 1L
  host_distances <- list(
    SGB_Aitchison = stats::dist(clr(point_abund)),
    SGB_Jaccard = vegan::vegdist(point_pa, method = "jaccard", binary = TRUE)
  )
  repeated_trees <- list()
  for (metric in metrics) {
    trees <- lapply(seq_along(draws), function(i) {
      x <- if (metric == "SGB_Aitchison")
        stats::dist(clr(profile(abundance, draws[[i]])))
      else
        vegan::vegdist((profile(presence, draws[[i]]) >= 0.5) * 1L,
          method = "jaccard", binary = TRUE)
      ape::as.phylo(stats::hclust(x, method = "average"))
    })
    class(trees) <- "multiPhylo"
    repeated_trees[[metric]] <- trees
    tr <- ape::consensus(trees, p = 0.5, rooted = TRUE)
    tr$node.label <- as.character(round(100 * ape::prop.clades(tr, trees,
      rooted = TRUE) / length(trees)))
    cache$micro_trees[[metric]] <- tr
    ape::write.tree(tr, file.path(out, paste0("microbiome_host_tree_", metric, ".nwk")))
    nodes <- length(tr$tip.label) + seq_len(tr$Nnode)
    write_tsv(data.frame(node = nodes, support_percent = tr$node.label),
      paste0("branch_support_", metric, ".tsv"))
    saveRDS(host_distances[[metric]],
      file.path(out, paste0("host_distance_", metric, ".rds")))
    message(metric, ": 1,000 balanced trees and consensus complete")
  }
  saveRDS(repeated_trees, file.path(out, "SGB_all_resampled_trees.rds"))
  rf_new <- do.call(rbind, lapply(metrics, function(metric) {
    values <- vapply(repeated_trees[[metric]], function(tr)
      suppressMessages(as.numeric(phangorn::RF.dist(
        ape::unroot(host_tree), ape::unroot(tr),
        normalize = TRUE, rooted = FALSE))), numeric(1))
    data.frame(metric = metric, replicate = seq_along(values), RF = values)
  }))
  write_tsv(rf_new, "SGB_RF_all_resamples.tsv")
  rf_summary <- do.call(rbind, lapply(split(rf_new, rf_new$metric), function(z)
    data.frame(metric = z$metric[1], RF = median(z$RF),
      RF_low = unname(quantile(z$RF, 0.025)),
      RF_high = unname(quantile(z$RF, 0.975)),
      resamples = nrow(z), balanced_n = 3L)))
  rf_summary$RF_consensus <- vapply(rf_summary$metric, function(metric)
    suppressMessages(as.numeric(phangorn::RF.dist(ape::unroot(host_tree),
      ape::unroot(cache$micro_trees[[metric]]), normalize = TRUE,
      rooted = FALSE))), numeric(1))
  set.seed(222)
  null_new <- do.call(rbind, lapply(metrics, function(metric) {
    micro <- ape::unroot(cache$micro_trees[[metric]])
    host <- ape::unroot(host_tree)
    values <- replicate(100000L, {
      host$tip.label <- sample(balanced_hosts)
      suppressMessages(as.numeric(phangorn::RF.dist(host, micro,
        normalize = TRUE, rooted = FALSE)))
    })
    data.frame(metric = metric, replicate = seq_along(values), RF = values)
  }))
  write_tsv(null_new, "SGB_RF_random_null.tsv")
  rf_summary$null_replicates <- 100000L
  rf_summary$p_consensus_random <- vapply(seq_len(nrow(rf_summary)), function(i) {
    values <- null_new$RF[null_new$metric == rf_summary$metric[i]]
    (1 + sum(values <= rf_summary$RF_consensus[i])) / (length(values) + 1)
  }, numeric(1))
  keep <- c("weighted_UniFrac", "unweighted_UniFrac", metrics,
            "KO_abundance_Aitchison", "KO_presence_Jaccard")
  cache$ord <- cache$ord[keep]
  cache$micro_trees <- cache$micro_trees[keep]
  cache$rf <- rbind(cache$rf[cache$rf$metric %in% keep,
    setdiff(names(cache$rf), "q_consensus_BH")], rf_summary)
  cache$rf <- cache$rf[match(keep, cache$rf$metric), ]
  cache$rf$q_consensus_BH <- p.adjust(cache$rf$p_consensus_random, "BH")
  cache$rf_repeats <- rbind(cache$rf_repeats[cache$rf_repeats$metric %in% keep, ], rf_new)
  write_tsv(cache$rf, "host_tree_comparison_six_distances.tsv")
  write_tsv(cache$rf_repeats, "RF_six_distances_resamples.tsv")
  write_tsv(data.frame(metric = metrics, n_samples = 547L,
    n_SGBs = length(sgb_ids),
    SGB_rule = "KMA fragment count > 0",
    Aitchison_transform = "log(TPM + 1), within-sample centering, Euclidean",
    Jaccard_input = "binary SGB presence, including bacteria and archaea",
    host_profile_presence_rule = "present in at least 2 of 3 sampled individuals",
    host_resamples = 1000L, host_label_permutations = 100000L),
    "SGB_distance_methods.tsv")
  cache$figure_config$output <- out
  cache$figure_config$alpha_panel_dir <- file.path(out, "alpha_panels")
  saveRDS(cache, file.path(out, "figure_plot_cache.rds"))
  message("Six-metric cache (2,978-SGB Aitchison/Jaccard) and statistical tables complete: ", out)
})
