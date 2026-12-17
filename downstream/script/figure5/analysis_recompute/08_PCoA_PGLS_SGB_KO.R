# Distance-based species-level diet models for full-depth SGB and KO matrices.
# Run from downstream/: Rscript script/figure5/analysis_recompute/08_PCoA_PGLS_SGB_KO.R
# Optional: options(pcoa.project_root = "...", pcoa.output_dir = "...")
suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(vegan)
})

project <- getOption("pcoa.project_root",
  ".")
out <- getOption("pcoa.output_dir",
  file.path(project, "data/statiscal/PCoA_PGLS_SGB_KO"))
dir.create(out, recursive = TRUE, showWarnings = FALSE)
meta <- fread(file.path(project, "data/meta/analysis_metadata.tsv"))
species_ref <- fread(file.path(project, "data/figure5/derived/species_diet_and_sample_counts.csv"))
tree <- read.tree(file.path(project, "data/meta/Primates_32_species_pruned.nwk"))
tree$tip.label[tree$tip.label == "Rhinopithecus_roxellana"] <- "Rhinopithecus_roxellanae"
stopifnot(nrow(species_ref) == 32L, setequal(species_ref$host_species, tree$tip.label))

species_ref[, diet3 := fcase(diet_group == "Western tarsier", "Western tarsier",
                             diet_group == "Omnivores", "Omnivores",
                             default = "Herbivores")]
species_ref[, diet2 := fifelse(diet_group %in% c("Western tarsier", "Omnivores"),
                               "Animal-inclusive", "Plant-dominated")]
schemes <- c(five = "diet_group")
datasets <- c(all_32_species = NA_character_,
              without_tarsier_31_species = "Cephalopachus_bancanus")

read_matrix <- function(kind) {
  path <- if (kind == "SGB") file.path(project, "data/meta/sample_x_sgb_tpm.tsv") else
    file.path(project, "data/figure5/inputs/sample_x_KO_potential.tsv.gz")
  tbl <- fread(path)
  stopifnot(nrow(tbl) == 547L,
            ncol(tbl) == if (kind == "SGB") 2979L else 7593L,
            uniqueN(tbl$sample_id) == 547L,
            setequal(tbl$sample_id, meta$sample_id))
  m <- as.matrix(tbl[, -"sample_id"])
  storage.mode(m) <- "double"
  stopifnot(all(is.finite(m)), all(m >= 0), all(rowSums(m) > 0))
  md <- meta[match(tbl$sample_id, meta$sample_id)]
  stopifnot(identical(as.character(tbl$sample_id), as.character(md$sample_id)))
  list(m = m, species = md$host_species, sample_id = as.character(tbl$sample_id))
}

# Aitchison: established project definition, CLR of ln(TPM + 1) per sample.
# Species mean CLR uses each host species once and preserves its sample mean.
species_aitchison <- function(m, sp, ids) {
  z <- log1p(m)
  z <- z - rowMeans(z)
  t(vapply(ids, function(id) colMeans(z[sp == id, , drop = FALSE]),
           numeric(ncol(m))))
}

# Presence/absence Jaccard is calculated at sample level. Each between-species
# distance is the mean of all cross-species sample pairs. This avoids the
# sample-count bias of marking an SGB/KO present if *any* sample carried it.
species_jaccard <- function(m, sp, ids) {
  d <- as.matrix(vegdist(m > 0, method = "jaccard", binary = TRUE))
  h <- matrix(0, length(ids), nrow(m), dimnames = list(ids, NULL))
  for (i in seq_along(ids)) h[i, sp == ids[i]] <- 1 / sum(sp == ids[i])
  ans <- h %*% d %*% t(h)
  ans <- (ans + t(ans)) / 2
  diag(ans) <- 0
  ans
}

ordination <- function(d) {
  fit <- wcmdscale(as.dist(d), eig = TRUE, k = nrow(d) - 1L,
                   add = "cailliez")
  ev <- fit$eig
  positive <- ev > max(ev) * 1e-10
  stopifnot(sum(positive) >= 5L, all(is.finite(fit$points)))
  coords <- fit$points[, 1:5, drop = FALSE]
  rownames(coords) <- rownames(d)
  list(coords = coords, variance = ev[1:5] / sum(ev[positive]),
       cailliez_constant = if (is.null(fit$ac)) 0 else fit$ac,
       negative_eigenvalues_before_correction = sum(fit$eig < -1e-8))
}

fit_pgls <- function(Y, diet, cov, iter = 9999L) {
  diet <- factor(diet)
  n <- nrow(Y)
  X0 <- matrix(1, nrow = n, ncol = 1L)
  X1 <- model.matrix(~ diet)
  L <- t(chol(cov))
  z <- forwardsolve(L, Y)
  X0 <- forwardsolve(L, X0)
  X1 <- forwardsolve(L, X1)
  q0 <- qr.Q(qr(X0))
  q1 <- qr.Q(qr(X1))
  fitted_null <- q0 %*% crossprod(q0, z)
  residual_null <- z - fitted_null
  residual_full <- z - q1 %*% crossprod(q1, z)
  ss0 <- sum(residual_null^2)
  ss1 <- sum(residual_full^2)
  df_effect <- ncol(X1) - ncol(X0)
  df_residual <- n - ncol(X1)
  stopifnot(ss0 > ss1, ss1 > 0, df_residual > 0)
  f_observed <- ((ss0 - ss1) / df_effect) / (ss1 / df_residual)
  set.seed(20261212L)
  f_random <- replicate(iter, {
    z_star <- fitted_null + residual_null[sample.int(n), , drop = FALSE]
    r0 <- z_star - q0 %*% crossprod(q0, z_star)
    r1 <- z_star - q1 %*% crossprod(q1, z_star)
    s0 <- sum(r0^2)
    s1 <- sum(r1^2)
    ((s0 - s1) / df_effect) / (s1 / df_residual)
  })
  c(R2 = (ss0 - ss1) / ss0, F = f_observed,
    P = (1 + sum(f_random >= f_observed - 1e-12)) / (iter + 1L))
}

rows <- list(); single_axis_rows <- list(); axes_rows <- list(); dist_rows <- list()
for (kind in c("SGB", "KO")) {
  cat("Reading", kind, "matrix\n")
  x <- read_matrix(kind)
  ids <- tree$tip.label
  d_jac <- species_jaccard(x$m, x$species, ids)
  z_clr <- species_aitchison(x$m, x$species, ids)
  rownames(z_clr) <- ids
  d_ait <- as.matrix(dist(z_clr))
  rownames(d_ait) <- colnames(d_ait) <- ids
  for (metric in c("Jaccard", "Aitchison")) {
    d_full <- if (metric == "Jaccard") d_jac else d_ait
    for (dataset in names(datasets)) {
      excluded <- datasets[[dataset]]
      subtree <- if (is.na(excluded)) tree else drop.tip(tree, excluded)
      tips <- subtree$tip.label
      d <- d_full[tips, tips, drop = FALSE]
      ord <- ordination(d)
      diet_tbl <- species_ref[match(tips, host_species)]
      stopifnot(identical(diet_tbl$host_species, tips))
      coords <- ord$coords
      colnames(coords) <- paste0("PCo", 1:5)
      axes_rows[[length(axes_rows) + 1L]] <- data.table(
        matrix = kind, distance = metric, dataset = dataset,
        host_species = tips, diet_group = diet_tbl$diet_group, coords)
      dist_rows[[length(dist_rows) + 1L]] <- data.table(
        matrix = kind, distance = metric, dataset = dataset,
        n_species = length(tips), axis = 1:5,
        explained_fraction = ord$variance,
        cailliez_constant = ord$cailliez_constant)
      cov <- vcv.phylo(subtree, corr = FALSE)[tips, tips]
      for (scheme in names(schemes)) {
        diet <- diet_tbl[[schemes[[scheme]]]]
        for (axis_set in "PCo1") {
          Y <- coords[, if (axis_set == "PCo1") 1L else 1:5,
                      drop = FALSE]
          stats <- fit_pgls(Y, diet, cov)
          rows[[length(rows) + 1L]] <- data.table(
            matrix = kind, distance = metric, dataset = dataset,
            n_species = length(tips), diet_scheme = scheme,
            n_diet_groups = uniqueN(diet), axis_set = axis_set,
            n_axes = ncol(Y), explained_fraction = sum(ord$variance[1:ncol(Y)]),
            R2 = stats[["R2"]], F = stats[["F"]],
            permutation_P = stats[["P"]], permutations = 9999L,
            covariance = "Brownian", method = "PGLS with residual permutations")
          if (axis_set == "PCo1") {
            single_axis_rows[[length(single_axis_rows) + 1L]] <- data.table(
              matrix = kind, distance = metric, dataset = dataset,
              diet_scheme = scheme, axis = 1L,
              explained_fraction = ord$variance[1L],
              R2 = stats[["R2"]], F = stats[["F"]],
              permutation_P = stats[["P"]])
          }
          cat(kind, metric, dataset, scheme, axis_set,
              sprintf("R2=%.4f P=%.4f\n", stats[["R2"]], stats[["P"]]))
        }

      }
    }
  }
}
result <- rbindlist(rows)
stopifnot(nrow(result) == 8L)
fwrite(result, file.path(out, "SGB_KO_Jaccard_Aitchison_PCoA_PGLS_results.csv"))
single_axis <- rbindlist(single_axis_rows)
stopifnot(nrow(single_axis) == 8L)
fwrite(single_axis, file.path(out, "individual_PCoA_axes_PGLS_results.csv"))
fwrite(rbindlist(axes_rows), file.path(out, "species_PCoA_scores.csv"))
fwrite(rbindlist(dist_rows), file.path(out, "PCoA_axis_variance.csv"))
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
cat("Saved to", out, "\n")
