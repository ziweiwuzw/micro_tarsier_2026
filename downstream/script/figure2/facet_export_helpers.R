require_facet_panel_alignment <- function(plot, prefix, width_in, height_in,
                                          tolerance_pt = 1.5) {
  grob <- ggplotGrob(plot)
  panel_rows <- grob$layout[grepl("^panel(?:-[0-9]+)+$", grob$layout$name,
                                  perl = TRUE), , drop = FALSE]
  panel_rows <- panel_rows[order(panel_rows$t, panel_rows$l), , drop = FALSE]
  if (nrow(panel_rows) < 2L) return(invisible(NULL))

  probe <- tempfile(fileext = ".pdf")
  grDevices::pdf(probe, width = width_in, height = height_in, useDingbats = FALSE)
  device_open <- TRUE
  on.exit({
    if (device_open) grDevices::dev.off()
    unlink(probe)
  }, add = TRUE)
  grid::grid.newpage(); grid::grid.draw(grob); grid::grid.force()
  resolve_units <- function(units, total_pt, axis = c("width", "height")) {
    axis <- match.arg(axis)
    types <- vapply(seq_along(units), function(i) grid::unitType(units[i]), character(1))
    absolute <- if (axis == "width") {
      grid::convertWidth(units, "pt", valueOnly = TRUE)
    } else {
      grid::convertHeight(units, "pt", valueOnly = TRUE)
    }
    null <- types == "null"
    if (any(null)) {
      weights <- vapply(which(null), function(i) as.numeric(units[i]), numeric(1))
      remaining <- total_pt - sum(absolute[!null])
      if (!is.finite(remaining) || remaining <= 0 || sum(weights) <= 0)
        stop("Could not resolve facet null units")
      absolute[null] <- remaining * weights / sum(weights)
    }
    absolute
  }
  total_width_pt <- grid::convertWidth(grid::unit(width_in, "in"), "pt", valueOnly = TRUE)
  total_height_pt <- grid::convertHeight(grid::unit(height_in, "in"), "pt", valueOnly = TRUE)
  widths_pt <- resolve_units(grob$widths, total_width_pt, "width")
  heights_pt <- resolve_units(grob$heights, total_height_pt, "height")
  x_edges <- c(0, cumsum(widths_pt))
  top_edges <- c(0, cumsum(heights_pt))
  total_height_pt <- sum(heights_pt)
  panel_ids <- sprintf("facet-%02d", seq_len(nrow(panel_rows)))
  panels <- lapply(seq_len(nrow(panel_rows)), function(i) {
    row <- panel_rows[i, ]
    list(id = panel_ids[[i]],
         bbox_pt = unname(c(x_edges[row$l],
                            total_height_pt - top_edges[row$b + 1L],
                            x_edges[row$r + 1L],
                            total_height_pt - top_edges[row$t])),
         grid_id = "facet-grid-1",
         row_start = as.integer(match(row$t, sort(unique(panel_rows$t))) - 1L),
         row_stop = as.integer(match(row$t, sort(unique(panel_rows$t)))),
         col_start = as.integer(match(row$l, sort(unique(panel_rows$l))) - 1L),
         col_stop = as.integer(match(row$l, sort(unique(panel_rows$l)))) )
  })
  row_groups <- lapply(sort(unique(panel_rows$t)), function(x) panel_ids[panel_rows$t == x])
  column_groups <- lapply(sort(unique(panel_rows$l)), function(x) panel_ids[panel_rows$l == x])
  row_groups <- row_groups[lengths(row_groups) >= 2L]
  column_groups <- column_groups[lengths(column_groups) >= 2L]
  manifest <- list(schema_version = 1L, backend = "r-ggplot2-facet",
                   figure = list(width_pt = sum(widths_pt),
                                 height_pt = sum(heights_pt)),
                   panels = panels, row_groups = row_groups,
                   column_groups = column_groups,
                   exemptions = list(list(
                     panels = panel_ids,
                     checks = "horizontal-gutter",
                     reason = paste(
                       "Free-y facets retain their independent y-axis tick labels;",
                       "text-width differences change only inter-panel gutters,",
                       "while panel widths, heights and shared edges remain audited."
                     )
                   )))
  manifest_file <- paste0(prefix, ".alignment-layout.json")
  report_file <- paste0(prefix, ".alignment.json")
  overlay_file <- paste0(prefix, ".alignment.svg")
  jsonlite::write_json(manifest, manifest_file, auto_unbox = TRUE,
                       pretty = TRUE, digits = NA)
  grDevices::dev.off(); device_open <- FALSE; unlink(probe)
  audit_script <- getOption("figure1_cd_audit_script")
  if (is.null(audit_script) || !file.exists(audit_script))
    stop("Set figure1_cd_audit_script to the local audit_panel_alignment.py")
  output <- system2(Sys.which("python3"),
                    args = c(shQuote(audit_script), shQuote(manifest_file),
                             "--json-out", shQuote(report_file),
                             "--overlay-svg", shQuote(overlay_file),
                             "--tolerance-pt", tolerance_pt,
                             "--gutter-tolerance-pt", tolerance_pt,
                             "--strict"), stdout = TRUE, stderr = TRUE)
  status <- attr(output, "status"); if (is.null(status)) status <- 0L
  if (length(output)) message(paste(output, collapse = "\n"))
  if (status != 0L) stop("Facet alignment audit failed for ", prefix)
  invisible(jsonlite::read_json(report_file, simplifyVector = TRUE))
}

open_vector_pdf_device <- function(path, width, height) {
  grDevices::pdf(path, width = width, height = height,
                 family = "Helvetica", useDingbats = FALSE,
                 version = "1.4")
  invisible("grDevices::pdf")
}
