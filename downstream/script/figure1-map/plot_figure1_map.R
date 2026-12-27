#!/usr/bin/env Rscript

# Reproducible, single-panel Figure1-Map.
# From the project root: Rscript script/figure1-map/plot_figure1_map.R
# Pie sectors count distinct host species per country, split by host diet.
# All 547 S1 records contribute to this catalog overview, including Non-include records.
# Species and country are taken directly from S1, not the host reference-genome label.

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(sf)
  library(countrycode)
  library(scatterpie)
  library(svglite)
  library(ragg)
})

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
root_candidates <- c(file.path(script_dir, "..", ".."), script_dir,
                     getwd(), file.path(getwd(), "..", ".."))
root_candidates <- unique(normalizePath(root_candidates, mustWork = FALSE))
is_project_root <- vapply(root_candidates, function(p) {
  file.exists(file.path(p, "data", "figure1-map", "derived",
                        "figure1_S1_sample_metadata.tsv"))
}, logical(1))
if (!any(is_project_root)) stop("Run from the project root or use Rscript with the script path")
project_root <- root_candidates[which(is_project_root)[1]]
input_dir <- file.path(project_root, "data", "figure1-map", "inputs")
derived_dir <- file.path(project_root, "data", "figure1-map", "derived")
out_dir <- file.path(project_root, "Figure1-Map")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

layout <- list(width_mm = 150, height_mm = 75.4,
               top_number_y = 90, top_label_y = 81.2,
               focal_detail_y = -17.5, map_xlim = c(-180, 180),
               map_ylim = c(-74, 97))
text_scale <- layout$width_mm / 183
world_file <- file.path(input_dir, "world_countries_medium.gpkg")
raw <- read_tsv(file.path(derived_dir, "figure1_S1_sample_metadata.tsv"), show_col_types=FALSE)
summary_totals <- read_tsv(file.path(derived_dir, "figure1_summary_totals.tsv"), show_col_types=FALSE)
stopifnot(nrow(raw)==547L, n_distinct(raw$species_merged)==35L)
raw <- raw %>% mutate(diet_display = recode(diet,
  "Other herbivores (Frug/Fol or Frug/Gum)" = "Other herbivores"))
diet_levels <- c("Insectivore", "Omnivores", "Folivores", "Frugivores", "Other herbivores")
diet_key <- c("Insectivore", "Omnivore", "Folivore", "Frugivore", "Other_herbivores")
diet_palette <- c(
  Insectivore = "#E64B35",
  Omnivore = "#3C5488",
  Folivore = "#00A087",
  Frugivore = "#8494B3",
  Other_herbivores = "#7B6246"
)

country_diet <- raw %>%
  distinct(country, species_merged, diet_display) %>%
  count(country, diet_display, name = "species_n") %>%
  mutate(diet_key = gsub(" ", "_", diet_display)) %>%
  select(country, diet_key, species_n) %>%
  pivot_wider(names_from = diet_key, values_from = species_n, values_fill = 0)
for (nm in diet_key) if (!nm %in% names(country_diet)) country_diet[[nm]] <- 0L

country_summary <- raw %>% group_by(country, continent) %>%
  summarise(species_n = n_distinct(species_merged),
            sample_n = n(),
            S1_clean_Gb = sum(S1_clean_Gb), .groups = "drop") %>%
  mutate(iso3 = countrycode(country, "country.name", "iso3c",
    custom_match = c("Côte d'Ivoire" = "CIV", "Republic of the Congo" = "COG",
                     "Democratic Republic of the Congo" = "COD",
                     "Central African Republic" = "CAF")))
stopifnot(nrow(country_summary) == 16, abs(sum(country_summary$sample_n) - 547) < 1e-8,
          all(!is.na(country_summary$iso3)))

world <- sf::st_read(world_file, quiet = TRUE) %>% select(adm0_a3)
world_draw <- world
country_sf <- world %>% inner_join(country_summary, by = c("adm0_a3" = "iso3"))
stopifnot(nrow(country_sf) == 16)
country_points_sf <- suppressWarnings(st_point_on_surface(country_sf))
xy <- st_coordinates(country_points_sf)
country_points <- country_points_sf %>% st_drop_geometry() %>%
  mutate(x = xy[, 1], y = xy[, 2]) %>%
  left_join(country_diet, by = "country") %>%
  mutate(pie_n = rowSums(across(all_of(diet_key))),
         pie_radius = 1.7 * sqrt(pie_n))
stopifnot(all(country_points$pie_n == country_points$species_n))
write_tsv(country_points %>% select(country, continent, species_n, sample_n,
                                    S1_clean_Gb, x, y, pie_radius, all_of(diet_key)),
          file.path(derived_dir, "figure1_country_source_data.tsv"))

# Country labels use fixed positions so every export retains the same layout.
country_labels <- tibble::tribble(
  ~country, ~tx, ~ty, ~align,
  "Costa Rica", -82, 14, 0,
  "Germany", -9, 56, 1,
  "Austria", 29, 47, 0,
  "Côte d'Ivoire", -14, 13, 1,
  "Central African Republic", 12, 25, 0,
  "Gabon", -2, -3, 1,
  "Democratic Republic of the Congo", 6, -21, 1,
  "Uganda", 41, 5, 0,
  "Kenya", 47, -3, 0,
  "Tanzania", 52, -11, 0,
  "Madagascar", 56, -23, 0,
  "South Africa", 20, -37, 0.5,
  "China", 93, 31, 1,
  "Vietnam", 112, 19, 0,
  "Japan", 148, 46, 0,
  "Indonesia", 107, 5, 0
) %>% left_join(country_points %>% select(country, x, y), by = "country")
stopifnot(nrow(country_labels) == 16, all(!is.na(country_labels$x)))
leader_countries <- c(
  "Germany", "Austria", "Côte d'Ivoire", "Central African Republic",
  "Gabon", "Democratic Republic of the Congo",
  "Uganda", "Kenya", "Tanzania", "Madagascar", "South Africa")
leader_labels <- country_labels %>% filter(country %in% leader_countries)

top <- tibble::tibble(
  x = c(-136, -43, 52, 142),
  number = format(summary_totals$value, big.mark = ",", trim = TRUE,
                  scientific = FALSE),
  label = summary_totals$metric
)
circle_legend <- tibble::tibble(
  x = c(-118, -105, -89, -68),
  n = c(1L, 2L, 5L, 9L),
  r = 1.7 * sqrt(n)
)
diet_legend <- tibble::tibble(
  x = c(11, 41, 71, 97, 126),
  label = diet_levels,
  key = diet_key
)
focal_label_x <- 127.5
focal_line_end_x <- focal_label_x - 1
size_legend_title_x <- -173

fig <- ggplot() +
  geom_sf(data = world_draw, fill = "#F7F7F5", colour = "#D6D6D2", linewidth = 0.16) +
  scatterpie::geom_scatterpie(data = country_points,
    aes(x = x, y = y, r = pie_radius), cols = diet_key,
    colour = "#454541", linewidth = 0.22, alpha = 1) +
  scale_fill_manual(values = diet_palette, guide = "none") +
  geom_segment(data = leader_labels,
    aes(x = x, y = y, xend = tx, yend = ty),
    colour = "#82827D", linewidth = 0.18) +
  geom_text(data = country_labels,
    aes(x = tx, y = ty, label = country, hjust = align),
    family = "Helvetica", size = 2.78 * text_scale, colour = "#222222") +
  # Rightward focal leader, with horizontal text on its right.
  annotate("segment", x = 114.8, y = -1.0, xend = focal_line_end_x, yend = -10.0,
           colour = "#E64B35", linewidth = 0.34) +
  annotate("segment", x = focal_line_end_x, y = -10.0,
           xend = focal_label_x - 0.3, yend = -10.0,
           colour = "#E64B35", linewidth = 0.34) +
  annotate("text", x = focal_label_x, y = -9.5, label = "Western tarsier",
           hjust = 0, vjust = 0, family = "Helvetica", fontface = "bold",
           size = 2.6 * text_scale, colour = "#E64B35") +
  annotate("text", x = focal_label_x, y = layout$focal_detail_y, label = "Bangka Island (n = 4)",
           hjust = 0, vjust = 0, family = "Helvetica",
           size = 2.2 * text_scale, colour = "#252525") +
  geom_text(data = top, aes(x = x, y = layout$top_number_y, label = number),
            family = "Helvetica", fontface = "bold", size = 3.4 * text_scale, colour = "#222222") +
  geom_text(data = top, aes(x = x, y = layout$top_label_y, label = label),
            family = "Helvetica", size = 2.45 * text_scale, colour = "#252525") +
  annotate("text", x = size_legend_title_x, y = -67, label = "Species per country",
           hjust = 0, family = "Helvetica", size = 2.2 * text_scale, colour = "#333333") +
  ggforce::geom_circle(data = circle_legend, aes(x0 = x, y0 = -67, r = r),
             fill = "white", colour = "#666666", linewidth = 0.18, inherit.aes = FALSE) +
  geom_text(data = circle_legend, aes(x = x + r + 1.8, y = -67, label = n),
            hjust = 0, family = "Helvetica", size = 2.2 * text_scale, colour = "#333333") +
  geom_rect(data = diet_legend,
            aes(xmin = x, xmax = x + 3.0, ymin = -68.5, ymax = -65.5, fill = key),
            inherit.aes = FALSE, colour = NA) +
  geom_text(data = diet_legend, aes(x = x + 4.5, y = -67, label = label),
            hjust = 0, family = "Helvetica", size = 2.2 * text_scale, colour = "#282828") +
  coord_sf(xlim = layout$map_xlim, ylim = layout$map_ylim,
           default_crs = st_crs(4326), datum = NA, expand = FALSE,
           clip = "on") +
  theme_void(base_family = "Helvetica") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(0, 0, 0, 0))

base <- file.path(out_dir, "Figure1-Map")
width_mm <- layout$width_mm
height_mm <- layout$height_mm
svglite::svglite(paste0(base, ".svg"), width = width_mm / 25.4, height = height_mm / 25.4)
print(fig); dev.off()
grDevices::pdf(paste0(base, ".pdf"), width = width_mm / 25.4,
               height = height_mm / 25.4, family = "Helvetica", useDingbats = FALSE)
print(fig); dev.off()
ragg::agg_png(paste0(base, ".png"), width = width_mm, height = height_mm,
              units = "mm", res = 600, background = "white")
print(fig); dev.off()
cat("Saved:", base, "\n")

writeLines(capture.output(sessionInfo()), file.path(derived_dir, "R_session_info.txt"))
