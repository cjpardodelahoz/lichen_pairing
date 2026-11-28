#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(sf)
  library(terra)
  library(ggspatial)
  library(patchwork)
  library(scales)
})

##### LOAD PRECOMPUTED MODULE ASSIGNMENTS #####

cache_file <- "data/rdatasets/fig2_network.RData"
if (!file.exists(cache_file)) {
  stop("Missing data/rdatasets/fig2_network.RData; run table_s5.R or fig2a.R once to create it.")
}
load(cache_file)

##### READ SUPPLEMENTARY DATA #####

regional <- read_excel("data/SupplementaryData.xlsx", sheet = "Data S1", skip = 1)
sites <- read_excel("data/SupplementaryData.xlsx", sheet = "Data S2", skip = 1)

##### NORMALIZE IDENTIFIERS AND BUILD THE SPECIMEN-MODULE TABLE #####

regional_module_data <- regional %>%
  mutate(
    peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_id = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
    ),
    peltigera_module = peltigera_module_assignments$module[
      match(peltigera_id, peltigera_module_assignments$mycobiont_molecular_id)
    ],
    nostoc_module = nostoc_module_assignments$module[
      match(nostoc_id, nostoc_module_assignments$nostoc_otu)
    ],
    Site = str_remove(Site, "^ABMI ")
  ) %>%
  filter(
    str_detect(peltigera_id, "^Peltigera"),
    !is.na(peltigera_module),
    !is.na(nostoc_module),
    !str_detect(Site, "SK")
  ) %>%
  count(Site, peltigera_module, nostoc_module, name = "n_specimens")

##### PREPARE ALBERTA COORDINATES #####

# Match Data S1 site names to Data S2 coordinates and retain Alberta sites only.
site_coordinates <- sites %>%
  mutate(
    Site = str_remove_all(as.character(Site), "^ABMI "),
    Lat = suppressWarnings(as.numeric(Lat)),
    Long = suppressWarnings(as.numeric(Long))
  ) %>%
  filter(!is.na(Lat), !is.na(Long)) %>%
  distinct(Site, .keep_all = TRUE) %>%
  select(Site, Lat, Long)

# Apply the original duplicate-coordinate jitter to prevent point overlap.
set.seed(42)
is_duplicate <- duplicated(site_coordinates[, c("Lat", "Long")]) |
  duplicated(site_coordinates[, c("Lat", "Long")], fromLast = TRUE)
site_coordinates[is_duplicate, c("Lat", "Long")] <-
  site_coordinates[is_duplicate, c("Lat", "Long")] +
  matrix(runif(sum(is_duplicate) * 2, -0.1, 0.1), ncol = 2)

##### LOAD HILLSHADE AND NATURAL-REGION GIS ASSETS #####

hillshade <- terra::rast("data/gis/Hillshade.tif")
hillshade <- terra::stretch(hillshade, minq = 0.02, maxq = 0.98)
hillshade_df <- as.data.frame(hillshade, xy = TRUE, na.rm = TRUE)
colnames(hillshade_df) <- c("x", "y", "hillshade")

ab <- sf::st_read("data/gis/Natural_Regions_Subregions_of_Alberta.shp", quiet = TRUE)
ab_nr_shp <- ab %>%
  group_by(NRNAME) %>%
  summarize(geometry = sf::st_union(geometry), .groups = "drop")

# Add a custom 200-km scale bar with two 100-km segments.
scale_bar_200km <- function() {
  province <- sf::st_bbox(ab_nr_shp)
  x0 <- province$xmin + 0.07 * (province$xmax - province$xmin)
  y0 <- province$ymin + 0.05 * (province$ymax - province$ymin)
  list(
    ggplot2::annotate("rect",
             xmin = x0, xmax = x0 + 100000,
             ymin = y0, ymax = y0 + 7000,
             fill = "black", colour = "black", linewidth = 0.2),
    ggplot2::annotate("rect",
             xmin = x0 + 100000, xmax = x0 + 200000,
             ymin = y0, ymax = y0 + 7000,
             fill = "white", colour = "black", linewidth = 0.2),
    ggplot2::annotate("text",
             x = x0 + 100000, y = y0 + 13000,
             label = "200 km", hjust = 0.5, vjust = 0,
             size = 2.8, colour = "black")
  )
}

##### BUILD THE MEAN ANNUAL TEMPERATURE BASEMAP #####

mat_raster <- terra::rast("data/gis/climate_variables_2024/MAT.tif")
mat_stretched <- terra::stretch(mat_raster, minq = 0.001, maxq = 0.999)
mat_df <- as.data.frame(mat_raster, xy = TRUE, na.rm = TRUE)
mat_stretched_df <- as.data.frame(mat_stretched, xy = TRUE, na.rm = TRUE)
mat_df$stretched_mat <- mat_stretched_df[[names(mat_stretched)]]
colnames(mat_df) <- c("x", "y", "temperature", "stretched_mat")

mat_base_map <- ggplot() +
  geom_raster(data = hillshade_df,
              aes(x = x, y = y, fill = hillshade), alpha = 0.8) +
  scale_fill_gradient(low = "black", high = "white", name = "Hillshade",
                      na.value = "transparent", guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_raster(data = mat_df,
              aes(x = x, y = y, fill = stretched_mat), alpha = 0.85) +
  scale_fill_gradientn(
    colors = c("#2166AC", "#67A9CF", "#D1E5F0", "#F6E8C3",
               "#FDDBC7", "#F4A582", "#D6604D"),
    name = "Mean annual temperature (°C)",
    breaks = seq(0, 255, length.out = 5),
    labels = round(seq(min(mat_df$temperature), max(mat_df$temperature),
                       length.out = 5), 1)
  ) +
  geom_sf(data = ab_nr_shp, fill = NA, color = "black", linewidth = 0.25) +
  scale_bar_200km() +
  labs(x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text = element_text(colour = "black", size = 7),
    axis.title = element_text(colour = "black", size = 8),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6)
  )

##### BUILD THE MEAN ANNUAL PRECIPITATION BASEMAP #####

map_raster <- terra::rast("data/gis/climate_variables_2024/MAP.tif")
map_df <- as.data.frame(map_raster, xy = TRUE, na.rm = TRUE)
colnames(map_df) <- c("x", "y", "map")

map_base_map <- ggplot() +
  geom_raster(data = hillshade_df,
              aes(x = x, y = y, fill = hillshade), alpha = 0.8) +
  scale_fill_gradient(low = "black", high = "white", name = "Hillshade",
                      na.value = "transparent", guide = "none") +
  ggnewscale::new_scale_fill() +
  geom_raster(data = map_df,
              aes(x = x, y = y, fill = map), alpha = 0.85) +
  scale_fill_gradientn(
    colors = c("#8C510A", "#FFF8E9", "#80CDC1", "#35978F",
               "#01665E", "#003C30"),
    name = "Mean annual precipitation (mm)",
    limits = c(278, 1000),
    oob = scales::squish
  ) +
  geom_sf(data = ab_nr_shp, fill = NA, color = "black", linewidth = 0.25) +
  scale_bar_200km() +
  labs(x = "Longitude", y = "Latitude") +
  theme_minimal(base_size = 8) +
  theme(
    axis.text = element_text(colour = "black", size = 7),
    axis.title = element_text(colour = "black", size = 8),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6)
  )

##### SUMMARIZE WITHIN-MODULE SPECIMENS AT EACH SITE #####

module_sites <- regional_module_data %>%
  filter(peltigera_module == nostoc_module) %>%
  left_join(site_coordinates, by = "Site") %>%
  filter(!is.na(Lat), !is.na(Long)) %>%
  group_by(peltigera_module, Lat, Long) %>%
  summarise(n_specimens = sum(n_specimens), .groups = "drop") %>%
  rename(module = peltigera_module)

make_site_sf <- function(module_number) {
  module_sites[module_sites$module == module_number, ] %>%
    sf::st_as_sf(coords = c("Long", "Lat"), crs = 4326) %>%
    sf::st_transform(crs = sf::st_crs(ab_nr_shp))
}

module_map_specs <- tibble(
  module = c(1, 2, 4, 3),
  letter = c("A", "C", "D", "E"),
  title = c("Module A: mesic boreal",
            "Module C: widespread",
            "Module D: lowland, warm",
            "Module E: montane, cool"),
  base = c("map", "mat", "mat", "mat")
)

##### BUILD AND SAVE THE FOUR MODULE MAPS #####

module_panels <- purrr::pmap(module_map_specs, function(module, letter, title, base) {
  points <- make_site_sf(module)
  base_map <- if (base == "map") map_base_map else mat_base_map

  base_map +
    geom_sf(data = points, aes(size = n_specimens),
            fill = "white", color = "black", shape = 21,
            stroke = 0.35, alpha = 1) +
    scale_size_continuous(name = "Number of specimens per site",
                          limits = c(1, 32), breaks = c(1, 10, 20, 30)) +
    ggtitle(title) +
    theme(plot.title = element_text(size = 9, face = "plain", hjust = 0.5))
})

combined_plot <- patchwork::wrap_plots(module_panels, ncol = 4, guides = "collect") &
  theme(legend.position = "bottom")

outdir <- "results/fig2"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ggsave(combined_plot,
       filename = file.path(outdir, "fig2b.pdf"),
       width = 34,
       height = 11,
       units = "cm")

cat("Wrote:", file.path(outdir, "fig2b.pdf"), "\n")
