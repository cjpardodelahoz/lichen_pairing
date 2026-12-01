#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(sf)
  library(terra)
  library(ggspatial)
  library(ggplot2)
  library(dplyr)
  library(readr)
  library(ggnewscale)
})

##### DEFINE CUSTOM FUNCTIONS #####

# Function to transform coordinates to the Alberta shapefile CRS.
transform_crs <- function(lat_long_df) {
  lat_long_df %>%
    st_as_sf(coords = c("Long", "Lat"), crs = 4326) %>%
    st_transform(crs = st_crs(ab_nr_shp))
}

##### READ SUPPLEMENTARY DATA AND PRINT MAP TABLES #####

workbook <- "data/SupplementaryData.xlsx"
regional_sites <- read_excel(workbook, sheet = "Data S2", skip = 1) %>%
  transmute(
    SiteYear,
    Site,
    Year,
    Lat = suppressWarnings(as.numeric(Lat)),
    Long = suppressWarnings(as.numeric(Long)),
    Elevation = suppressWarnings(as.numeric(Elevation)),
    Natural_region = `Natural region`,
    Natural_subregion = `Natural subregion`
  ) %>%
  filter(!is.na(Site), !is.na(Lat), !is.na(Long)) %>%
  distinct(Site, .keep_all = TRUE)

local_sites <- read_excel(workbook, sheet = "Data S3", skip = 1) %>%
  transmute(
    Site,
    Locality,
    ABMI_site = `ABMI site`,
    Lat = suppressWarnings(as.numeric(Longitude)),
    Long = suppressWarnings(as.numeric(Latitude)),
    Elevation = as.numeric(Elevation),
    Natural_region = `Natural Region`
  ) %>%
  filter(!is.na(Site), !is.na(Lat), !is.na(Long)) %>%
  distinct(Site, .keep_all = TRUE)

write_csv(regional_sites, "data/tables/fig1a_regional_sampling_sites.csv")
write_csv(local_sites, "data/tables/fig1a_local_sampling_sites.csv")

##### BASE ALBERTA MAP #####

hillshade <- rast("data/gis/Hillshade.tif")
hillshade <- stretch(hillshade, minq = 0.02, maxq = 0.98)
hillshade_df <- as.data.frame(hillshade, xy = TRUE)
colnames(hillshade_df) <- c("x", "y", "hillshade")

ab <- st_read("data/gis/Natural_Regions_Subregions_of_Alberta.shp", quiet = TRUE)
ab_nr_shp <- ab %>%
  group_by(NRNAME) %>%
  summarize(geometry = st_union(geometry), .groups = "drop")

nr_colors <- c("Boreal" = "#93C192",
               "Canadian Shield" = "#A38682",
               "Foothills" = "#9C97CE",
               "Grassland" = "#E2C68D",
               "Parkland" = "#D3965F",
               "Rocky Mountain" = "#9FB4C1")

base_map <- ggplot() +
  geom_raster(data = hillshade_df, aes(x = x, y = y, fill = hillshade)) +
  scale_fill_gradient(low = "gray30", high = "white", guide = "none") +
  new_scale_fill() +
  geom_sf(data = ab_nr_shp, aes(fill = NRNAME), color = NA, linewidth = 0.1, alpha = 0.5) +
  labs(x = "Lat", y = "Lon") +
  scale_fill_manual(values = nr_colors, name = "Natural region") +
  annotation_scale(location = "bl", width_hint = 0.3) +
  annotation_north_arrow(location = "bl", which_north = "true",
                         style = north_arrow_minimal) +
  theme_minimal() +
  theme(axis.text = element_text(colour = "black"),
        legend.text = element_text(colour = "black"))

##### PLOT REGIONAL AND LOCAL SAMPLING SITES #####

set.seed(42)

all_regional_sites <- regional_sites %>%
  select(Lat, Long)

is_duplicate <- duplicated(all_regional_sites) |
  duplicated(all_regional_sites, fromLast = TRUE)

all_regional_sites[is_duplicate, ] <- all_regional_sites[is_duplicate, ] +
  matrix(runif(sum(is_duplicate) * 2, -0.1, 0.1), ncol = 2)

all_regional_sites <- transform_crs(all_regional_sites)

local_sites_sf <- transform_crs(local_sites %>% select(Lat, Long) %>% rename(Lat = Lat, Long = Long))

map_with_all_sites <- base_map +
  geom_sf(data = all_regional_sites, fill = "white", color = "black", size = 1.5,
          stroke = 0.2, shape = 21) +
  geom_sf(data = local_sites_sf, fill = "black", color = "black", size = 1.5,
          stroke = 0.2, shape = 21)

##### SAVE THE PANEL #####

outdir <- "results/fig1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(outdir, "fig1a.pdf"),
  plot = map_with_all_sites,
  width = 13,
  height = 14,
  units = "cm"
)

cat("Wrote:", file.path(outdir, "fig1a.pdf"), "\n")
cat("Wrote regional sampling table: data/tables/fig1a_regional_sampling_sites.csv\n")
cat("Wrote local sampling table: data/tables/fig1a_local_sampling_sites.csv\n")
