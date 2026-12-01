#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(phyloseq)
  library(sf)
  library(terra)
  library(mgcv)
  library(patchwork)
})

set.seed(42)

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
phyloseq_file <- "data/rdatasets/phyloseq_objects_scrub.RData"
mat_file <- "data/gis/climate_variables_2024/MAT.tif"
map_file <- "data/gis/climate_variables_2024/MAP.tif"
output_pdf <- "results/fig4/fig4a-b.pdf"
output_regional_table <- "results/tables/fig4a_regional_expected_vs_observed.csv"
output_local_table <- "results/tables/fig4b_local_expected_vs_observed.csv"
simulation_cache <- "data/rdatasets/fig4a-b_simulation_results.RDS"

if (!file.exists(regional_file)) stop("Missing data/SupplementaryData.xlsx")
if (!file.exists(phyloseq_file)) stop("Missing data/rdatasets/phyloseq_objects_scrub.RData")
if (!file.exists(mat_file) || !file.exists(map_file)) stop("Missing MAT/MAP rasters")

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(output_regional_table), recursive = TRUE, showWarnings = FALSE)

##### READ AND NORMALIZE WORKBOOK SPECIMEN DATA #####

# Regional symbiotic occurrences come from Data S1.
regional <- read_excel(regional_file, sheet = "Data S1", skip = 1) %>%
  mutate(
    dna_id = as.character(`DNA ID`),
    peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_otu = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      `Nostoc OTU` %in% c("XXV", "XXVII") ~ "sppcomplex31a",
      TRUE ~ str_remove_all(replace_na(as.character(`Nostoc OTU`), ""), "[ .]")
    ),
    site_number = gsub(" ", "", sub("^ABMI", "", as.character(Site))),
    site_year = paste0("ABMI_", site_number, "_", as.character(Year))
  ) %>%
  filter(nostoc_otu != "", nostoc_otu != "NA", !str_detect(site_year, "SK"))

# Regional GAM predictors use Data S2 only. The legacy site supplement is not joined.
primary_sites <- read_excel(regional_file, sheet = "Data S2", skip = 1) %>%
  transmute(
    site_year = as.character(SiteYear),
    MAT = suppressWarnings(as.numeric(`Mean annual temperature`)),
    MAP = suppressWarnings(as.numeric(`Mean annual precipitation`)),
    Elevation = suppressWarnings(as.numeric(Elevation))
  ) %>%
  filter(!str_detect(site_year, "SK")) %>%
  drop_na(MAT, MAP, Elevation) %>%
  distinct(site_year, .keep_all = TRUE)

# Local thallus records come from Data S3 and local OTU nomenclature is standardized.
local_thalli <- read_excel(regional_file, sheet = "Data S3", skip = 1) %>%
  mutate(
    site = as.character(Site),
    plot = as.character(Plot),
    quadrant = as.character(Quadrant),
    dna_code = as.character(`DNA code`),
    nostoc_otu = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      `Nostoc OTU` %in% c("XXV", "XXVII") ~ "sppcomplex31a",
      TRUE ~ str_remove_all(replace_na(as.character(`Nostoc OTU`), ""), "[ .]")
    ),
    asv_16s_first = as.character(`ASV 16S`) 
  ) %>%
  filter(site %in% paste0("s", 1:15), nostoc_otu != "", nostoc_otu != "NA")

# Data S4 preserves the local sampling metadata used by the source-data assembly.
local_sampling <- read_excel(regional_file, sheet = "Data S4", skip = 1) %>%
  mutate(
    site = as.character(Site),
    plot = as.character(Plot),
    quadrant = as.character(Quadrant),
    corner = as.character(Corner),
    sample_type = as.character(`Sample type`),
    dna_code = as.character(`DNA code`)
  )

##### LOAD SCRUBBED PHYLOSEQ OBJECTS #####

load(phyloseq_file)
physeq_binary_site <- physeq_scrub_binary_site
physeq_binary_quadrant <- physeq_scrub_binary_quadrant_type
physeq_binary_individual <- physeq_scrub_binary

##### MAP FILTERED ASVS TO WORKBOOK OTUS #####

lichenized_asv_table <- local_thalli %>%
  filter(!is.na(asv_16s_first), !is.na(nostoc_otu)) %>%
  mutate(nostoc_otu = case_when(
    asv_16s_first == "asv35" ~ "XXXIII",
    TRUE ~ nostoc_otu
  )) %>%
  count(asv_16s_first, nostoc_otu, sort = TRUE) %>%
  group_by(asv_16s_first) %>%
  slice_max(n, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(asv_16s_first, nostoc_otu)

lichenized_asvs <- unique(lichenized_asv_table$asv_16s_first)
lichenized_asvs <- lichenized_asvs[!is.na(lichenized_asvs)]
lichenized_asvs <- lichenized_asvs[!lichenized_asvs %in% c("contamination", "asv17464")]
filtered_asvs <- intersect(lichenized_asvs, taxa_names(physeq_binary_site))

asv_otu_key <- lichenized_asv_table %>%
  filter(asv_16s_first %in% filtered_asvs)
otus_from_filtered_asvs <- sort(unique(asv_otu_key$nostoc_otu))

if (length(filtered_asvs) == 0) stop("No lichenized ASVs remained after filtering")

##### EXTRACT LOCAL CLIMATE VALUES FROM RASTERS #####

# Data S3 uses longitude and latitude in swapped column names.
local_sites <- local_thalli %>%
  filter(!is.na(Longitude), !is.na(Latitude)) %>%
  transmute(
    site,
    Lat = suppressWarnings(as.numeric(Longitude)),
    Long = suppressWarnings(as.numeric(Latitude))
  ) %>%
  distinct(site, .keep_all = TRUE) %>%
  arrange(site)

if (nrow(local_sites) != 15) {
  stop(paste0("Expected 15 local sites from Data S3, found ", nrow(local_sites)))
}

mat_rast <- terra::rast(mat_file)
map_rast <- terra::rast(map_file)
local_sites_sf <- st_as_sf(local_sites, coords = c("Long", "Lat"), crs = 4326)
local_sites_vect <- terra::vect(local_sites_sf)
local_sites_proj <- terra::project(local_sites_vect, terra::crs(mat_rast))
local_sites$MAT <- terra::extract(mat_rast, local_sites_proj)[, 2]
local_sites$MAP <- terra::extract(map_rast, local_sites_proj)[, 2]
local_sites$Elevation <- local_thalli %>%
  filter(!is.na(Elevation)) %>%
  group_by(site) %>%
  summarise(Elevation = mean(Elevation, na.rm = TRUE), .groups = "drop") %>%
  right_join(local_sites %>% select(site), by = "site") %>%
  pull(Elevation)

if (any(is.na(local_sites$MAT)) || any(is.na(local_sites$MAP)) || any(is.na(local_sites$Elevation))) {
  stop("MAT/MAP/elevation extraction failed for at least one local site")
}

write_csv(local_sites, "results/tables/fig4_local_site_climate.csv")

##### PANEL A: FREE-LIVING DETECTION VS. REGIONAL THALLUS NICHE #####

# Pool filtered environmental ASVs to OTU detection at each local site.
otu_table_scrub <- otu_table(physeq_binary_site)
local_env_asv <- t(otu_table_scrub) %>%
  as.data.frame() %>%
  rownames_to_column("asv_16s_first") %>%
  filter(asv_16s_first %in% filtered_asvs) %>%
  pivot_longer(cols = starts_with("s"), names_to = "site", values_to = "value") %>%
  mutate(env_detected = as.integer(value > 0)) %>%
  select(asv_16s_first, site, env_detected)

local_env_otu_site <- local_env_asv %>%
  left_join(asv_otu_key, by = "asv_16s_first") %>%
  filter(!is.na(nostoc_otu)) %>%
  group_by(nostoc_otu, site) %>%
  summarise(env_detected = as.integer(any(env_detected == 1)), .groups = "drop")

local_env_otu_site <- expand_grid(nostoc_otu = otus_from_filtered_asvs, site = local_sites$site) %>%
  left_join(local_env_otu_site, by = c("nostoc_otu", "site")) %>%
  mutate(env_detected = replace_na(env_detected, 0L)) %>%
  left_join(local_sites, by = "site")

# Restrict regional GAM data to OTUs represented by the filtered environmental ASVs.
regional_pairs <- regional %>%
  transmute(site_year, nostoc_otu) %>%
  filter(nostoc_otu %in% otus_from_filtered_asvs) %>%
  distinct(site_year, nostoc_otu)

regional_occ <- regional_pairs %>% count(nostoc_otu, name = "n_regional_sites")
eligible_otus <- regional_occ %>% filter(n_regional_sites > 30) %>% pull(nostoc_otu) %>% sort()

regional_model_data <- expand_grid(site_year = primary_sites$site_year, nostoc_otu = eligible_otus) %>%
  left_join(regional_pairs %>% mutate(y = 1L), by = c("site_year", "nostoc_otu")) %>%
  mutate(y = replace_na(y, 0L)) %>%
  left_join(primary_sites, by = "site_year")

# Fit one presence-absence GAM per eligible OTU and simulate local site detection.
fit_one_otu <- function(otu_name, regional_df, local_df, n_sims = 20000) {
  reg_otu <- regional_df %>% filter(nostoc_otu == otu_name)
  loc_otu <- local_df %>% filter(nostoc_otu == otu_name)

  if (length(unique(reg_otu$y)) < 2) {
    return(tibble(nostoc_otu = otu_name, n_regional_sites = nrow(reg_otu),
      n_regional_pres = sum(reg_otu$y), n_local_sites = nrow(loc_otu),
      observed_local_env_sites = sum(loc_otu$env_detected),
      expected_local_env_sites = NA_real_, sd_expected = NA_real_,
      z_score = NA_real_, p_two_sided = NA_real_, model_status = "skipped_no_regional_variation"))
  }

  gam_fit <- tryCatch(
    gam(y ~ s(MAT, k = 6) + s(MAP, k = 6) + s(Elevation, k = 6),
        family = binomial(link = "logit"), method = "REML", data = reg_otu),
    error = function(e) NULL
  )
  if (is.null(gam_fit)) {
    return(tibble(nostoc_otu = otu_name, n_regional_sites = nrow(reg_otu),
      n_regional_pres = sum(reg_otu$y), n_local_sites = nrow(loc_otu),
      observed_local_env_sites = sum(loc_otu$env_detected),
      expected_local_env_sites = NA_real_, sd_expected = NA_real_,
      z_score = NA_real_, p_two_sided = NA_real_, model_status = "fit_failed"))
  }

  p_local <- predict(gam_fit, newdata = loc_otu, type = "response")
  p_local <- pmin(pmax(as.numeric(p_local), 1e-6), 1 - 1e-6)
  obs <- sum(loc_otu$env_detected)
  exp_n <- sum(p_local)
  sim_counts <- replicate(n_sims, sum(rbinom(length(p_local), size = 1, prob = p_local)))
  sim_mean <- mean(sim_counts)
  p_two <- mean(abs(sim_counts - sim_mean) >= abs(obs - sim_mean))
  sim_sd <- sd(sim_counts)

  tibble(nostoc_otu = otu_name, n_regional_sites = nrow(reg_otu),
    n_regional_pres = sum(reg_otu$y), n_local_sites = nrow(loc_otu),
    observed_local_env_sites = obs, expected_local_env_sites = exp_n,
    sd_expected = sim_sd,
    z_score = ifelse(sim_sd > 0, (obs - exp_n) / sim_sd, NA_real_),
    p_two_sided = p_two, model_status = "ok")
}

load_simulation_cache <- function(cache_file, regional_ids, local_ids) {
  if (!file.exists(cache_file)) return(NULL)
  cache <- tryCatch(readRDS(cache_file), error = function(e) NULL)
  if (is.null(cache)) return(NULL)
  if (!all(c("regional_results", "local_results", "eligible_otus", "local_otus") %in% names(cache))) return(NULL)
  if (!setequal(cache$eligible_otus, regional_ids) || !setequal(cache$local_otus, local_ids)) return(NULL)
  cache
}

##### PANEL B: LOCAL THALLUS FREQUENCY VS. FREE-LIVING DETECTION #####

# Pool local thalli across plots and quadrants within each site for stable OTU frequencies.
local_otus <- otus_from_filtered_asvs
thallus_n_site <- local_thalli %>%
  distinct(site, dna_code) %>% count(site, name = "n_thalli_total")
thallus_n_otu_site <- local_thalli %>%
  filter(nostoc_otu %in% local_otus) %>%
  distinct(site, dna_code, nostoc_otu) %>%
  count(site, nostoc_otu, name = "n_thalli_with_otu")
thallus_freq_site <- expand_grid(site = paste0("s", 1:15), nostoc_otu = local_otus) %>%
  left_join(thallus_n_site, by = "site") %>%
  left_join(thallus_n_otu_site, by = c("site", "nostoc_otu")) %>%
  mutate(n_thalli_with_otu = replace_na(n_thalli_with_otu, 0L),
         p_thallus = ifelse(n_thalli_total > 0, n_thalli_with_otu / n_thalli_total, 0))
thallus_quads <- local_thalli %>% distinct(site, plot, quadrant)

# Pool gap and nxtpelt environmental samples to binary OTU detection per quadrant.
sd_quad <- data.frame(sample_data(physeq_binary_quadrant), stringsAsFactors = FALSE)
sd_quad$quad_id <- rownames(sd_quad)
combined_ids <- sd_quad$quad_id[!is.na(sd_quad$sample_type) & sd_quad$sample_type %in% c("gap", "nxtpelt")]
physeq_combined_quads <- prune_samples(combined_ids, physeq_binary_quadrant)

sd_individual <- data.frame(sample_data(physeq_binary_individual), stringsAsFactors = FALSE)
sd_individual$sample_id <- rownames(sd_individual)
n_env_quad_combined <- sd_individual %>%
  filter(!is.na(sample_type), sample_type %in% c("gap", "nxtpelt")) %>%
  count(site, plot, quadrant, name = "n_env") %>%
  filter(n_env > 0)

combined_asvs <- intersect(filtered_asvs, taxa_names(physeq_combined_quads))
combined_quad_df <- as.data.frame(otu_table(physeq_combined_quads))[, combined_asvs, drop = FALSE]
combined_quad_df$quad_id <- rownames(combined_quad_df)

env_quad_otu_combined <- combined_quad_df %>%
  pivot_longer(cols = -quad_id, names_to = "asv_16s_first", values_to = "asv_sum") %>%
  left_join(asv_otu_key, by = "asv_16s_first") %>%
  filter(!is.na(nostoc_otu), nostoc_otu %in% local_otus) %>%
  left_join(sd_quad %>% select(quad_id, site, plot, quadrant), by = "quad_id") %>%
  group_by(site, plot, quadrant, nostoc_otu) %>%
  summarise(k_env = as.integer(sum(asv_sum) > 0), .groups = "drop")

local2_data_combined <- expand_grid(thallus_quads, nostoc_otu = local_otus) %>%
  left_join(thallus_freq_site %>% select(site, nostoc_otu, n_thalli_total,
                                         n_thalli_with_otu, p_thallus),
            by = c("site", "nostoc_otu")) %>%
  left_join(env_quad_otu_combined %>% select(site, plot, quadrant, nostoc_otu, k_env),
            by = c("site", "plot", "quadrant", "nostoc_otu")) %>%
  left_join(n_env_quad_combined, by = c("site", "plot", "quadrant")) %>%
  mutate(k_env = replace_na(as.integer(k_env), 0L),
         n_env = replace_na(as.integer(n_env), 0L)) %>%
  filter(n_env > 0)

# Draw one posterior thallus-frequency probability per site and test quadrant detections.
fit_local_vs_env <- function(otu_name, df, n_sims = 20000) {
  d <- df %>% filter(nostoc_otu == otu_name)
  obs <- sum(d$k_env)
  site_params <- d %>%
    distinct(site, n_thalli_with_otu, n_thalli_total) %>%
    mutate(alpha = n_thalli_with_otu + 1,
           beta_par = n_thalli_total - n_thalli_with_otu + 1)
  expected <- 0
  d_params <- d %>%
    left_join(site_params %>% select(site, alpha, beta_par), by = "site") %>%
    mutate(p_mean = alpha / (alpha + beta_par),
           p_quad = 1 - (1 - p_mean)^n_env)
  expected <- sum(d_params$p_quad)

  sim_counts <- replicate(n_sims, {
    total <- 0L
    for (s in unique(d$site)) {
      sp <- site_params %>% filter(site == s)
      if (nrow(sp) == 0) next
      p_s <- rbeta(1, shape1 = sp$alpha, shape2 = sp$beta_par)
      n_q <- d$n_env[d$site == s]
      p_q <- 1 - (1 - p_s)^n_q
      total <- total + sum(rbinom(length(p_q), size = 1, prob = p_q))
    }
    total
  })
  sim_mean <- mean(sim_counts)
  sim_sd <- sd(sim_counts)
  p_two <- mean(abs(sim_counts - sim_mean) >= abs(obs - sim_mean))

  tibble(nostoc_otu = otu_name, n_quadrants = nrow(d),
         n_env_samples_total = sum(d$n_env),
         observed_quadrant_detections = obs,
         expected_quadrant_detections = expected,
         sd_expected = sim_sd,
         z_score = ifelse(sim_sd > 0, (obs - expected) / sim_sd, NA_real_),
         p_two_sided = p_two)
}

sim_cache <- load_simulation_cache(simulation_cache, eligible_otus, sort(local_otus))

if (!is.null(sim_cache)) {
  cat("Using precomputed 20,000-simulation cache:", simulation_cache, "\n")
  regional_results <- sim_cache$regional_results
  local_results <- sim_cache$local_results
} else {
  cat("Simulation cache missing or incomplete; regenerating 20,000 simulations...\n")
  regional_results <- map_dfr(eligible_otus, ~ fit_one_otu(.x, regional_model_data,
                                                              local_env_otu_site,
                                                              n_sims = 20000)) %>%
    mutate(deviation = observed_local_env_sites - expected_local_env_sites,
           p_fdr = p.adjust(p_two_sided, method = "fdr"))
  local_results <- map_dfr(local_otus, ~ fit_local_vs_env(.x, local2_data_combined,
                                                          n_sims = 20000)) %>%
    mutate(deviation = observed_quadrant_detections - expected_quadrant_detections,
           p_fdr = p.adjust(p_two_sided, method = "fdr"))

  saveRDS(list(regional_results = regional_results,
               local_results = local_results,
               eligible_otus = eligible_otus,
               local_otus = local_otus),
          simulation_cache)
}

write_csv(regional_results, output_regional_table)
write_csv(local_results, output_local_table)

##### PLOT OBSERVED-VS-EXPECTED DETECTIONS #####

# Module colors are retained for consistency with the original manuscript palette.
module_colors <- c("1" = "#8a708a", "2" = "#7e937b", "3" = "#3277b0",
                   "4" = "#be8551", "5" = "gray70", "6" = "gray20")

make_obs_exp_plot <- function(df, x_col, y_col, x_label, y_label, tick_by = NULL) {
  d <- df %>%
    rename(expected = !!rlang::sym(x_col), observed = !!rlang::sym(y_col)) %>%
    filter(!is.na(expected)) %>%
    mutate(label = nostoc_otu,
           label = str_replace_all(label, "sppcomplex", "complex "))

  ax_max <- max(c(d$expected, d$observed), na.rm = TRUE) * 1.12
  ax_lim <- c(0, ax_max)
  ax_breaks <- if (!is.null(tick_by)) seq(0, ceiling(ax_max), by = tick_by) else waiver()

  ggplot(d, aes(x = expected, y = observed)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.6,
                color = "gray75") +
    geom_segment(aes(xend = expected, yend = expected,
                     color = ifelse(p_fdr < 0.05, "sig", "ns")),
                 linetype = "dashed", linewidth = 0.5) +
    geom_point(size = 3.2, color = "gray20", fill = "#3277b0", shape = 21,
               stroke = 0.4) +
    geom_text(aes(label = label), size = 3.1, nudge_y = ax_max * 0.025,
              check_overlap = TRUE) +
    scale_color_manual(values = c("sig" = "#892b46", "ns" = "gray75"), guide = "none") +
    scale_x_continuous(x_label, limits = ax_lim, breaks = ax_breaks) +
    scale_y_continuous(y_label, limits = ax_lim, breaks = ax_breaks) +
    coord_equal() +
    theme_bw(base_size = 12) +
    theme(panel.grid = element_blank())
}

# Build the regional panel first, then stack the local panel below it.
panel_a <- make_obs_exp_plot(
  regional_results %>% filter(model_status == "ok"),
  "expected_local_env_sites", "observed_local_env_sites",
  "Predicted detections from symbiotic regional niche",
  "Observed detections of free-living Nostoc", tick_by = 2
)

panel_b <- make_obs_exp_plot(
  local_results,
  "expected_quadrant_detections", "observed_quadrant_detections",
  "Predicted detections from symbiotic local frequency",
  "Observed detections of free-living Nostoc", tick_by = 5
)

combined <- (panel_a / panel_b) + plot_annotation(tag_levels = "a")
ggsave(
  filename = output_pdf,
  plot = combined,
  width = 8,
  height = 11,
  units = "in"
)

cat("Wrote:", output_pdf, "\n")
cat("Wrote:", output_regional_table, "\n")
cat("Wrote:", output_local_table, "\n")
print(regional_results %>% select(nostoc_otu, observed_local_env_sites,
                                  expected_local_env_sites, p_fdr))
print(local_results %>% select(nostoc_otu, observed_quadrant_detections,
                               expected_quadrant_detections, p_fdr))
