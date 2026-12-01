#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
})

set.seed(8260997)

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
its_haplotype_file <- "data/tables/its_multiscale_haplotypes.tsv"
rbclx_haplotype_file <- "data/tables/rbclx_multiscale_haplotypes.tsv"
output_pdf <- "results/fig4/fig4c.pdf"
output_table <- "results/tables/fig4c_clonality.csv"
regional_clonality_cache <- "data/rdatasets/fig4c_regional_clonality_pseudoreplicates.csv"

if (!file.exists(regional_file)) stop("Missing data/SupplementaryData.xlsx")
if (!file.exists(its_haplotype_file)) stop("Missing data/tables/its_multiscale_haplotypes.tsv")
if (!file.exists(rbclx_haplotype_file)) stop("Missing data/tables/rbclx_multiscale_haplotypes.tsv")

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(output_table), recursive = TRUE, showWarnings = FALSE)

##### READ DATA S1 AND DATA S3 #####

regional <- read_excel(regional_file, sheet = "Data S1", skip = 1) %>%
  mutate(
    dna_id = as.character(`DNA ID`),
    peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
    site = as.character(Site),
    year = as.character(Year),
    site_number = gsub(" ", "", sub("^ABMI", "", site)),
    site_year = paste0("ABMI_", site_number, "_", year),
    module = as.character(`Peltigera module`)
  ) %>%
  filter(
    str_detect(peltigera_id, "^Peltigera"),
    !str_detect(site_year, "SK"),
    !is.na(dna_id),
    dna_id != ""
  )

local_data <- read_excel(regional_file, sheet = "Data S3", skip = 1) %>%
  mutate(
    peltigera_id = str_remove_all(`Mycobiont molecular ID`, "[ .]"),
    site = as.character(Site),
    its_haplotype = as.character(`ITS haplotype`),
    rbclx_haplotype = as.character(`rbcLX haplotype`),
    haplotype_pair = if_else(
      !is.na(its_haplotype) & !is.na(rbclx_haplotype),
      paste(its_haplotype, rbclx_haplotype, sep = "_"),
      NA_character_
    )
  ) %>%
  filter(
    str_detect(peltigera_id, "^Peltigera"),
    !is.na(haplotype_pair)
  )

##### JOIN REGIONAL DNA IDs TO HAPLOTYPE CLUSTERS #####

its_haplotype_clusters <- read_delim(
  its_haplotype_file,
  delim = "\t",
  col_names = FALSE,
  show_col_types = FALSE
) %>%
  filter(X1 != "C") %>%
  filter(!is.na(X9), X9 != "*") %>%
  transmute(
    dna_id = as.character(X9),
    its_haplotype = paste0("its_", X2)
  ) %>%
  distinct(dna_id, .keep_all = TRUE)

rbclx_haplotype_clusters <- read_delim(
  rbclx_haplotype_file,
  delim = "\t",
  col_names = FALSE,
  show_col_types = FALSE
) %>%
  filter(X1 != "C") %>%
  filter(!is.na(X9), X9 != "*") %>%
  transmute(
    dna_id = as.character(X9),
    rbclx_haplotype = paste0("rbclx_", X2)
  ) %>%
  distinct(dna_id, .keep_all = TRUE)

regional <- regional %>%
  left_join(its_haplotype_clusters, by = "dna_id") %>%
  left_join(rbclx_haplotype_clusters, by = "dna_id") %>%
  mutate(
    haplotype_pair = if_else(
      !is.na(its_haplotype) & !is.na(rbclx_haplotype),
      paste(its_haplotype, rbclx_haplotype, sep = "_"),
      NA_character_
    )
  )

##### CALCULATE CLONALITY #####

calculate_clonality <- function(data) {
  n_records <- nrow(data)
  if (n_records == 0) {
    return(tibble(n_records = 0, max_haplotype_frequency = 0L, clonality = NA_real_))
  }
  max_haplotype_frequency <- max(table(data$haplotype_pair, useNA = "no"))
  tibble(
    n_records = n_records,
    max_haplotype_frequency = max_haplotype_frequency,
    clonality = max_haplotype_frequency / n_records
  )
}

# Local clonality: calculate HSI-like proportions at each site and retain n >= 10.
local_clonality <- local_data %>%
  filter(!is.na(haplotype_pair)) %>%
  group_by(peltigera_id, site) %>%
  summarise(
    n_haplotype_pairs = n_distinct(haplotype_pair, na.rm = TRUE),
    n_records = n(),
    max_haplotype_frequency = max(table(haplotype_pair, useNA = "no")),
    .groups = "drop"
  ) %>%
  mutate(clonality = max_haplotype_frequency / n_records) %>%
  filter(n_records >= 10)

# Regional species require at least 10 distinct site values.
regional_filtered <- regional %>%
  filter(!is.na(haplotype_pair)) %>%
  group_by(peltigera_id) %>%
  filter(n_distinct(site) >= 10) %>%
  ungroup()

# Generate 1,000 regional pseudoreplicates: one specimen from each occupied site.
# Reuse the existing cache when it contains 1,000 rows for every eligible species.
load_regional_clonality_cache <- function(cache_file, eligible_ids) {
  if (!file.exists(cache_file)) return(NULL)

  cached <- tryCatch(
    read_csv(cache_file, show_col_types = FALSE),
    error = function(e) NULL
  )
  if (is.null(cached)) return(NULL)

  required <- c("peltigera_id", "n_records", "max_haplotype_frequency",
                "clonality", "pseudoreplicate_number")
  if (!all(required %in% names(cached))) return(NULL)

  counts <- cached %>%
    filter(peltigera_id %in% eligible_ids) %>%
    count(peltigera_id, name = "n_replicates")

  if (n_distinct(counts$peltigera_id) != length(eligible_ids)) return(NULL)
  if (!all(counts$n_replicates == 1000)) return(NULL)

  cached %>%
    filter(peltigera_id %in% eligible_ids) %>%
    select(all_of(required))
}

eligible_ids <- sort(unique(regional_filtered$peltigera_id))
regional_clonality <- load_regional_clonality_cache(
  regional_clonality_cache,
  eligible_ids
)

if (is.null(regional_clonality)) {
  cat("Pseudoreplicate cache missing or incomplete; regenerating 1,000 replicates per species...\n")

  regional_clonality <- regional_filtered %>%
    group_by(peltigera_id) %>%
    group_modify(~ {
      occupied_sites <- unique(.x$site)
      map_dfr(seq_len(1000), function(pseudoreplicate_number) {
        sampled_data <- map_dfr(occupied_sites, function(site_value) {
          site_records <- .x %>% filter(site == site_value)
          site_records %>% sample_n(1)
        })
        calculate_clonality(sampled_data) %>%
          mutate(pseudoreplicate_number = pseudoreplicate_number)
      })
    }) %>%
    ungroup()

  write_csv(regional_clonality, regional_clonality_cache)
} else {
  cat("Using existing pseudoreplicate cache:", regional_clonality_cache, "\n")
}

##### SUMMARIZE AND PLOT #####

module_key <- regional %>%
  transmute(peltigera_id, module) %>%
  distinct(peltigera_id, module) %>%
  filter(!is.na(module))

summarized_regional_clonality <- regional_clonality %>%
  left_join(module_key, by = "peltigera_id") %>%
  filter(!is.na(module)) %>%
  group_by(peltigera_id, module) %>%
  summarise(
    median_clonality = median(clonality, na.rm = TRUE),
    lower_percentile = quantile(clonality, 0.0275, na.rm = TRUE),
    upper_percentile = quantile(clonality, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

combined_clonality <- summarized_regional_clonality %>%
  left_join(local_clonality, by = "peltigera_id") %>%
  mutate(module = factor(module, levels = c("A", "B", "C", "D", "E", "F"))) %>%
  group_by(module) %>%
  mutate(peltigera_id = fct_reorder(peltigera_id, median_clonality, .desc = FALSE)) %>%
  ungroup()

write_csv(
  combined_clonality %>%
    transmute(
      peltigera_id,
      module,
      median_clonality,
      lower_percentile,
      upper_percentile,
      site,
      local_n_records = n_records,
      local_n_haplotype_pairs = n_haplotype_pairs,
      local_clonality = clonality
    ),
  output_table
)

module_colors <- c(
  "A" = "#8a708a",  # original module 1
  "B" = "gray70",   # original module 5
  "C" = "#7e937b",  # original module 2
  "D" = "#be8551",  # original module 4
  "E" = "#3277b0",  # original module 3
  "F" = "#202020"   # original module 6
)

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(color = "black", size = 7),
  axis.title = element_text(size = 7)
)

species_labels <- combined_clonality %>%
  distinct(peltigera_id) %>%
  mutate(label = str_replace_all(as.character(peltigera_id), "Peltigera", "P. "))

plot_df <- combined_clonality %>%
  left_join(species_labels, by = "peltigera_id")

clonality_plot <- plot_df %>%
  ggplot(aes(x = peltigera_id, y = median_clonality, color = module)) +
  geom_pointrange(
    aes(ymin = lower_percentile, ymax = upper_percentile),
    fatten = 2,
    linewidth = 0.375
  ) +
  geom_point(
    aes(y = clonality),
    position = position_jitter(width = 0.05),
    size = 1,
    shape = 8
  ) +
  scale_color_manual(values = module_colors, name = "Module") +
  labs(x = "Peltigera species", y = "Clonality") +
  scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, by = 0.2)) +
  scale_x_discrete(limits = rev, labels = function(x) {
    setNames(species_labels$label, species_labels$peltigera_id)[x]
  }) +
  coord_flip() +
  custom_theme +
  theme(legend.position = "none")

ggsave(
  filename = output_pdf,
  plot = clonality_plot,
  width = 8,
  height = 10,
  units = "cm"
)

cat("Wrote:", output_pdf, "\n")
cat("Wrote:", output_table, "\n")
