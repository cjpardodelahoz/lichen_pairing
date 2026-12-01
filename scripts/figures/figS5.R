#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(phyloseq)
  library(ape)
  library(treeio)
  library(ggtree)
  library(ggnewscale)
  library(ggtreeExtra)
  library(patchwork)
})

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
phyloseq_file <- "data/rdatasets/phyloseq_objects_scrub.RData"
tree_file <- "data/trees/tbas_nostocales_asvs.tree"
output_pdf <- "results/figS5/figS5.pdf"
output_table <- "results/tables/figS5_asv_detection_summary.csv"

if (!file.exists(regional_file)) stop("Missing data/SupplementaryData.xlsx")
if (!file.exists(phyloseq_file)) stop("Missing data/rdatasets/phyloseq_objects_scrub.RData")
if (!file.exists(tree_file)) stop("Missing data/trees/tbas_nostocales_asvs.tree")

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(output_table), recursive = TRUE, showWarnings = FALSE)

SITE_ORDER <- c("s5", "s4", "s8", "s3", "s6", "s13", "s14", "s2", "s15", "s7",
                "s1", "s12", "s11", "s10", "s9")

DETECTION_SHAPES <- c("absent" = 46, "env" = 1, "pelt" = 24, "both" = 19)
MODULE_COLORS <- c("A" = "#8a708a", "B" = "gray70", "C" = "#7e937b",
                   "D" = "#be8551", "E" = "#3277b0", "F" = "#202020")

normalize_nostoc_otu <- function(x) {
  x <- tidyr::replace_na(as.character(x), "")
  dplyr::case_when(
    x == "XIII.XLIII" ~ "XIII.XLIII",
    x == "XVI.XVIII" ~ "XVI.XVIII",
    x %in% c("XXV", "XXVII") ~ "sppcomplex31a",
    TRUE ~ stringr::str_remove_all(x, "[ .]")
  )
}

normalize_module <- function(x) {
  x <- stringr::str_trim(as.character(x))
  x <- dplyr::case_when(
    x %in% as.character(1:6) ~ LETTERS[match(x, as.character(1:6))],
    TRUE ~ x
  )
  x
}

##### READ WORKBOOK ASV AND NOSTOC DATA #####

s1 <- read_excel(regional_file, sheet = "Data S1", skip = 1) %>%
  transmute(
    nostoc_otu = normalize_nostoc_otu(`Nostoc OTU`),
    module = normalize_module(`Nostoc module`)
  ) %>%
  filter(nostoc_otu != "", nostoc_otu != "NA", !is.na(module), module != "", module != "NA") %>%
  distinct(nostoc_otu, module)

local <- read_excel(regional_file, sheet = "Data S3", skip = 1) %>%
  transmute(
    site = as.character(Site),
    asv_16s_first = as.character(`ASV 16S`),
    nostoc_otu = normalize_nostoc_otu(`Nostoc OTU`)
  ) %>%
  filter(
    site %in% paste0("s", 1:15),
    !is.na(asv_16s_first),
    asv_16s_first != "",
    asv_16s_first != "contamination"
  )

lichenized_asvs <- sort(unique(local$asv_16s_first))
lichenized_asvs <- lichenized_asvs[lichenized_asvs != "asv17464"]

asv_module_key <- local %>%
  distinct(asv_16s_first, nostoc_otu) %>%
  left_join(s1, by = "nostoc_otu") %>%
  filter(!is.na(module)) %>%
  distinct(asv_16s_first, .keep_all = TRUE)

##### LOAD PHYLOSEQ AND TBAS TREE #####

load(phyloseq_file)

scrub_taxa <- intersect(lichenized_asvs, taxa_names(physeq_scrub_binary_site))
if (length(scrub_taxa) == 0) stop("No lichenized ASVs found in scrubbed phyloseq site table")

physeq_scrub_binary_site <- prune_taxa(scrub_taxa, physeq_scrub_binary_site)
otu_table_scrub <- otu_table(physeq_scrub_binary_site)

env_detection <- t(otu_table_scrub) %>%
  as.data.frame() %>%
  rownames_to_column("asv_16s") %>%
  pivot_longer(cols = starts_with("s"), names_to = "site", values_to = "value") %>%
  mutate(env_status = if_else(value > 0, "env", "absent")) %>%
  select(asv_16s, site, env_status)

pelt_detection <- local %>%
  distinct(asv_16s_first, site) %>%
  mutate(pelt_status = "pelt") %>%
  rename(asv_16s = asv_16s_first)

full_detection <- env_detection %>%
  left_join(pelt_detection, by = c("asv_16s", "site")) %>%
  mutate(status = case_when(
    env_status == "env" & pelt_status == "pelt" ~ "both",
    env_status == "env" & is.na(pelt_status) ~ "env",
    env_status != "env" & pelt_status == "pelt" ~ "pelt",
    TRUE ~ "absent"
  )) %>%
  left_join(asv_module_key %>% transmute(asv_16s = asv_16s_first, module),
            by = "asv_16s") %>%
  mutate(module = factor(module, levels = names(MODULE_COLORS)))

write_csv(full_detection, output_table)

##### BUILD ASV-LEVEL DETECTION TREE #####

tbas_tree <- ape::read.tree(tree_file)
tbas_tree$tip.label <- str_remove(tbas_tree$tip.label, "size.*")

available_tree_asvs <- intersect(tbas_tree$tip.label, scrub_taxa)
tbas_tree_trimmed <- ape::keep.tip(tbas_tree, available_tree_asvs)

base_tree_plot <- ggtree::ggtree(tbas_tree_trimmed) +
  ggtree::geom_tiplab(size = 2.2, align = TRUE, linesize = 0.25) +
  theme(
    legend.position = "none",
    plot.margin = margin(t = 5.5, r = 30, b = 5.5, l = 5.5)
  )

tip_order <- base_tree_plot$data %>%
  filter(isTip) %>%
  arrange(y) %>%
  pull(label)

shape_matrix <- full_detection %>%
  filter(asv_16s %in% tip_order, site %in% SITE_ORDER) %>%
  mutate(
    tip.label = factor(asv_16s, levels = tip_order),
    site = factor(site, levels = SITE_ORDER),
    status = factor(status, levels = c("absent", "env", "pelt", "both"))
  ) %>%
  distinct(tip.label, site, status, module)

shape_plot <- shape_matrix %>%
  ggplot(aes(x = site, y = tip.label, shape = status, color = module)) +
  geom_point(size = 2.2, na.rm = TRUE) +
  scale_shape_manual(values = DETECTION_SHAPES, na.value = 46) +
  scale_color_manual(values = MODULE_COLORS, na.value = "gray80") +
  labs(x = "Site", y = NULL) +
  theme_bw() +
  theme(
    legend.position = "none",
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.margin = margin(t = 5.5, r = 5.5, b = 5.5, l = 0)
  )

combined_plot <- base_tree_plot + patchwork::plot_spacer() + shape_plot +
  plot_layout(widths = c(1.55, 0.10, 2.15))

ggsave(
  filename = output_pdf,
  plot = combined_plot,
  width = 14,
  height = 10,
  units = "in"
)

cat("Wrote:", output_pdf, "\n")
cat("Wrote:", output_table, "\n")
cat("Lichenized ASVs in phyloseq:", length(scrub_taxa), "\n")
cat("ASVs retained in TBAS tree:", length(available_tree_asvs), "\n")
