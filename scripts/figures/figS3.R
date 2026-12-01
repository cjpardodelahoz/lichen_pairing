#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ape)
  library(ggtree)
  library(ggnewscale)
})

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
network_cache_file <- "data/rdatasets/fig2_network.RData"
nostoc_tree_file <- "data/trees/nostoc_rbclx_placement.tree"
output_pdf <- "results/figS3/figS3.pdf"

required_files <- c(regional_file, network_cache_file, nostoc_tree_file)
missing_files <- required_files[!file.exists(required_files) | file.size(required_files) == 0]
if (length(missing_files) > 0) {
  stop("Missing or empty required file(s): ", paste(missing_files, collapse = ", "))
}

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)

##### NORMALIZE OTU LABELS #####

normalize_network_otu <- function(x) {
  x <- tidyr::replace_na(as.character(x), "")
  x <- stringr::str_trim(x)
  dplyr::case_when(
    str_detect(x, "^Phylogroup ") ~ str_remove(x, "^Phylogroup "),
    str_detect(x, "^Spp\\. complex ") ~ {
      suffix <- str_remove(x, "^Spp\\. complex ")
      str_replace_all(suffix, "\\.", "") %>% paste0("sppcomplex", .)
    },
    x == "XXV" ~ "XXV",
    x == "XXVII" ~ "XXVII",
    TRUE ~ str_remove_all(x, "[ .]")
  )
}

normalize_s5_otu <- function(x) {
  x <- tidyr::replace_na(as.character(x), "")
  x <- stringr::str_trim(x)

  x <- ifelse(stringr::str_detect(x, "^Phylogroup "),
              stringr::str_remove(x, "^Phylogroup "), x)
  x <- ifelse(stringr::str_detect(x, "^Phylgroup "),
              stringr::str_remove(x, "^Phylgroup "), x)
  x <- ifelse(stringr::str_detect(x, "^Spp\\. complex "),
              paste0("sppcomplex",
                     stringr::str_replace_all(
                       stringr::str_remove(x, "^Spp\\. complex "), "\\.", ""
                     )), x)

  dplyr::case_when(
    x %in% c("XXV", "XXVII") ~ x,
    x %in% c("XIII.XLIII", "XVI.XVIII") ~ x,
    TRUE ~ stringr::str_remove_all(x, "[ .]")
  )
}

##### READ DATA S1 AND DATA S5 #####

regional <- read_excel(regional_file, sheet = "Data S1", skip = 1)
scy5 <- read_excel(regional_file, sheet = "Data S5", skip = 1) %>%
  mutate(nostoc_otu = normalize_s5_otu(`Nostoc OTU`)) %>%
  filter(nostoc_otu != "")

otu_set <- sort(unique(c(
  scy5$nostoc_otu,
  "XXV",
  "XXVII",
  "VIId",
  "XL",
  "sppcomplex31a"
)))

load(network_cache_file)
nostoc_modules <- nostoc_module_assignments %>%
  distinct(nostoc_otu, module)

##### INFER ONE REPRESENTATIVE DNA ID AND TREE TIP PER OTU #####

nostoc_tree_full <- read.tree(nostoc_tree_file)

representatives <- regional %>%
  transmute(
    dna_id = as.character(`DNA ID`),
    nostoc_otu = normalize_network_otu(`Nostoc OTU`)
  ) %>%
  filter(nostoc_otu %in% otu_set) %>%
  filter(!is.na(dna_id), dna_id != "") %>%
  count(nostoc_otu, dna_id, name = "n_obs") %>%
  group_by(nostoc_otu) %>%
  group_modify(~ {
    candidates <- .x %>% arrange(desc(n_obs), dna_id)
    chosen <- NULL
    for (candidate in candidates$dna_id) {
      tree_tip <- if (candidate %in% nostoc_tree_full$tip.label) {
        candidate
      } else if (paste0("QUERY___", candidate) %in% nostoc_tree_full$tip.label) {
        paste0("QUERY___", candidate)
      } else {
        NA_character_
      }
      if (!is.na(tree_tip)) {
        chosen <- candidates %>%
          filter(dna_id == candidate) %>%
          slice(1) %>%
          mutate(tree_tip_label = tree_tip)
        break
      }
    }
    if (is.null(chosen)) {
      candidates %>% slice(1) %>% mutate(tree_tip_label = NA_character_) 
    } else {
      chosen
    }
  }) %>%
  ungroup()

# Preserve the few historical aliases/representatives that are not selected consistently
# by a frequency-only Data S1 inference.
fallback_representatives <- tribble(
  ~nostoc_otu, ~dna_id,
  "XIII.XLIII", "P11684",
  "XVI.XVIII", "P10395",
  "XXV", "P10026",
  "XXVII", "P10329",
  "sppcomplex31a", "P10029",
  "VIId", "P10089",
  "XL", "P10488"
) %>%
  mutate(tree_tip_label = case_when(
    dna_id %in% nostoc_tree_full$tip.label ~ dna_id,
    paste0("QUERY___", dna_id) %in% nostoc_tree_full$tip.label ~ paste0("QUERY___", dna_id),
    TRUE ~ NA_character_
  ))

representatives <- representatives %>%
  left_join(fallback_representatives %>% select(nostoc_otu, fallback_dna_id = dna_id,
                                               fallback_tip = tree_tip_label),
            by = "nostoc_otu") %>%
  mutate(
    tree_tip_label = if_else(is.na(tree_tip_label), fallback_tip, tree_tip_label),
    dna_id = if_else(is.na(tree_tip_label), fallback_dna_id, dna_id)
  ) %>%
  select(nostoc_otu, dna_id, n_obs, tree_tip_label)

# Add Data S5 OTUs that are not found in Data S1's representative records.
representatives <- tibble(nostoc_otu = setdiff(otu_set, representatives$nostoc_otu)) %>%
  mutate(dna_id = NA_character_, n_obs = NA_integer_, tree_tip_label = NA_character_) %>%
  left_join(fallback_representatives %>% select(nostoc_otu, dna_id, tree_tip_label),
            by = "nostoc_otu", suffix = c("", "_fallback")) %>%
  mutate(dna_id = coalesce(dna_id_fallback, dna_id),
         tree_tip_label = coalesce(tree_tip_label_fallback, tree_tip_label)) %>%
  select(nostoc_otu, dna_id, n_obs, tree_tip_label) %>%
  bind_rows(representatives)

missing_representatives <- representatives %>%
  filter(nostoc_otu %in% otu_set & is.na(tree_tip_label))
if (nrow(missing_representatives) > 0) {
  stop(
    "Nostoc OTUs missing a tree tip: ",
    paste(missing_representatives$nostoc_otu, collapse = ", ")
  )
}


otu_set <- representatives$nostoc_otu
representatives <- representatives %>%
  filter(nostoc_otu %in% otu_set) %>%
  arrange(nostoc_otu)

tip_vec <- setNames(representatives$tree_tip_label, representatives$nostoc_otu)

##### PRUNE AND ROTATE THE OTU-LEVEL TREE #####

nostoc_tree_otu <- ladderize(
  keep.tip(nostoc_tree_full, unname(tip_vec[otu_set]))
)
nostoc_tree_otu$tip.label <- names(tip_vec)[match(nostoc_tree_otu$tip.label, tip_vec)]

get_subtree_tips <- function(tree, node) {
  n_tip <- length(tree$tip.label)
  if (node <= n_tip) return(tree$tip.label[node])
  children <- tree$edge[tree$edge[, 1] == node, 2]
  unlist(lapply(children, get_subtree_tips, tree = tree))
}

highlight_otus <- nostoc_modules$nostoc_otu[nostoc_modules$module %in% c(1L, 6L)]
for (node in rev(unique(nostoc_tree_otu$edge[, 1]))) {
  children <- nostoc_tree_otu$edge[nostoc_tree_otu$edge[, 1] == node, 2]
  if (length(children) == 2) {
    n1 <- sum(get_subtree_tips(nostoc_tree_otu, children[1]) %in% highlight_otus)
    n2 <- sum(get_subtree_tips(nostoc_tree_otu, children[2]) %in% highlight_otus)
    if (n2 > n1) nostoc_tree_otu <- ape::rotate(nostoc_tree_otu, node)
  }
}

otu_in_tree <- nostoc_tree_otu$tip.label

##### AGGREGATE COPY COUNTS #####

scy_genes <- c("scyA", "scyB", "scyE")
otu_gene_copies <- scy5 %>%
  rename(scyA = `scyA copies`, scyB = `scyB copies`, scyE = `scyE copies`) %>%
  select(nostoc_otu, all_of(scy_genes), `Genome ID`) %>%
  pivot_longer(cols = all_of(scy_genes), names_to = "gene", values_to = "copies") %>%
  mutate(copies = suppressWarnings(as.numeric(copies))) %>%
  filter(nostoc_otu %in% otu_in_tree) %>%
  group_by(nostoc_otu, gene) %>%
  summarise(
    copies_min = ifelse(all(is.na(copies)), NA_real_, min(copies, na.rm = TRUE)),
    .groups = "drop"
  ) %>%
  mutate(copies_bin = case_when(
    is.na(copies_min) ~ "NA",
    copies_min >= 3 ~ "3",
    TRUE ~ as.character(as.integer(copies_min))
  ))


##### PRETTY LABELS AND MATRIX COLORS #####

pretty_otu <- function(x) {
  out <- x
  is_complex <- stringr::str_detect(tidyr::replace_na(x, ""), "^sppcomplex[0-9]+[a-z]$")
  if (any(is_complex)) {
    matches <- stringr::str_match(x[is_complex], "^sppcomplex([0-9]+)([a-z])$")
    fmt <- mapply(function(digits, suffix) {
      if (nchar(digits) >= 2) {
        paste0("complex ", substr(digits, 1, 1), ".", substr(digits, 2, nchar(digits)), suffix)
      } else {
        paste0("complex ", digits, suffix)
      }
    }, matches[, 2], matches[, 3])
    out[is_complex] <- fmt
  }
  out
}

module_colors <- c(
  "1" = "#8a708a", "2" = "#7e937b", "3" = "#3277b0",
  "4" = "#be8551", "5" = "gray70", "6" = "gray20"
)
module_labels <- c("1" = "A", "2" = "C", "3" = "E", "4" = "D", "5" = "B", "6" = "F")

module_tbl <- tibble(nostoc_otu = otu_in_tree) %>%
  left_join(nostoc_modules, by = "nostoc_otu") %>%
  mutate(
    module = as.character(module),
    module_label = recode(module, !!!module_labels)
  )

module_mat <- module_tbl %>%
  select(module_label) %>%
  as.data.frame()
rownames(module_mat) <- otu_in_tree

heat_mat <- otu_gene_copies %>%
  select(nostoc_otu, gene, copies_bin) %>%
  pivot_wider(names_from = gene, values_from = copies_bin) %>%
  right_join(tibble(nostoc_otu = otu_in_tree), by = "nostoc_otu") %>%
  mutate(across(all_of(scy_genes), ~ replace_na(., "NA"))) %>%
  arrange(match(nostoc_otu, otu_in_tree)) %>%
  select(all_of(scy_genes)) %>%
  as.data.frame()
rownames(heat_mat) <- otu_in_tree

heat_colors <- c(
  "0" = "#fbf3e5",
  "1" = "#ead096",
  "2" = "#ad9a70",
  "3" = "#74694d",
  "NA" = "#f8f8f8"
)

##### PLOT AND SAVE #####

base_tree <- ggtree(nostoc_tree_otu, size = 0.28)
base_tree$data$label_plot <- ifelse(
  base_tree$data$isTip,
  pretty_otu(base_tree$data$label),
  NA_character_
)

tree_max_x <- max(base_tree$data$x, na.rm = TRUE)
scale_len <- 10 ^ floor(log10(tree_max_x))
if (tree_max_x / scale_len < 2) scale_len <- scale_len / 2

p <- base_tree +
  geom_tiplab(
    aes(label = label_plot),
    align = TRUE,
    hjust = 0,
    offset = 0.03,
    size = 2.8,
    linesize = 0.2
  ) +
  geom_treescale(
    x = 0,
    y = 0.3,
    width = scale_len,
    fontsize = 2.8,
    linesize = 0.35
  )

p <- gheatmap(
  p,
  module_mat,
  offset = 0.075,
  width = 0.045,
  colnames = FALSE,
  color = NA
) +
  scale_fill_manual(
    values = setNames(module_colors[names(module_labels)], module_labels),
    breaks = c("A", "B", "C", "D", "E", "F"),
    name = "Module",
    na.value = "gray80"
  ) +
  ggnewscale::new_scale_fill()

p <- gheatmap(
  p,
  heat_mat,
  offset = 0.087,
  width = 0.28,
  colnames = TRUE,
  colnames_position = "bottom",
  colnames_angle = 90,
  hjust = 1,
  colnames_offset_y = 0.10,
  font.size = 2.8,
  color = "white"
) +
  scale_fill_manual(
    values = heat_colors,
    breaks = c("0", "1", "2", "3", "NA"),
    labels = c("0", "1", "2", "3+", "no genome"),
    name = "No. of gene copies",
    na.value = "#f8f8f8"
  ) +
  xlim(-0.20 * tree_max_x, NA) +
  coord_cartesian(clip = "off") +
  theme(
    legend.position = "top",
    legend.box = "horizontal",
    legend.title = element_text(size = 8),
    legend.text = element_text(size = 7),
    plot.margin = margin(8, 8, 42, 22)
  )

ggsave(
  filename = output_pdf,
  plot = p,
  width = 8.5,
  height = 10.5,
  units = "in",
  bg = "white"
)

cat("Wrote:", output_pdf, "\n")
cat("Nostoc OTUs in tree:", length(otu_in_tree), "\n")
