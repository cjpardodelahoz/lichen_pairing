#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ape)
  library(ggtree)
})

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
network_cache_file <- "data/rdatasets/fig2_network.RData"
pelt_tree_file <- "data/trees/peltigera_its_placements.tree"
nostoc_tree_file <- "data/trees/nostoc_rbclx_placement.tree"
pelt_tip_map_file <- "data/tables/peltigera_network_to_tree_tip_map.csv"
output_pdf <- "results/fig5/fig5.pdf"

required_files <- c(
  regional_file,
  network_cache_file,
  pelt_tree_file,
  nostoc_tree_file,
  pelt_tip_map_file
)
missing_files <- required_files[!file.exists(required_files) | file.size(required_files) == 0]
if (length(missing_files) > 0) {
  stop("Missing or empty required file(s): ", paste(missing_files, collapse = ", "))
}

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)

##### LOAD NETWORK MODULES #####

load(network_cache_file)

pelt_modules <- peltigera_module_assignments %>%
  distinct(mycobiont_molecular_id, module)
nostoc_modules <- nostoc_module_assignments %>%
  distinct(nostoc_otu, module)

##### READ NETWORK INTERACTIONS #####

regional <- read_excel(regional_file, sheet = "Data S1", skip = 1) %>%
  transmute(
    dna_id = as.character(`DNA ID`),
    mycobiont_molecular_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_otu = case_when(
      `Nostoc OTU` %in% c("XIII.XLIII", "XVI.XVIII") ~ `Nostoc OTU`,
      TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
    ),
    site = as.character(Site)
  ) %>%
  filter(
    str_detect(mycobiont_molecular_id, "^Peltigera"),
    !is.na(nostoc_otu),
    nostoc_otu != "NA"
  )

##### RESOLVE PELTIGERA AND NOSTOC TREE TIPS #####

pelt_tree_full <- read.tree(pelt_tree_file)
nostoc_tree_full <- read.tree(nostoc_tree_file)

pelt_tip_map_raw <- read_csv(pelt_tip_map_file, show_col_types = FALSE)
pelt_tip_vec <- setNames(
  pelt_tip_map_raw$tree_tip_label,
  pelt_tip_map_raw$mycobiont_molecular_id
)

pelt_taxa <- pelt_modules$mycobiont_molecular_id
missing_pelt_taxa <- setdiff(pelt_taxa, names(pelt_tip_vec))
missing_pelt_tips <- unname(pelt_tip_vec[pelt_taxa])[!unname(pelt_tip_vec[pelt_taxa]) %in% pelt_tree_full$tip.label]
if (length(missing_pelt_taxa) > 0) {
  stop("Peltigera taxa missing from tip map: ", paste(missing_pelt_taxa, collapse = ", "))
}
if (length(missing_pelt_tips) > 0) {
  stop("Peltigera tips missing from placement tree: ", paste(unique(missing_pelt_tips), collapse = ", "))
}

nostoc_taxa <- nostoc_modules$nostoc_otu
nostoc_reps <- regional %>%
  semi_join(nostoc_modules, by = "nostoc_otu") %>%
  count(nostoc_otu, dna_id, name = "n_obs") %>%
  group_by(nostoc_otu) %>%
  arrange(desc(n_obs), dna_id, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(tree_tip_label = case_when(
    dna_id %in% nostoc_tree_full$tip.label ~ dna_id,
    paste0("QUERY___", dna_id) %in% nostoc_tree_full$tip.label ~ paste0("QUERY___", dna_id),
    TRUE ~ NA_character_
  ))

missing_nostoc_taxa <- setdiff(nostoc_taxa, nostoc_reps$nostoc_otu)
missing_nostoc_tips <- nostoc_reps %>% filter(is.na(tree_tip_label))
if (length(missing_nostoc_taxa) > 0) {
  stop("Nostoc taxa missing from representatives: ", paste(missing_nostoc_taxa, collapse = ", "))
}
if (nrow(missing_nostoc_tips) > 0) {
  stop("Nostoc OTUs missing from placement tree: ", paste(missing_nostoc_tips$nostoc_otu, collapse = ", "))
}

nostoc_tip_vec <- setNames(nostoc_reps$tree_tip_label, nostoc_reps$nostoc_otu)

##### PRUNE AND LADDERIZE TREES #####

pelt_tree <- ladderize(keep.tip(pelt_tree_full, pelt_tip_vec[pelt_taxa]))
nostoc_tree <- ladderize(keep.tip(nostoc_tree_full, nostoc_tip_vec[nostoc_taxa]))

get_subtree_tips <- function(tree, node) {
  n_tip <- length(tree$tip.label)
  if (node <= n_tip) return(tree$tip.label[node])
  children <- tree$edge[tree$edge[, 1] == node, 2]
  unlist(lapply(children, get_subtree_tips, tree = tree))
}

highlight_nostoc_tips <- nostoc_tip_vec[
  nostoc_modules$nostoc_otu[nostoc_modules$module %in% c(1L, 6L)]
]

for (node in rev(unique(nostoc_tree$edge[, 1]))) {
  children <- nostoc_tree$edge[nostoc_tree$edge[, 1] == node, 2]
  if (length(children) == 2) {
    n1 <- sum(get_subtree_tips(nostoc_tree, children[1]) %in% highlight_nostoc_tips)
    n2 <- sum(get_subtree_tips(nostoc_tree, children[2]) %in% highlight_nostoc_tips)
    if (n2 > n1) nostoc_tree <- ape::rotate(nostoc_tree, node)
  }
}

##### BUILD RECTANGULAR TREE LAYOUTS #####

get_rect_layout <- function(tree) {
  tree_data <- ggtree(tree, layout = "rectangular")$data
  n_tip <- sum(tree_data$isTip)
  max_x <- max(tree_data$x)
  tree_data <- tree_data %>%
    mutate(x_n = x / max_x, y_n = (y - 1) / (n_tip - 1))

  edges <- tree_data %>%
    filter(node != parent) %>%
    left_join(
      tree_data %>%
        select(node, x_n, y_n) %>%
        rename(parent = node, xp = x_n, yp = y_n),
      by = "parent",
      relationship = "many-to-many"
    )

  horizontal <- edges %>% transmute(x = xp, xend = x_n, y = y_n, yend = y_n)
  vertical <- edges %>%
    group_by(parent, xp) %>%
    summarise(y = min(y_n), yend = max(y_n), .groups = "drop") %>%
    transmute(x = xp, xend = xp, y = y, yend = yend)

  list(
    segs = bind_rows(horizontal, vertical),
    tips = tree_data %>% filter(isTip) %>% select(label, x_n, y_n),
    n_tip = n_tip,
    max_x = max_x
  )
}

pelt_layout <- get_rect_layout(pelt_tree)
nostoc_layout <- get_rect_layout(nostoc_tree)

##### SCALE BOTH SIDES AND POSITION MODULE STRIPS #####

tree_width <- 0.28
strip_gap <- 0.006
strip_width <- 0.0315
line_start <- tree_width + strip_gap + strip_width + 0.012
line_end <- 1 - line_start
pelt_strip_x <- tree_width + strip_gap + strip_width / 2
nostoc_strip_x <- 1 - pelt_strip_x

pelt_segments <- pelt_layout$segs %>%
  mutate(x = x * tree_width, xend = xend * tree_width)
nostoc_segments <- nostoc_layout$segs %>%
  mutate(x = 1 - x * tree_width, xend = 1 - xend * tree_width)

pelt_tips <- pelt_layout$tips %>%
  mutate(
    x_plot = x_n * tree_width,
    y_plot = y_n,
    mycobiont_molecular_id = names(pelt_tip_vec)[match(label, pelt_tip_vec)]
  ) %>%
  left_join(pelt_modules, by = "mycobiont_molecular_id") %>%
  mutate(module = as.character(module))

nostoc_tips <- nostoc_layout$tips %>%
  mutate(
    x_plot = 1 - x_n * tree_width,
    y_plot = y_n,
    nostoc_otu = names(nostoc_tip_vec)[match(label, nostoc_tip_vec)]
  ) %>%
  left_join(nostoc_modules, by = "nostoc_otu") %>%
  mutate(module = as.character(module))

pelt_tip_height <- 0.55 / (pelt_layout$n_tip - 1)
nostoc_tip_height <- 0.55 / (nostoc_layout$n_tip - 1)

pelt_strip <- pelt_tips %>% transmute(
  xmin = pelt_strip_x - strip_width / 2,
  xmax = pelt_strip_x + strip_width / 2,
  ymin = y_plot - pelt_tip_height,
  ymax = y_plot + pelt_tip_height,
  module
)

nostoc_strip <- nostoc_tips %>% transmute(
  xmin = nostoc_strip_x - strip_width / 2,
  xmax = nostoc_strip_x + strip_width / 2,
  ymin = y_plot - nostoc_tip_height,
  ymax = y_plot + nostoc_tip_height,
  module
)

pelt_connectors <- pelt_tips %>% transmute(
  x = x_plot,
  xend = pelt_strip_x - strip_width / 2 - 0.001,
  y = y_plot,
  yend = y_plot
)

nostoc_connectors <- nostoc_tips %>% transmute(
  x = nostoc_strip_x + strip_width / 2 + 0.001,
  xend = x_plot,
  y = y_plot,
  yend = y_plot
)

##### BUILD INTERACTION CURVES #####

interactions <- regional %>%
  filter(
    !str_detect(site, "SK"),
    mycobiont_molecular_id %in% pelt_taxa,
    nostoc_otu %in% nostoc_taxa
  ) %>%
  count(mycobiont_molecular_id, nostoc_otu, name = "n_obs") %>%
  left_join(pelt_modules %>% rename(pm = module), by = "mycobiont_molecular_id") %>%
  left_join(nostoc_modules %>% rename(nm = module), by = "nostoc_otu") %>%
  left_join(pelt_tips %>% select(mycobiont_molecular_id, yp = y_plot),
            by = "mycobiont_molecular_id") %>%
  left_join(nostoc_tips %>% select(nostoc_otu, yn = y_plot),
            by = "nostoc_otu") %>%
  mutate(highlight = pm %in% c(1L, 6L) & nm %in% c(1L, 6L))

if (anyNA(interactions$yp) || anyNA(interactions$yn)) {
  stop("Some interactions could not be positioned on one or both trees")
}

make_sigmoid_paths <- function(data, n_points = 60) {
  if (nrow(data) == 0) {
    return(tibble(x = numeric(), y = numeric(), group_id = integer()))
  }

  t <- seq(0, 1, length.out = n_points)
  x_mid <- (line_start + line_end) / 2

  bind_rows(lapply(seq_len(nrow(data)), function(i) {
    tibble(
      x = (1 - t)^3 * line_start +
          3 * (1 - t) * t * x_mid +
          t^3 * line_end,
      y = (1 - t)^2 * (1 + 2 * t) * data$yp[i] +
          t^2 * (3 - 2 * t) * data$yn[i],
      group_id = i
    )
  }))
}

gray_paths <- make_sigmoid_paths(filter(interactions, !highlight))
black_paths <- make_sigmoid_paths(filter(interactions, highlight))

module_colors <- c(
  "1" = "#8a708a", "2" = "#7e937b", "3" = "#3277b0",
  "4" = "#be8551", "5" = "gray70", "6" = "gray20"
)
module_labels <- c(
  "1" = "A", "2" = "C", "3" = "E",
  "4" = "D", "5" = "B", "6" = "F"
)

nice_scale <- function(max_x) {
  target <- max_x * 0.22
  magnitude <- 10 ^ floor(log10(target))
  multiplier <- max(c(1, 2, 5)[c(1, 2, 5) * magnitude <= target])
  multiplier * magnitude
}

pelt_scale <- nice_scale(pelt_layout$max_x)
nostoc_scale <- nice_scale(nostoc_layout$max_x)
pelt_bar <- pelt_scale / pelt_layout$max_x * tree_width
nostoc_bar <- nostoc_scale / nostoc_layout$max_x * tree_width

##### ASSEMBLE AND SAVE FIGURE #####

fig_facing <- ggplot() +
  geom_path(
    data = gray_paths,
    aes(x = x, y = y, group = group_id),
    color = "gray60", alpha = 0.22, linewidth = 0.25, lineend = "round"
  ) +
  geom_path(
    data = black_paths,
    aes(x = x, y = y, group = group_id),
    color = "gray10", alpha = 0.75, linewidth = 0.28, lineend = "round"
  ) +
  geom_segment(
    data = pelt_segments,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray25", linewidth = 0.18, lineend = "square"
  ) +
  geom_segment(
    data = nostoc_segments,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray25", linewidth = 0.18, lineend = "square"
  ) +
  geom_segment(
    data = pelt_connectors,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray70", linewidth = 0.18, linetype = "dotted", lineend = "round"
  ) +
  geom_segment(
    data = nostoc_connectors,
    aes(x = x, xend = xend, y = y, yend = yend),
    color = "gray70", linewidth = 0.18, linetype = "dotted", lineend = "round"
  ) +
  geom_rect(
    data = pelt_strip,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = module),
    color = NA
  ) +
  geom_rect(
    data = nostoc_strip,
    aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = module),
    color = NA
  ) +
  scale_fill_manual(
    values = module_colors,
    labels = module_labels,
    breaks = c("1", "5", "2", "4", "3", "6"),
    name = "Module",
    guide = guide_legend(override.aes = list(size = 3))
  ) +
  annotate("text", x = tree_width / 2, y = 1.045,
           label = "Peltigera", hjust = 0.5, vjust = 0,
           size = 2.5, fontface = "italic") +
  annotate("text", x = 1 - tree_width / 2, y = 1.045,
           label = "Nostoc", hjust = 0.5, vjust = 0,
           size = 2.5, fontface = "italic") +
  annotate("segment", x = 0, xend = pelt_bar,
           y = -0.05, yend = -0.05, color = "gray25", linewidth = 0.3) +
  annotate("segment", x = 1 - nostoc_bar, xend = 1,
           y = -0.05, yend = -0.05, color = "gray25", linewidth = 0.3) +
  annotate("text", x = pelt_bar / 2, y = -0.062,
           label = sprintf("%g", pelt_scale), hjust = 0.5, vjust = 1, size = 1.8) +
  annotate("text", x = 1 - nostoc_bar / 2, y = -0.062,
           label = sprintf("%g", nostoc_scale), hjust = 0.5, vjust = 1, size = 1.8) +
  coord_cartesian(xlim = c(-0.01, 1.01), ylim = c(-0.09, 1.08), clip = "off") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.text = element_text(size = 6),
    legend.title = element_text(size = 6),
    legend.key.size = unit(0.25, "cm"),
    legend.spacing.x = unit(0.10, "cm"),
    plot.margin = margin(6, 4, 3, 4)
  )

plot_width_cm <- 8.5
plot_height_cm <- 10.93

ggsave(
  filename = output_pdf,
  plot = fig_facing,
  width = plot_width_cm,
  height = plot_height_cm,
  units = "cm",
  bg = "white"
)

cat("Wrote:", output_pdf, "\n")
cat("Peltigera taxa:", length(pelt_taxa), "Nostoc OTUs:", length(nostoc_taxa), "\n")
cat("Interactions:", nrow(interactions), "Highlighted:", sum(interactions$highlight), "\n")
