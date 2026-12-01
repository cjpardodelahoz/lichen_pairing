#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(bipartite)
  library(scales)
})

##### LOAD OR REBUILD THE SHARED NETWORK CACHE #####

cache_file <- "data/rdatasets/fig2_network.RData"

if (file.exists(cache_file)) {
  # Use the precomputed matrix and module assignments without stochastic reruns.
  load(cache_file)
  cat("Using precomputed Fig. 2 network cache:", cache_file, "\n")
} else {
  cat("Cache not found; rebuilding module assignments from Data S1...\n")

  ##### READ SUPPLEMENTARY DATA #####

  regional <- read_excel("data/SupplementaryData.xlsx", sheet = "Data S1", skip = 1)

  ##### DERIVE PELTIGERA–NOSTOC PAIRS FROM DATA S1 #####

  # Normalize molecular identifiers and exclude literal missing Nostoc values.
  regional_pairs <- regional %>%
    mutate(
      peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
      nostoc_id = case_when(
        `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
        `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
        TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
      )
    ) %>%
    filter(str_detect(peltigera_id, "^Peltigera"),
           !is.na(nostoc_id), nostoc_id != "NA")

  ##### BUILD THE PELTIGERA INTERACTION MATRIX #####

  abmi_matrix_peltigera <- regional_pairs %>%
    count(nostoc_id, peltigera_id) %>%
    pivot_wider(names_from = peltigera_id, values_from = n, values_fill = 0) %>%
    column_to_rownames("nostoc_id") %>%
    as.matrix() %>%
    t()

  ##### DETECT PELTIGERA AND NOSTOC MODULES #####

  # Seed module detection to match the original compound-network implementation.
  set.seed(12345)
  modules <- bipartite::metaComputeModules(abmi_matrix_peltigera, N = 5, method = "Beckett")
  partitions <- bipartite::module2constraints(modules)

  peltigera_module_assignments <- tibble(
    mycobiont_molecular_id = rownames(abmi_matrix_peltigera),
    module = partitions[seq_len(nrow(abmi_matrix_peltigera))]
  )
  nostoc_module_assignments <- tibble(
    nostoc_otu = colnames(abmi_matrix_peltigera),
    module = partitions[(nrow(abmi_matrix_peltigera) + 1):(nrow(abmi_matrix_peltigera) + ncol(abmi_matrix_peltigera))]
  )
}

##### READ TAXON ABBREVIATIONS FROM DATA S1 #####

regional <- read_excel("data/SupplementaryData.xlsx", sheet = "Data S1", skip = 1)

##### ALIGN MODULE ASSIGNMENTS TO THE INTERACTION MATRIX #####

pel_row_parts <- peltigera_module_assignments$module[
  match(rownames(abmi_matrix_peltigera), peltigera_module_assignments$mycobiont_molecular_id)
]
nos_col_parts <- nostoc_module_assignments$module[
  match(colnames(abmi_matrix_peltigera), nostoc_module_assignments$nostoc_otu)
]

##### SORT THE MATRIX INTO COMPOUND TOPOLOGY #####

compound <- bipartite::sortmatrix(
  abmi_matrix_peltigera,
  topology = "compound",
  sort_by = "weights",
  row_partitions = pel_row_parts,
  col_partitions = nos_col_parts,
  mod_similarity = TRUE
)

pel_x_parts <- compound$row_partitions
nos_y_parts <- rev(compound$col_partitions)
sorted_pel <- rownames(compound$matrix)
sorted_nos <- rev(colnames(compound$matrix))

##### PREPARE PUBLISHED AXIS LABELS #####

# Map full Peltigera molecular IDs to the abbreviations printed in Fig. 2a.
pel_labels <- regional %>%
  mutate(peltigera_id = str_remove_all(`Peltigera species`, "[ .]")) %>%
  distinct(peltigera_id, `Peltigera abbreviation (Fig. 2a)`) %>%
  tibble::deframe()

# Convert Nostoc spp. complex identifiers to the numeric notation used in the panel.
nostoc_label <- function(x) {
  ifelse(
    stringr::str_starts(x, "sppcomplex"),
    stringr::str_replace(x, "sppcomplex([0-9])([0-9]+)([a-z]*)", "\\1.\\2\\3"),
    x
  )
}

##### RESHAPE THE MATRIX FOR ggplot2 #####

matrix_df <- abmi_matrix_peltigera %>%
  as.data.frame() %>%
  rownames_to_column("peltigera_id") %>%
  pivot_longer(-peltigera_id, names_to = "nostoc_id", values_to = "interaction_frequency") %>%
  mutate(
    pel_label = factor(pel_labels[peltigera_id], levels = pel_labels[sorted_pel]),
    nos_label = factor(nostoc_label(nostoc_id), levels = nostoc_label(sorted_nos))
  )

n_thalli <- sum(abmi_matrix_peltigera)

##### DEFINE MODULE COLORS #####

module_letter <- c("A", "B", "C", "D", "E", "F")
module_number_to_letter <- c("1" = "A", "2" = "C", "3" = "E", "4" = "D", "5" = "B", "6" = "F")
module_colors <- c(
  A = "#A88FB1", B = "#777777", C = "#7A8068",
  D = "#A56A42", E = "#3F7DAB", F = "#5A5A5A"
)

##### PLOT THE COMPOUND NETWORK #####

p <- ggplot(matrix_df, aes(x = pel_label, y = nos_label, fill = interaction_frequency)) +
  geom_tile(height = 0.82, width = 0.82) +
  scale_fill_gradientn(
    colours = c("white", "#D8D8D8", "#777777", "black"),
    values = rescale(c(0, 1, 25, 75)),
    guide = guide_colourbar(title = "Interaction frequency", title.position = "top", barwidth = 8, barheight = 0.35)
  ) +
  annotate("rect",
           xmin = 0.5, xmax = length(pel_x_parts) + 0.5,
           ymin = 0.5, ymax = length(nos_y_parts) + 0.5,
           colour = "black", fill = NA, linewidth = 0.25) +
  labs(x = "Peltigera species", y = "Nostoc OTU") +
  theme_minimal(base_size = 8) +
  coord_fixed(ratio = 1) +
  theme(
    axis.text.x = element_text(size = 5, angle = 90, hjust = 1, vjust = 0.5),
    axis.text.y = element_text(size = 6),
    axis.title = element_text(size = 8),
    panel.grid = element_blank(),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(size = 7),
    legend.text = element_text(size = 6),
    plot.margin = margin(4, 4, 4, 4)
  )

##### ADD MODULE OUTLINES AND GUIDE LINES #####

unique_partitions <- unique(c(pel_x_parts, nos_y_parts))
for (i in unique_partitions) {
  x_idx <- which(pel_x_parts == i)
  y_idx <- which(nos_y_parts == i)
  letter <- unname(module_number_to_letter[as.character(i)])
  outline <- module_colors[letter]

  p <- p +
    annotate("rect",
             xmin = min(x_idx) - 0.5, xmax = max(x_idx) + 0.5,
             ymin = min(y_idx) - 0.5, ymax = max(y_idx) + 0.5,
             colour = outline, fill = NA, linewidth = 1.3) +
    annotate("segment",
             x = min(x_idx) - 0.5, xend = min(x_idx) - 0.5,
             y = 0.5, yend = min(y_idx) - 0.5,
             colour = "gray70", linewidth = 0.2, linetype = 2) +
    annotate("segment",
             x = max(x_idx) + 0.5, xend = max(x_idx) + 0.5,
             y = max(y_idx) + 0.5, yend = length(nos_y_parts) + 0.5,
             colour = "gray70", linewidth = 0.2, linetype = 2) +
    annotate("segment",
             x = 0.5, xend = min(x_idx) - 0.5,
             y = min(y_idx) - 0.5, yend = min(y_idx) - 0.5,
             colour = "gray70", linewidth = 0.2, linetype = 2) +
    annotate("segment",
             x = max(x_idx) + 0.5, xend = length(pel_x_parts) + 0.5,
             y = min(y_idx) - 0.5, yend = min(y_idx) - 0.5,
             colour = "gray70", linewidth = 0.2, linetype = 2)
}

# Add the number of regional thalli represented in the matrix.
p <- p +
  annotate("text", x = length(pel_x_parts) * 0.5, y = length(nos_y_parts) + 0.15,
           label = paste0("n thalli = ", format(n_thalli, big.mark = ",")), size = 3.5)

##### SAVE THE PANEL #####

outdir <- "results/fig2"
tabledir <- "data/tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabledir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(outdir, "fig2a.pdf"),
  plot = p,
  width = 20,
  height = 11,
  units = "cm"
)
cat("Wrote:", file.path(outdir, "fig2a.pdf"), "\n")
