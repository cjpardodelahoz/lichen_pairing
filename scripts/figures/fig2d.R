#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(bipartite)
})

##### LOAD THE SHARED NETWORK CACHE #####

module_file <- "data/rdatasets/fig2_network.RData"
if (!file.exists(module_file)) {
  stop("Missing data/rdatasets/fig2_network.RData")
}

module_env <- new.env()
load(module_file, envir = module_env)
abmi_matrix_peltigera <- module_env$abmi_matrix_peltigera
peltigera_module_assignments <- module_env$peltigera_module_assignments
nostoc_module_assignments <- module_env$nostoc_module_assignments

##### CALCULATE NORMALIZED MODULE CONNECTIVITY #####

# Calculate P_ij normalized across within-module and between-module interactions.
compute_Pij_normalized <- function(adj_matrix, row_modules, col_modules) {
  w <- sum(adj_matrix)
  row_sums <- rowSums(adj_matrix)
  col_sums <- colSums(adj_matrix)

  n_rows <- length(unique(row_modules))
  n_cols <- length(unique(col_modules))
  P_ij_normalized <- matrix(0, nrow = n_rows, ncol = n_cols)

  for (i in seq_len(n_rows)) {
    for (j in seq_len(n_cols)) {
      if (i != j) {
        rows_in_module_a <- which(row_modules == i)
        cols_in_module_a <- which(col_modules == j)
        rows_in_module_b <- which(row_modules == j)
        cols_in_module_b <- which(col_modules == i)

        observed_sum_a <- sum(adj_matrix[rows_in_module_a, cols_in_module_a])
        observed_sum_b <- sum(adj_matrix[rows_in_module_b, cols_in_module_b])
        P_ij_normalized[i, j] <- sum(observed_sum_a, observed_sum_b) / w
      } else {
        rows_in_module <- which(row_modules == i)
        cols_in_module <- which(col_modules == j)
        observed_sum <- sum(adj_matrix[rows_in_module, cols_in_module])
        max_interactions <- sum(row_sums[rows_in_module]) *
          sum(col_sums[cols_in_module]) / w
        P_ij_normalized[i, j] <- observed_sum / max_interactions
      }
    }
  }

  P_ij_normalized
}

peltigera_row_partitions <- setNames(
  peltigera_module_assignments$module,
  peltigera_module_assignments$mycobiont_molecular_id
)[rownames(abmi_matrix_peltigera)]

nostoc_col_partitions <- setNames(
  nostoc_module_assignments$module,
  nostoc_module_assignments$nostoc_otu
)[colnames(abmi_matrix_peltigera)]

module_connectivity_matrix <- compute_Pij_normalized(
  abmi_matrix_peltigera,
  peltigera_row_partitions,
  nostoc_col_partitions
)

##### READ SUPPLEMENTARY DATA FOR SPATIAL OVERLAP #####

regional <- read_excel("data/SupplementaryData.xlsx",
                       sheet = "Data S1", skip = 1)

# Use site-year keys and module letters to identify within-module specimen records.
module_sites <- regional %>%
  mutate(
    site_year = paste0(str_replace_all(Site, " ", "_"), "_", Year)
  ) %>%
  filter(!is.na(`Peltigera module`),
         !is.na(`Nostoc module`),
         `Peltigera module` == `Nostoc module`) %>%
  transmute(
    site_year,
    module = paste0("module", match(`Peltigera module`, c("A", "C", "E", "D", "B", "F")))
  ) %>%
  distinct()

# Count site-year overlap for each pair of modules.
module_names <- paste0("module", 1:6)
module_cooccurrence <- tidyr::crossing(
  module_row = module_names,
  module_column = module_names
) %>%
  dplyr::filter(as.numeric(str_remove(module_row, "module")) <
                as.numeric(str_remove(module_column, "module"))) %>%
  purrr::pmap_dfr(function(module_row, module_column) {
    row_name <- as.numeric(str_remove(module_row, "module"))
    col_name <- as.numeric(str_remove(module_column, "module"))

    row_sites <- module_sites %>%
      dplyr::filter(module == module_row) %>%
      dplyr::pull(site_year)
    col_sites <- module_sites %>%
      dplyr::filter(module == module_column) %>%
      dplyr::pull(site_year)

    tibble(
      module_row = module_row,
      module_column = module_column,
      cooccurrences = length(intersect(row_sites, col_sites))
    )
  }) %>%
  mutate(
    module_row_index = as.numeric(str_remove(module_row, "module")),
    module_column_index = as.numeric(str_remove(module_column, "module")),
    connectivity = purrr::map2_dbl(
      module_row_index,
      module_column_index,
      ~ module_connectivity_matrix[.x, .y]
    ),
    process = if_else(
      module_row_index %in% c(2, 3, 4) &
        module_column_index %in% c(2, 3, 4),
      "env", "other"
    )
  ) %>%
  mutate(
    module_row_letter = c("A", "C", "E", "D", "B", "F")[module_row_index],
    module_column_letter = c("A", "C", "E", "D", "B", "F")[module_column_index],
    pair_label = paste0("(", module_row_letter, ",", module_column_letter, ")")
  ) %>%
  mutate(
    pair_label = if_else(pair_label == "(E,D)", "(D,E)", pair_label)
  )

##### FIT CONNECTIVITY-VERSUS-OVERLAP LINEAR MODEL #####

module_connectivity_lm <- lm(connectivity ~ cooccurrences,
                             data = module_cooccurrence)
module_connectivity_lm_summary <- summary(module_connectivity_lm)

prediction_grid <- tibble(
  cooccurrences = seq(
    min(module_cooccurrence$cooccurrences),
    max(module_cooccurrence$cooccurrences),
    length.out = 200
  )
)

prediction_values <- predict(
  module_connectivity_lm,
  newdata = prediction_grid,
  interval = "prediction",
  level = 0.95
)

prediction_grid <- prediction_grid %>%
  mutate(
    fit = prediction_values[, "fit"],
    lwr = prediction_values[, "lwr"],
    upr = prediction_values[, "upr"]
  )

slope_value <- unname(coef(module_connectivity_lm)["cooccurrences"])
r2_value <- unname(module_connectivity_lm_summary$r.squared)
p_value <- unname(coef(module_connectivity_lm_summary)["cooccurrences", "Pr(>|t|)"])

stats_label <- paste0(
  "Slope = ", formatC(slope_value, format = "e", digits = 1),
  "\nR2 = ", formatC(r2_value, format = "f", digits = 3),
  "\np = ", format.pval(p_value, digits = 2, eps = 1e-4)
)

##### PLOT MODULE CONNECTIVITY AGAINST SPATIAL OVERLAP #####

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(colour = "black", size = 12),
  axis.title = element_text(colour = "black", size = 12),
  legend.text = element_text(colour = "black", size = 11),
  legend.title = element_text(colour = "black", size = 11)
)

label_pairs <- c("(C,D)", "(C,E)", "(D,E)", "(C,F)", "(A,E)", "(A,C)")

module_connectivity_plot <- ggplot(module_cooccurrence,
                                   aes(x = cooccurrences,
                                       y = connectivity,
                                       colour = process)) +
  geom_ribbon(
    data = prediction_grid,
    aes(x = cooccurrences, ymin = lwr, ymax = upr),
    inherit.aes = FALSE,
    fill = "gray70", alpha = 0.25
  ) +
  geom_line(
    data = prediction_grid,
    aes(x = cooccurrences, y = fit),
    inherit.aes = FALSE,
    colour = "black", linewidth = 0.8
  ) +
  geom_point(size = 3.2, shape = 18) +
  geom_line(
    data = module_cooccurrence %>%
      dplyr::filter(process == "env") %>%
      dplyr::arrange(cooccurrences),
    aes(group = 1),
    colour = "#892b46", linewidth = 0.8
  ) +
  geom_text(
    data = module_cooccurrence %>%
      dplyr::filter(pair_label %in% label_pairs) %>%
      dplyr::mutate(
        label_x = cooccurrences + dplyr::if_else(pair_label == "(A,E)", 4, 0)
      ),
    aes(x = label_x, label = pair_label),
    inherit.aes = TRUE,
    hjust = 0.5, vjust = -0.8,
    colour = "black", size = 3.8
  ) +
  scale_colour_manual(
    values = c("env" = "#892b46", "other" = "gray50"),
    labels = c("env" = "Pairs between C, D, and E",
               "other" = "Others")
  ) +
  labs(
    x = "Module spatial overlap (n cooccurring sites)",
    y = "Inter-module connectivity"
  ) +
  annotate(
    "text", x = -Inf, y = Inf,
    hjust = -0.05, vjust = 1.2,
    label = stats_label,
    size = 3.8, colour = "black"
  ) +
  coord_cartesian(ylim = c(0, NA), clip = "on") +
  custom_theme +
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    aspect.ratio = 1 / 2
  )

##### PRINT MACHINE-READABLE TABLES AND SAVE THE PANEL #####

outdir <- "results/fig2"
tabledir <- "results/tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabledir, recursive = TRUE, showWarnings = FALSE)

ggsave(module_connectivity_plot,
       filename = file.path(outdir, "fig2d.pdf"),
       width = 10,
       height = 9,
       units = "cm")

write_csv(module_cooccurrence,
          file.path(tabledir, "fig2d_module_connectivity_overlap.csv"))

cat("Wrote:", file.path(outdir, "fig2d.pdf"), "\n")
cat("Wrote:", file.path(tabledir, "fig2d_module_connectivity_overlap.csv"), "\n")
print(module_cooccurrence)
