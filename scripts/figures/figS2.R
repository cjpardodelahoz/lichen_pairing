#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(patchwork)
})

##### LOAD GJAM AND MODULE ASSETS #####

gjam_file <- "data/rdatasets/gjam_output.RData"
module_file <- "data/rdatasets/fig2_network.RData"

if (!file.exists(gjam_file)) {
  stop("Missing data/rdatasets/gjam_output.RData")
}
if (!file.exists(module_file)) {
  stop("Missing data/rdatasets/fig2_network.RData")
}

gjam_env <- new.env()
load(gjam_file, envir = gjam_env)
module_env <- new.env()
load(module_file, envir = module_env)

peltigera_module_assignments <- module_env$peltigera_module_assignments
nostoc_module_assignments <- module_env$nostoc_module_assignments

##### PREPARE STANDARDIZED GJAM COEFFICIENTS #####

# Merge Peltigera and Nostoc species with their numeric network modules.
module_assignments <- bind_rows(
  peltigera_module_assignments %>%
    transmute(species = mycobiont_molecular_id,
              symbiont = "Peltigera", module = module),
  nostoc_module_assignments %>%
    transmute(species = nostoc_otu,
              symbiont = "Nostoc", module = module)
)

# Convert numeric network modules to the letters used in Fig. 2.
module_letter_map <- c("1" = "A", "2" = "C", "3" = "E",
                       "4" = "D", "5" = "B", "6" = "F")

# Extract species, environmental variable, estimate, and 95% intervals.
gjam_beta <- gjam_env$gjam_beta_table %>%
  as.data.frame() %>%
  rownames_to_column("key") %>%
  mutate(
    species = sub("_.*$", "", key),
    variable = sub("^[^_]*_", "", key),
    sig95 = if_else(sig95 == "*", "YES", "NO"),
    species_label = if_else(
      str_starts(species, "Peltigera"),
      paste0("P. ", str_remove(species, "^Peltigera")),
      if_else(
        str_starts(species, "sppcomplex"),
        paste0("N. ", str_replace(species, "^sppcomplex", "spp. complex ")),
        paste0("N. ", species)
      )
    )
  ) %>%
  left_join(module_assignments, by = "species") %>%
  mutate(
    module_letter = factor(module_letter_map[as.character(module)],
                           levels = c("A", "B", "C", "D", "E", "F"))
  )

##### DEFINE PANEL COLORS AND MODULE BRACKETS #####

module_colors <- c(
  "A" = "#8a708a",
  "B" = "#777777",
  "C" = "#7e937b",
  "D" = "#be8551",
  "E" = "#3277b0",
  "F" = "#555555"
)

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(colour = "black", size = 8),
  axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                             margin = margin(t = 1, r = 0, b = 0, l = 0)),
  axis.title = element_text(colour = "black", size = 10),
  axis.title.x = element_text(face = "plain"),
  plot.title = element_text(size = 11, hjust = 0.5),
  legend.position = "none",
  plot.margin = margin(3, 4, 2, 4)
)

# Add horizontal module brackets and labels above each response panel.
add_module_brackets <- function(p, species_data) {
  present_modules <- species_data %>%
    dplyr::distinct(module_letter) %>%
    dplyr::pull(module_letter) %>%
    as.character()

  for (letter in present_modules) {
    positions <- species_data %>%
      dplyr::mutate(position = match(as.character(species), levels(species))) %>%
      dplyr::filter(as.character(module_letter) == letter)

    if (nrow(positions) == 0) next

    x1 <- min(positions$position)
    x2 <- max(positions$position)

    p <- p +
      ggplot2::annotate("segment", x = x1, xend = x1,
               y = 1.12, yend = 1.20, colour = "gray35", linewidth = 0.35) +
      ggplot2::annotate("segment", x = x1, xend = x2,
               y = 1.20, yend = 1.20, colour = "gray35", linewidth = 0.35) +
      ggplot2::annotate("segment", x = x2, xend = x2,
               y = 1.12, yend = 1.20, colour = "gray35", linewidth = 0.35) +
      ggplot2::annotate("text", x = (x1 + x2) / 2, y = 1.23,
               label = paste0("Module ", letter),
               size = 2.8, vjust = 0)
  }

  p
}

##### BUILD ONE ENVIRONMENTAL-RESPONSE PANEL #####

make_response_panel <- function(data, focal_symbiont, focal_variable, title, panel_letter) {
  panel_data <- data %>%
    dplyr::filter(symbiont == focal_symbiont,
                  variable == focal_variable) %>%
    dplyr::filter(!is.na(module_letter))

  # Match the original module order: 1, 5, 2, 4, 3, 6.
  module_order <- c(1, 5, 2, 4, 3, 6)
  panel_data <- panel_data %>%
    dplyr::mutate(module = factor(module, levels = module_order)) %>%
    dplyr::arrange(module, species) %>%
    dplyr::mutate(species = factor(species, levels = unique(species)))

  species_data <- panel_data %>%
    dplyr::distinct(species, module_letter) %>%
    dplyr::mutate(position = seq_len(dplyr::n()))

  panel_data <- panel_data %>%
    dplyr::mutate(position = match(as.character(species), levels(species)))

  axis_labels <- panel_data %>%
    dplyr::distinct(species, species_label) %>%
    dplyr::arrange(match(as.character(species), levels(species)))

  p <- ggplot2::ggplot(panel_data,
              ggplot2::aes(x = position, y = Estimate,
                  colour = module_letter)) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "gray55", linewidth = 0.45) +
    geom_pointrange(aes(ymin = CI_025, ymax = CI_975),
                    size = 0.55, linewidth = 0.55) +
    scale_colour_manual(values = module_colors, drop = TRUE) +
    scale_x_continuous(breaks = seq_len(nrow(axis_labels)),
                       labels = axis_labels$species_label,
                       expand = expansion(add = 0.8)) +
    coord_cartesian(ylim = c(-0.85, 1.35), clip = "off") +
    labs(title = title,
         x = if (focal_symbiont == "Peltigera") "Peltigera species" else "Nostoc OTU",
         y = "Effect size") +
    custom_theme

  p <- add_module_brackets(p, species_data)

  p
}

##### BUILD THE FOUR PELTIGERA AND FOUR NOSTOC PANELS #####

panel_specs <- tibble(
  variable = c("MAT", "MAP", "Elevation", "proportionconifer"),
  title = c("Mean annual temperature",
            "Mean annual precipitation",
            "Elevation",
            "Conifer ratio")
)

peltigera_panels <- purrr::pmap(
  panel_specs,
  function(variable, title) {
    panel_letter <- c(MAT = "a", MAP = "c", Elevation = "e",
                      proportionconifer = "g")[[variable]]
    make_response_panel(gjam_beta, "Peltigera", variable, title, panel_letter)
  }
)

nostoc_panels <- purrr::pmap(
  panel_specs,
  function(variable, title) {
    panel_letter <- c(MAT = "b", MAP = "d", Elevation = "f",
                      proportionconifer = "h")[[variable]]
    make_response_panel(gjam_beta, "Nostoc", variable, title, panel_letter)
  }
)

combined_plot <- (peltigera_panels[[1]] | peltigera_panels[[2]] |
                  peltigera_panels[[3]] | peltigera_panels[[4]]) /
                 (nostoc_panels[[1]] | nostoc_panels[[2]] |
                  nostoc_panels[[3]] | nostoc_panels[[4]]) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 14, face = "plain"),
        plot.tag.position = c(0.02, 1.02))

##### SAVE THE COMBINED FIGURE AND INDIVIDUAL PANELS #####

outdir <- "results/figS2"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(outdir, "figS2.pdf"),
  plot = combined_plot,
  width = 34,
  height = 18,
  units = "cm"
)

panel_names <- c("mat", "map", "elevation", "conifer")
for (i in seq_along(panel_names)) {
  ggsave(
    filename = file.path(outdir, paste0("peltigera_", panel_names[i], ".pdf")),
    plot = peltigera_panels[[i]],
    width = 10,
    height = 12,
    units = "cm"
  )
  ggsave(
    filename = file.path(outdir, paste0("nostoc_", panel_names[i], ".pdf")),
    plot = nostoc_panels[[i]],
    width = 10,
    height = 12,
    units = "cm"
  )
}

cat("Wrote:", file.path(outdir, "figS2.pdf"), "\n")
