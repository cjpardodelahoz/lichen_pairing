#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(ggplot2)
  library(tibble)
  library(patchwork)
})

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
  filter(
    str_detect(peltigera_id, "Peltigera"),
    !is.na(nostoc_id),
    nostoc_id != "NA"
  )

##### SUMMARIZE OCCURRENCE AND PARTNER COUNTS #####

# Peltigera taxa: number of distinct sites and distinct Nostoc partners.
peltigera_summary <- regional_pairs %>%
  group_by(peltigera_id) %>%
  summarise(
    n_sites = n_distinct(Site),
    n_partners = n_distinct(nostoc_id),
    .groups = "drop"
  ) %>%
  rename(symbiont_id = peltigera_id)

# Nostoc OTUs: number of distinct sites and distinct Peltigera partners.
nostoc_summary <- regional_pairs %>%
  group_by(nostoc_id) %>%
  summarise(
    n_sites = n_distinct(Site),
    n_partners = n_distinct(peltigera_id),
    .groups = "drop"
  ) %>%
  rename(symbiont_id = nostoc_id)

# Shared axis limits keep the Peltigera and Nostoc panels visually comparable.
occurrence_x_limit <- max(c(peltigera_summary$n_sites,
                            nostoc_summary$n_sites), na.rm = TRUE)
occurrence_y_limit <- max(c(peltigera_summary$n_partners,
                            nostoc_summary$n_partners), na.rm = TRUE)

##### BUILD OCCURRENCE-VS-PARTNERS PLOT #####

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(color = "black", size = 12),
  axis.title = element_text(color = "black", size = 12),
  plot.margin = margin(5, 5, 5, 5)
)

# Helper function: fit a linear model and build one occurrence vs partners panel.
make_occurrence_plot <- function(data, point_shape, x_label) {
  fit <- lm(n_partners ~ n_sites, data = data)
  fit_summary <- summary(fit)
  slope <- unname(coef(fit)["n_sites"])
  p_value <- fit_summary$coefficients["n_sites", "Pr(>|t|)"]
  r2 <- fit_summary$r.squared

  p_stars <- if (p_value < 0.001) "***"
             else if (p_value < 0.01) "**"
             else if (p_value < 0.05) "*"
             else ""

  fit_label <- paste0(
    "Slope = ", signif(slope, 2),
    "\nR\u00b2 = ", signif(r2, 2),
    "\n", if (p_value < 0.001)
             paste0("p = ", format(p_value, scientific = TRUE, digits = 2), p_stars)
           else
             paste0("p = ", signif(p_value, 3), p_stars)
  )

  # Generate the fitted line and 95% prediction interval for plotting.
  pred_data <- tibble(n_sites = seq(0, occurrence_x_limit, length.out = 200))
  pred <- cbind(
    pred_data,
    as.data.frame(predict(fit,
                          newdata = pred_data,
                          interval = "prediction",
                          level = 0.95))
  )

  ggplot(data, aes(x = .data$n_sites, y = .data$n_partners)) +
    geom_ribbon(data = pred,
                aes(x = .data$n_sites, ymin = .data$lwr, ymax = .data$upr),
                inherit.aes = FALSE, fill = "gray70", alpha = 0.25) +
    geom_line(data = pred,
              aes(x = .data$n_sites, y = .data$fit),
              inherit.aes = FALSE, color = "black", linewidth = 0.7) +
    geom_point(shape = point_shape, size = 3, color = "gray35") +
    coord_cartesian(xlim = c(0, occurrence_x_limit),
                    ylim = c(0, occurrence_y_limit)) +
    annotate("text",
             x = 0.05 * occurrence_x_limit,
             y = 0.95 * occurrence_y_limit,
             label = fit_label,
             hjust = 0, vjust = 1, size = 4.2, color = "black") +
    labs(x = x_label, y = "No. of partners") +
    custom_theme
}

# Peltigera uses triangles; Nostoc uses circles.
peltigera_plot <- make_occurrence_plot(
  peltigera_summary,
  point_shape = 17,
  x_label = "No. of sites where Peltigera occurs"
)

nostoc_plot <- make_occurrence_plot(
  nostoc_summary,
  point_shape = 16,
  x_label = "No. of sites where Nostoc occurs"
)

combined_plot <- peltigera_plot / nostoc_plot

##### PRINT MACHINE-READABLE TABLES AND SAVE THE PANEL #####

outdir <- "results/fig1"
tabledir <- "data/tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabledir, recursive = TRUE, showWarnings = FALSE)

ggsave(combined_plot,
       filename = file.path(outdir, "fig1de.pdf"),
       width = 12,
       height = 27,
       units = "cm")

write_csv(peltigera_summary,
          file.path(tabledir, "fig1d_peltigera_occurrence_partners.csv"))
write_csv(nostoc_summary,
          file.path(tabledir, "fig1e_nostoc_occurrence_partners.csv"))

peltigera_fit <- summary(lm(n_partners ~ n_sites, data = peltigera_summary))
nostoc_fit <- summary(lm(n_partners ~ n_sites, data = nostoc_summary))

fit_summary <- tibble(
  panel = c("Fig. 1d", "Fig. 1e"),
  n_taxa = c(nrow(peltigera_summary), nrow(nostoc_summary)),
  slope = c(coef(lm(n_partners ~ n_sites, data = peltigera_summary))[2],
           coef(lm(n_partners ~ n_sites, data = nostoc_summary))[2]),
  r_squared = c(peltigera_fit$r.squared, nostoc_fit$r.squared),
  p_value = c(peltigera_fit$coefficients[2, 4], nostoc_fit$coefficients[2, 4])
)

write_csv(fit_summary,
          file.path(tabledir, "fig1de_fit_summary.csv"))

cat("Wrote:", file.path(outdir, "fig1de.pdf"), "\n")
print(fit_summary)
