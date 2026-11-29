#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(vegan)
  library(patchwork)
})

##### LOAD GJAM AND MODULE ASSETS #####

gjam_file <- "data/rdatasets/gjam_output.RData"
module_file <- "data/rdatasets/fig2_network.RData"

if (!file.exists(module_file)) {
  stop("Missing data/rdatasets/fig2_network.RData")
}
module_env <- new.env()
load(module_file, envir = module_env)
peltigera_module_assignments <- module_env$peltigera_module_assignments
nostoc_module_assignments <- module_env$nostoc_module_assignments

if (file.exists(gjam_file)) {
  gjam_env <- new.env()
  load(gjam_file, envir = gjam_env)
  gjam_beta_table <- gjam_env$gjam_beta_table
  cat("Using precomputed GJAM beta-table cache:", gjam_file, "\n")
} else {
  cat("Cache not found; rebuilding GJAM analysis from Data S1 and Data S2...\n")

  if (!requireNamespace("gjam", quietly = TRUE)) {
    remotes::install_version("gjam", version = "2.7",
                             repos = "https://cloud.r-project.org",
                             upgrade = "never", quiet = TRUE)
  }
  if (utils::packageVersion("gjam") != "2.7") {
    warning("GJAM package version is not 2.7; workbook fallback will use installed version.")
  }

  library(gjam)
  library(readxl)

  ##### READ SUPPLEMENTARY DATA #####

  regional <- read_excel("data/SupplementaryData.xlsx", "Data S1", skip = 1)
  sites <- read_excel("data/SupplementaryData.xlsx", "Data S2", skip = 1)

  ##### BUILD THE JOINT COMMUNITY MATRIX FROM DATA S1 #####

  regional_ids <- regional %>%
    mutate(
      peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
      nostoc_id = case_when(
        `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
        `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
        TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
      ),
      site_year = paste0(str_replace_all(Site, " ", "_"), "_", Year)
    )

  nostoc_cdm <- regional_ids %>%
    filter(!is.na(nostoc_id), nostoc_id != "NA") %>%
    count(site_year, nostoc_id) %>%
    pivot_wider(names_from = nostoc_id, values_from = n, values_fill = 0)

  peltigera_cdm <- regional_ids %>%
    filter(str_detect(peltigera_id, "^Peltigera")) %>%
    count(site_year, peltigera_id) %>%
    pivot_wider(names_from = peltigera_id, values_from = n, values_fill = 0)

  abmi_cdm <- nostoc_cdm %>%
    full_join(peltigera_cdm, by = "site_year") %>%
    mutate(across(-site_year, ~ replace_na(.x, 0))) %>%
    filter(!str_detect(site_year, "SK")) %>%
    arrange(site_year) %>%
    column_to_rownames("site_year")

  ##### TRIM THE COMMUNITY MATRIX AND PREPARE SITE COVARIATES #####

  abmi_cdm <- as.data.frame(gjam::gjamTrimY(abmi_cdm, minObs = 30)$y)

  cdm_site_years <- rownames(abmi_cdm)
  abmi_site_data <- sites %>%
    mutate(
      MAT = suppressWarnings(as.numeric(`Mean annual temperature`)),
      MAP = suppressWarnings(as.numeric(`Mean annual precipitation`)),
      Elevation = suppressWarnings(as.numeric(Elevation)),
      proportionconifer = suppressWarnings(as.numeric(`Conifer ratio`))
    ) %>%
    filter(SiteYear %in% cdm_site_years) %>%
    arrange(SiteYear) %>%
    column_to_rownames("SiteYear") %>%
    select(Elevation, MAT, MAP, proportionconifer)

  ##### DEFINE PRIORS AND MODEL PARAMETERS #####

  formula1 <- as.formula(~ Elevation + MAT + MAP + proportionconifer)
  rlist <- list(r = 5, N = 8)
  prior <- gjam::gjamPriorTemplate(
    formula = formula1,
    xdata = abmi_site_data,
    ydata = abmi_cdm,
    lo = list(X_XXXIII = Inf),
    hi = list(X_XXXIII = Inf)
  )
  mlist <- list(ng = 80000, burnin = 40000,
                typeNames = "DA", betaPrior = prior,
                reductList = rlist)

  ##### RUN THREE INDEPENDENT GJAM MODELS #####

  set.seed(10403)
  gjam1 <- gjam::gjam(formula1, xdata = abmi_site_data,
                      ydata = abmi_cdm, modelList = mlist)
  set.seed(63490)
  gjam2 <- gjam::gjam(formula1, xdata = abmi_site_data,
                      ydata = abmi_cdm, modelList = mlist)
  set.seed(78477)
  gjam3 <- gjam::gjam(formula1, xdata = abmi_site_data,
                      ydata = abmi_cdm, modelList = mlist)

  # The original script extracts coefficients from gjam1.
  gjam_beta_table <- gjam1$parameters$betaStandXWTable
  gjam_seed <- 10403
  dir.create(dirname(gjam_file), recursive = TRUE, showWarnings = FALSE)
  save(gjam_beta_table, gjam_seed, file = gjam_file, compress = "xz")
}

##### PREPARE STANDARDIZED ENVIRONMENTAL RESPONSES #####

module_assignments <- bind_rows(
  peltigera_module_assignments %>%
    transmute(species = mycobiont_molecular_id,
              symbiont = "Peltigera", module = module),
  nostoc_module_assignments %>%
    transmute(species = nostoc_otu,
              symbiont = "Nostoc", module = module)
)

module_letter_map <- c("1" = "A", "2" = "C", "3" = "E",
                       "4" = "D", "5" = "B", "6" = "F")

gjam_beta_wide <- gjam_beta_table %>%
  as.data.frame() %>%
  rownames_to_column("key") %>%
  mutate(
    species = sub("_.*$", "", key),
    variable = sub("^[^_]*_", "", key)
  ) %>%
  select(species, variable, Estimate) %>%
  pivot_wider(names_from = variable, values_from = Estimate) %>%
  drop_na()

species_info <- gjam_beta_wide %>%
  distinct(species) %>%
  left_join(module_assignments, by = "species") %>%
  filter(!is.na(module), module != 6) %>%
  mutate(
    module_number = as.character(module),
    module = factor(module_letter_map[module_number],
                    levels = c("A", "C", "D", "E"))
  )

clustering_data <- gjam_beta_wide %>%
  semi_join(species_info, by = "species") %>%
  column_to_rownames("species") %>%
  select(Elevation, MAT, MAP, proportionconifer)

species_module_data <- species_info %>%
  arrange(match(species, rownames(clustering_data))) %>%
  select(species, module, symbiont) %>%
  distinct()

##### PERFORM PCA #####

pca_result <- prcomp(clustering_data, scale. = TRUE)
pca_variance <- summary(pca_result)$importance[2, 1:2] * 100

pca_df <- as.data.frame(pca_result$x) %>%
  rownames_to_column("species") %>%
  left_join(species_module_data, by = "species")

loadings_df <- as.data.frame(pca_result$rotation) %>%
  rownames_to_column("variable") %>%
  mutate(variable_label = recode(variable,
    Elevation = "Elevation",
    MAT = "MAT",
    MAP = "MAP",
    proportionconifer = "Conifer"
  ))

##### RUN PERMANOVA #####

set.seed(10403)
permanova_result <- vegan::adonis2(
  clustering_data ~ module,
  data = species_module_data,
  method = "euclidean",
  permutations = 9999
)

permanova_table <- as.data.frame(permanova_result) %>%
  rownames_to_column("term")

##### TEST DISPERSION AMONG MODULES WITH BETADISPER #####

# Euclidean distances are used consistently with the PERMANOVA model.
dist_matrix <- dist(clustering_data, method = "euclidean")

# Test whether within-module dispersion differs among modules.
betadisper_fit <- betadisper(dist_matrix, group = species_module_data$module)

betadisper_anova <- as.data.frame(anova(betadisper_fit)) %>%
  rownames_to_column("term")

set.seed(10403)
betadisper_perm <- permutest(betadisper_fit, permutations = 9999)
betadisper_perm_table <- as.data.frame(betadisper_perm$tab) %>%
  rownames_to_column("term")

r_squared <- permanova_table$R2[permanova_table$term == "module"]
p_value <- permanova_table$`Pr(>F)`[permanova_table$term == "module"]
permanova_label <- paste0(
  "PERMANOVA\n",
  "p = ", format(p_value, scientific = TRUE, digits = 1)
)

##### PLOT PCA SCORES AND ENVIRONMENTAL MODULES #####

module_colors <- c(
  "A" = "#8a708a",
  "C" = "#7e937b",
  "D" = "#be8551",
  "E" = "#3277b0"
)

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(colour = "black", size = 12),
  axis.title = element_text(colour = "black", size = 13),
  legend.text = element_text(colour = "black", size = 11),
  legend.title = element_text(colour = "black", size = 11)
)

pca_plot <- ggplot(pca_df, aes(x = PC1, y = PC2)) +
  geom_point(aes(colour = module, shape = symbiont), size = 3) +
  scale_colour_manual(values = module_colors, name = "Module") +
  scale_fill_manual(values = module_colors, guide = "none") +
  scale_shape_manual(values = c("Peltigera" = 17, "Nostoc" = 16),
                     name = "Symbiont") +
  labs(
    x = paste0("PC1 (", round(pca_variance[1], 2), "%)"),
    y = paste0("PC2 (", round(pca_variance[2], 2), "%)")
  ) +
  annotate("text",
           x = -Inf, y = Inf,
           label = permanova_label,
           hjust = -0.12, vjust = 1.2,
           size = 4.3) +
  custom_theme

##### PLOT THE ENVIRONMENTAL LOADINGS #####

loading_limit <- max(abs(loadings_df[c("PC1", "PC2")])) * 1.25

loadings_plot <- ggplot(loadings_df, aes(x = PC1, y = PC2)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "gray60") +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "gray60") +
  geom_segment(aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.20, "cm")),
               colour = "gray35", linewidth = 0.6) +
  geom_text(aes(label = variable_label),
            hjust = 0.5, vjust = -0.8,
            colour = "gray20", size = 3.5) +
  coord_cartesian(xlim = c(-loading_limit, loading_limit),
                  ylim = c(-loading_limit, loading_limit)) +
  labs(x = "PC1 loading", y = "PC2 loading") +
  custom_theme

##### COMBINE PCA AND LOADINGS PANELS #####

combined_plot <- pca_plot + loadings_plot +
  plot_layout(ncol = 2, widths = c(2.2, 1))

outdir <- "results/fig2"
tabledir <- "results/tables"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(tabledir, recursive = TRUE, showWarnings = FALSE)

ggsave(combined_plot,
       filename = file.path(outdir, "fig2c.pdf"),
       width = 22,
       height = 10,
       units = "cm")

write_csv(permanova_table,
          file.path(tabledir, "fig2c_permanova.csv"))
write_csv(betadisper_anova,
          file.path(tabledir, "fig2c_betadisper_anova.csv"))
write_csv(betadisper_perm_table,
          file.path(tabledir, "fig2c_betadisper_permutest.csv"))

cat("Wrote:", file.path(outdir, "fig2c.pdf"), "\n")
print(permanova_table)
