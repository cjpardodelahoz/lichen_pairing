#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(mgcv)
  library(patchwork)
})

##### READ SUPPLEMENTARY DATA #####

regional_file <- "data/SupplementaryData.xlsx"
supplemental_site_file <- "data/tables/site_supplement.csv"
if (!file.exists(regional_file)) stop("Missing data/SupplementaryData.xlsx")
if (!file.exists(supplemental_site_file)) {
  stop("Missing data/tables/site_supplement.csv")
}

ENV_VARS <- c("MAT", "MAP", "Elevation", "proportion_conifer")

##### NORMALIZE IDENTIFIERS AND BUILD THE SPECIMEN LOOKUP #####

regional <- read_excel(regional_file, sheet = "Data S1", skip = 1) %>%
  mutate(
    dna_id = as.character(`DNA ID`),
    peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_otu = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      TRUE ~ str_remove_all(replace_na(as.character(`Nostoc OTU`), ""), "[ .]")
    ),
    site = as.character(Site),
    year = as.character(Year),
    site_number = gsub(" ", "", sub("^ABMI", "", site)),
    site_year = paste0("ABMI_", site_number, "_", year)
  ) %>%
  filter(
    str_detect(peltigera_id, "^Peltigera"),
    nostoc_otu != "",
    nostoc_otu != "NA",
    !str_detect(site_year, "SK")
  )

##### BUILD THE COMPLETE SITE-YEAR CLIMATE UNIVERSE #####

# Merge Data S2 climate records with the small set of legacy-processed site-years
# absent from Data S2. Together these reproduce the original 416-site-year universe.
primary_sites <- read_excel(regional_file, sheet = "Data S2", skip = 1) %>%
  transmute(
    site_year = SiteYear,
    MAT = suppressWarnings(as.numeric(`Mean annual temperature`)),
    MAP = suppressWarnings(as.numeric(`Mean annual precipitation`)),
    Elevation = suppressWarnings(as.numeric(Elevation)),
    proportion_conifer = suppressWarnings(as.numeric(`Conifer ratio`))
  )

supplemental_sites <- read_csv(supplemental_site_file, show_col_types = FALSE) %>%
  transmute(
    site_year = SiteYear,
    MAT = suppressWarnings(as.numeric(MAT)),
    MAP = suppressWarnings(as.numeric(MAP)),
    Elevation = suppressWarnings(as.numeric(Elevation)),
    proportion_conifer = suppressWarnings(as.numeric(proportion_conifer))
  )

sites <- bind_rows(primary_sites, supplemental_sites) %>%
  filter(!str_detect(site_year, "SK")) %>%
  drop_na(all_of(ENV_VARS)) %>%
  distinct(site_year, .keep_all = TRUE)

if (nrow(sites) != 416) {
  stop(paste0("Expected 416 site-years after merging Data S2 and supplement, found ", nrow(sites)))
}

site_year_all <- sites$site_year

FOCAL_PELTIGERA_PAIR <- c("Peltigeraleucophlebia1", "Peltigeraleucophlebia2")
FOCAL_NOSTOC_PAIR <- c("V", "XLII")

##### BUILD OCCURRENCE MATRICES AND FIT CURVES #####

make_presence_data <- function(sites_df, regional_df, pair, pair_kind) {
  if (pair_kind == "peltigera") {
    present1 <- regional_df %>%
      filter(peltigera_id == pair[1], site_year %in% site_year_all) %>%
      distinct(site_year) %>% pull(site_year)
    present2 <- regional_df %>%
      filter(peltigera_id == pair[2], site_year %in% site_year_all) %>%
      distinct(site_year) %>% pull(site_year)
    out <- sites_df %>%
      mutate(
        response1 = as.integer(site_year %in% present1),
        response2 = as.integer(site_year %in% present2)
      )
  } else {
    present1 <- regional_df %>%
      filter(nostoc_otu == pair[1], site_year %in% site_year_all) %>%
      distinct(site_year) %>% pull(site_year)
    present2 <- regional_df %>%
      filter(nostoc_otu == pair[2], site_year %in% site_year_all) %>%
      distinct(site_year) %>% pull(site_year)
    out <- sites_df %>%
      mutate(
        response1 = as.integer(site_year %in% present1),
        response2 = as.integer(site_year %in% present2)
      )
  }
  out
}

fit_occurrence_gam <- function(df, response_col) {
  mgcv::gam(
    as.formula(paste0(response_col,
      " ~ s(MAT, bs='tp', k=4) + s(MAP, bs='tp', k=4) + ",
      "s(Elevation, bs='tp', k=4) + s(proportion_conifer, bs='tp', k=4)")),
    family = binomial(link = "logit"),
    data = df,
    select = TRUE,
    method = "REML"
  )
}

predict_gradient <- function(model, env_df, env_var, var_seq) {
  other_vars <- setdiff(ENV_VARS, env_var)
  template <- env_df %>%
    select(all_of(other_vars)) %>%
    summarise(across(everything(), ~ mean(.x, na.rm = TRUE)))
  newdata <- bind_rows(replicate(length(var_seq), template, simplify = FALSE))
  newdata[[env_var]] <- var_seq
  pred <- predict(model, newdata = newdata, type = "response", se.fit = TRUE)
  tibble(var_value = var_seq, fit = pred$fit, se = pred$se.fit)
}

build_axis_test <- function(df_presence_long, species_levels, env_var) {
  vals1 <- df_presence_long %>% filter(species == species_levels[1]) %>% pull(all_of(env_var))
  vals2 <- df_presence_long %>% filter(species == species_levels[2]) %>% pull(all_of(env_var))
  if (length(vals1) == 0 || length(vals2) == 0) {
    return(tibble(env_variable = env_var, wilcox_p = NA_real_))
  }
  tibble(
    env_variable = env_var,
    wilcox_p = suppressWarnings(wilcox.test(vals1, vals2, exact = FALSE)$p.value)
  )
}

build_curve_shape_test <- function(df, env_var, species_levels, pair_label) {
  long_df <- bind_rows(
    df %>% transmute(presence = response1, species = species_levels[1], env = .data[[env_var]]),
    df %>% transmute(presence = response2, species = species_levels[2], env = .data[[env_var]])
  ) %>% mutate(species = factor(species, levels = species_levels))

  curve_p <- tryCatch({
    n_unique_env <- n_distinct(long_df$env)
    if (n_unique_env <= 3) {
      null_mod <- glm(presence ~ species + env, family = binomial(link = "logit"), data = long_df)
      full_mod <- glm(presence ~ species * env, family = binomial(link = "logit"), data = long_df)
    } else {
      spline_df <- min(3, n_unique_env - 1)
      null_mod <- glm(presence ~ species + splines::ns(env, df = spline_df),
                      family = binomial(link = "logit"), data = long_df)
      full_mod <- glm(presence ~ species * splines::ns(env, df = spline_df),
                      family = binomial(link = "logit"), data = long_df)
    }
    anova(null_mod, full_mod, test = "LRT")$`Pr(>Chi)`[2]
  }, error = function(e) {
    null_mod <- glm(presence ~ species + env, family = binomial(link = "logit"), data = long_df)
    full_mod <- glm(presence ~ species * env, family = binomial(link = "logit"), data = long_df)
    anova(null_mod, full_mod, test = "LRT")$`Pr(>Chi)`[2]
  })

  tibble(pair = pair_label, env_variable = env_var, curve_shape_lrt_p = curve_p)
}

pelt_data <- make_presence_data(sites, regional, FOCAL_PELTIGERA_PAIR, "peltigera")
nostoc_data <- make_presence_data(sites, regional, FOCAL_NOSTOC_PAIR, "nostoc")

pelt_model_1 <- fit_occurrence_gam(pelt_data, "response1")
pelt_model_2 <- fit_occurrence_gam(pelt_data, "response2")
nostoc_model_1 <- fit_occurrence_gam(nostoc_data, "response1")
nostoc_model_2 <- fit_occurrence_gam(nostoc_data, "response2")

pelt_presence_long <- bind_rows(
  pelt_data %>% filter(response1 == 1) %>% mutate(species = FOCAL_PELTIGERA_PAIR[1]),
  pelt_data %>% filter(response2 == 1) %>% mutate(species = FOCAL_PELTIGERA_PAIR[2])
) %>% select(species, all_of(ENV_VARS))

nostoc_presence_long <- bind_rows(
  nostoc_data %>% filter(response1 == 1) %>% mutate(species = FOCAL_NOSTOC_PAIR[1]),
  nostoc_data %>% filter(response2 == 1) %>% mutate(species = FOCAL_NOSTOC_PAIR[2])
) %>% select(species, all_of(ENV_VARS))

env_axis_tests <- bind_rows(
  map_dfr(ENV_VARS, ~ build_axis_test(pelt_presence_long, FOCAL_PELTIGERA_PAIR, .x)) %>%
    mutate(pair = "Peltigera leucophlebia 1 vs 2"),
  map_dfr(ENV_VARS, ~ build_axis_test(nostoc_presence_long, FOCAL_NOSTOC_PAIR, .x)) %>%
    mutate(pair = "Nostoc V vs XLII")
) %>%
  left_join(
    bind_rows(
      map_dfr(ENV_VARS, ~ build_curve_shape_test(pelt_data, .x,
        FOCAL_PELTIGERA_PAIR, "Peltigera leucophlebia 1 vs 2")),
      map_dfr(ENV_VARS, ~ build_curve_shape_test(nostoc_data, .x,
        FOCAL_NOSTOC_PAIR, "Nostoc V vs XLII"))
    ),
    by = c("pair", "env_variable")
  )

##### PREPARE PUBLICATION PLOTS #####

var_sequences <- list(
  MAT = seq(min(sites$MAT), max(sites$MAT), length.out = 120),
  MAP = seq(min(sites$MAP), max(sites$MAP), length.out = 120),
  Elevation = seq(min(sites$Elevation), max(sites$Elevation), length.out = 120),
  proportion_conifer = seq(min(sites$proportion_conifer), max(sites$proportion_conifer), length.out = 120)
)

PELT_COLOR_1 <- "#7F2704"
PELT_COLOR_2 <- "#ed9342"
NOSTOC_COLOR_1 <- "#006b59"
NOSTOC_COLOR_2 <- "#8fdcc8"

axis_labels <- c(
  MAT = "Mean annual temperature (°C)",
  MAP = "Mean annual precipitation (mm)",
  Elevation = "Elevation",
  proportion_conifer = "Conifer ratio"
)

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(color = "black", size = 10),
  axis.title = element_text(color = "black", size = 11),
  legend.position = "none",
  plot.margin = margin(5, 7, 5, 5)
)

make_curve_plot <- function(model_a, model_b, env_var, pair_label,
                            sp_labels, colors) {
  pred_a <- predict_gradient(model_a, sites, env_var, var_sequences[[env_var]])
  pred_b <- predict_gradient(model_b, sites, env_var, var_sequences[[env_var]])

  p_line <- env_axis_tests %>%
    filter(pair == pair_label, env_variable == env_var) %>%
    slice(1)

  ann <- paste0(
    "Wilcox p = ", signif(p_line$wilcox_p, 3),
    "\ncurve-shape p = ", signif(p_line$curve_shape_lrt_p, 3)
  )

  bind_rows(
    pred_a %>% mutate(species = sp_labels[1]),
    pred_b %>% mutate(species = sp_labels[2])
  ) %>%
    mutate(lo = pmax(0, fit - 1.96 * se), hi = pmin(1, fit + 1.96 * se)) %>%
    ggplot(aes(x = var_value, y = fit, color = species, fill = species)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.1) +
    annotate("label", x = Inf, y = Inf, label = ann,
             hjust = 1.02, vjust = 1.1, size = 3.2) +
    labs(x = axis_labels[[env_var]], y = "Predicted occurrence probability") +
    scale_color_manual(values = setNames(colors, sp_labels)) +
    scale_fill_manual(values = setNames(colors, sp_labels)) +
    custom_theme
}

fig3_panels <- list(
  make_curve_plot(pelt_model_1, pelt_model_2, "MAP",
                  "Peltigera leucophlebia 1 vs 2",
                  c("P. leucophlebia 1", "P. leucophlebia 2"),
                  c(PELT_COLOR_1, PELT_COLOR_2)),
  make_curve_plot(pelt_model_1, pelt_model_2, "MAT",
                  "Peltigera leucophlebia 1 vs 2",
                  c("P. leucophlebia 1", "P. leucophlebia 2"),
                  c(PELT_COLOR_1, PELT_COLOR_2)),
  make_curve_plot(nostoc_model_1, nostoc_model_2, "MAP",
                  "Nostoc V vs XLII",
                  c("Nostoc V", "Nostoc XLII"),
                  c(NOSTOC_COLOR_1, NOSTOC_COLOR_2)),
  make_curve_plot(nostoc_model_1, nostoc_model_2, "MAT",
                  "Nostoc V vs XLII",
                  c("Nostoc V", "Nostoc XLII"),
                  c(NOSTOC_COLOR_1, NOSTOC_COLOR_2))
)

figS4_panels <- list(
  make_curve_plot(pelt_model_1, pelt_model_2, "Elevation",
                  "Peltigera leucophlebia 1 vs 2",
                  c("P. leucophlebia 1", "P. leucophlebia 2"),
                  c(PELT_COLOR_1, PELT_COLOR_2)),
  make_curve_plot(pelt_model_1, pelt_model_2, "proportion_conifer",
                  "Peltigera leucophlebia 1 vs 2",
                  c("P. leucophlebia 1", "P. leucophlebia 2"),
                  c(PELT_COLOR_1, PELT_COLOR_2)),
  make_curve_plot(nostoc_model_1, nostoc_model_2, "Elevation",
                  "Nostoc V vs XLII",
                  c("Nostoc V", "Nostoc XLII"),
                  c(NOSTOC_COLOR_1, NOSTOC_COLOR_2)),
  make_curve_plot(nostoc_model_1, nostoc_model_2, "proportion_conifer",
                  "Nostoc V vs XLII",
                  c("Nostoc V", "Nostoc XLII"),
                  c(NOSTOC_COLOR_1, NOSTOC_COLOR_2))
)

fig3 <- (fig3_panels[[1]] | fig3_panels[[2]]) /
        (fig3_panels[[3]] | fig3_panels[[4]]) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 16, face = "plain"),
        plot.tag.position = c(0.02, 1.02))

figS4 <- (figS4_panels[[1]] | figS4_panels[[2]]) /
         (figS4_panels[[3]] | figS4_panels[[4]]) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 16, face = "plain"),
        plot.tag.position = c(0.02, 1.02))

out_fig3 <- "results/fig3"
out_figS4 <- "results/figS4"
out_tables <- "results/tables"
dir.create(out_fig3, recursive = TRUE, showWarnings = FALSE)
dir.create(out_figS4, recursive = TRUE, showWarnings = FALSE)
dir.create(out_tables, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(out_fig3, "fig3a-d.pdf"),
  plot = fig3,
  width = 24,
  height = 16,
  units = "cm"
)
ggsave(
  filename = file.path(out_figS4, "figS4.pdf"),
  plot = figS4,
  width = 24,
  height = 16,
  units = "cm"
)

write_csv(env_axis_tests,
          file.path(out_tables, "fig3a-d_and_s4_env_axis_tests.csv"))

cat("Wrote:", file.path(out_fig3, "fig3a-d.pdf"), "\n")
cat("Wrote:", file.path(out_figS4, "figS4.pdf"), "\n")
cat("Wrote:", file.path(out_tables, "fig3a-d_and_s4_env_axis_tests.csv"), "\n")
