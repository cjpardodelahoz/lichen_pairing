#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
})

##### READ SUPPLEMENTARY DATA #####

regional <- read_excel("data/SupplementaryData.xlsx", sheet = "Data S1", skip = 1)
sites <- read_excel("data/SupplementaryData.xlsx", sheet = "Data S2", skip = 1)

##### DERIVE REGIONAL PAIRS FROM DATA S1 #####

regional_pairs <- regional %>%
  mutate(
    peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_id = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
    ),
    site_year = paste0(str_replace_all(Site, " ", "_"), "_", Year)
  ) %>%
  filter(
    str_detect(peltigera_id, "Peltigera"),
    !is.na(nostoc_id),
    nostoc_id != "NA"
  ) %>%
  filter(!str_detect(site_year, "SK"))

##### SCORE PELTIGERA, NOSTOC, COOCCURRENCE, AND INTERACTION #####

peltigera_occurrence <- regional_pairs %>%
  distinct(peltigera_id, site_year) %>%
  mutate(Xi = 1L)

nostoc_occurrence <- regional_pairs %>%
  filter(!is.na(nostoc_id)) %>%
  distinct(nostoc_id, site_year) %>%
  mutate(Xj = 1L)

interaction_occurrence <- regional_pairs %>%
  filter(!is.na(nostoc_id)) %>%
  distinct(peltigera_id, nostoc_id, site_year) %>%
  mutate(Lij = 1L)

pairs_data <- expand_grid(
  peltigera_id = sort(unique(regional_pairs$peltigera_id)),
  nostoc_id = sort(unique(regional_pairs$nostoc_id)),
  site_year = unique(regional_pairs$site_year)
) %>%
  filter(!is.na(peltigera_id), !is.na(nostoc_id)) %>%
  left_join(peltigera_occurrence,
            by = c("peltigera_id", "site_year")) %>%
  left_join(nostoc_occurrence,
            by = c("nostoc_id", "site_year")) %>%
  left_join(interaction_occurrence,
            by = c("peltigera_id", "nostoc_id", "site_year")) %>%
  mutate(
    Xi = replace_na(Xi, 0L),
    Xj = replace_na(Xj, 0L),
    Xij = as.integer(Xi == 1 & Xj == 1),
    Lij = replace_na(Lij, 0L)
  )

##### SUMMARIZE PAIRS #####

coo_vs_inter_data <- pairs_data %>%
  group_by(peltigera_id, nostoc_id) %>%
  summarise(coo = sum(Xij), inter = sum(Lij), .groups = "drop")

##### FIT THE ENCOUNTER-RATE LINE #####

coo_vs_inter_lm <- lm(inter ~ coo, data = coo_vs_inter_data)
coo_vs_inter_lm_summary <- summary(coo_vs_inter_lm)
coo_slope <- unname(coef(coo_vs_inter_lm)["coo"])
coo_p_value <- coo_vs_inter_lm_summary$coefficients["coo", "Pr(>|t|)"]
coo_r2 <- coo_vs_inter_lm_summary$r.squared

coo_vs_inter_axis_limit <- max(c(coo_vs_inter_data$coo,
                                 coo_vs_inter_data$inter), na.rm = TRUE)

coo_vs_inter_lm_label <- paste0(
  "slope = ", signif(coo_slope, 3),
  "\np = ", signif(coo_p_value, 3),
  "\nR2 = ", signif(coo_r2, 3)
)

coo_vs_inter_pred_data <- tibble(coo = seq(0, coo_vs_inter_axis_limit, length.out = 200))
coo_vs_inter_pred <- cbind(
  coo_vs_inter_pred_data,
  as.data.frame(predict(coo_vs_inter_lm,
                        newdata = coo_vs_inter_pred_data,
                        interval = "prediction",
                        level = 0.95))
)

##### CALCULATE FORBIDDEN-LINK THRESHOLD #####

n_cooccur_pairs <- sum(coo_vs_inter_data$coo > 0)
alpha_bonferroni <- 0.05 / n_cooccur_pairs
forbidden_x_star <- ceiling(log(alpha_bonferroni) / log(1 - coo_slope))

coo_vs_inter_data <- coo_vs_inter_data %>%
  mutate(forbidden_candidate = inter == 0 & coo >= forbidden_x_star)

n_forbidden_candidates <- sum(coo_vs_inter_data$forbidden_candidate)
pct_forbidden_of_all <- round(100 * n_forbidden_candidates / nrow(coo_vs_inter_data), 1)
pct_forbidden_of_cooccur <- round(100 * n_forbidden_candidates / n_cooccur_pairs, 1)

##### PRINT MACHINE-READABLE TABLES #####

write_csv(coo_vs_inter_data,
          "data/tables/fig1c_pair_cooccurrence_interaction.csv")

forbidden_link_summary <- tibble(
  bonferroni_alpha = alpha_bonferroni,
  encounter_rate_slope = coo_slope,
  forbidden_link_threshold = forbidden_x_star,
  candidate_forbidden_links = n_forbidden_candidates,
  percent_of_all_pairs = pct_forbidden_of_all,
  percent_of_cooccurring_pairs = pct_forbidden_of_cooccur
)

write_csv(forbidden_link_summary,
          "data/tables/fig1c_forbidden_link_summary.csv")

cat("--- Forbidden links threshold (Bonferroni-corrected) ---\n")
cat("n co-occurring pairs:", n_cooccur_pairs, "\n")
cat("Bonferroni alpha:", signif(alpha_bonferroni, 4), "\n")
cat("p_hat (slope):", round(coo_slope, 4), "\n")
cat("x* (Bonferroni threshold):", forbidden_x_star, "co-occurrence sites\n")
cat("Candidate forbidden links:", n_forbidden_candidates,
    "(", pct_forbidden_of_all, "% of all pairs;",
    pct_forbidden_of_cooccur, "% of co-occurring pairs)\n")

##### PLOT CO-OCCURRENCE VS INTERACTIONS #####

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(color = "black", size = 12),
  legend.text = element_text(color = "black", size = 12),
  legend.title = element_text(color = "black", size = 12)
)

coo_vs_inter_plot <- coo_vs_inter_data %>%
  ggplot(aes(x = coo, y = inter, color = forbidden_candidate)) +
  geom_point(shape = 16, alpha = 0.6, size = 3) +
  geom_ribbon(data = coo_vs_inter_pred,
              aes(x = coo, ymin = lwr, ymax = upr),
              inherit.aes = FALSE, fill = "gray70", alpha = 0.25) +
  geom_line(data = coo_vs_inter_pred,
            aes(x = coo, y = fit),
            inherit.aes = FALSE, color = "black", linewidth = 0.7) +
  scale_color_manual(
    values = c("TRUE" = "gray70", "FALSE" = "#892b46"),
    guide = "none"
  ) +
  geom_abline(intercept = 0, slope = 1, linetype = "dotted",
              color = "black", linewidth = 0.35) +
  geom_vline(xintercept = forbidden_x_star, linetype = "dashed",
             color = "black", linewidth = 0.5) +
  annotate("text",
           x = 0.05 * coo_vs_inter_axis_limit,
           y = 0.95 * coo_vs_inter_axis_limit,
           label = coo_vs_inter_lm_label,
           hjust = 0, vjust = 1, size = 3.25, color = "black") +
  scale_x_continuous(limits = c(0, coo_vs_inter_axis_limit)) +
  scale_y_continuous(limits = c(0, coo_vs_inter_axis_limit)) +
  labs(x = "No. of sites where symbionts co-occur",
       y = "No. of sites where symbionts interact") +
  custom_theme

##### SAVE THE PANEL #####

outdir <- "results/fig1"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ggsave(
  filename = file.path(outdir, "fig1c.pdf"),
  plot = coo_vs_inter_plot,
  width = 12,
  height = 12,
  units = "cm"
)

cat("Wrote:", file.path(outdir, "fig1c.pdf"), "\n")
cat("Wrote pair table: data/tables/fig1c_pair_cooccurrence_interaction.csv\n")
cat("Wrote forbidden-link summary: data/tables/fig1c_forbidden_link_summary.csv\n")
