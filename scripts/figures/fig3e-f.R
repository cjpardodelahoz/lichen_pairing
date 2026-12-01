#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(patchwork)
})

set.seed(20260402)

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
output_pdf <- "results/fig3/fig3e-f.pdf"
output_table <- "results/tables/fig3e-f_partner_overlap.csv"

if (!file.exists(regional_file)) stop("Missing data/SupplementaryData.xlsx")
dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(output_table), recursive = TRUE, showWarnings = FALSE)

N_NULL <- 2000
FOCAL_PELTIGERA_PAIR <- c("Peltigeraleucophlebia1", "Peltigeraleucophlebia2")
FOCAL_NOSTOC_PAIR <- c("V", "XLII")

PELT_COLOR_1 <- "#7F2704"
PELT_COLOR_2 <- "#ed9342"
NOSTOC_COLOR_1 <- "#006b59"
NOSTOC_COLOR_2 <- "#8fdcc8"

##### NORMALIZE DATA S1 IDENTIFIERS #####

regional <- read_excel(regional_file, sheet = "Data S1", skip = 1) %>%
  mutate(
    dna_id = as.character(`DNA ID`),
    peltigera_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_otu = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      TRUE ~ str_remove_all(replace_na(as.character(`Nostoc OTU`), ""), "[ .]")
    ),
    nostoc_phylogroup = replace_na(as.character(`Nostoc phylogroup`), ""),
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

##### BUILD SISTER-PARTNER OPPORTUNITY MATRICES #####

make_partner_opportunities <- function(
  data_all,
  sister_kind = c("peltigera", "nostoc"),
  sister_levels
) {
  sister_kind <- match.arg(sister_kind)

  if (sister_kind == "peltigera") {
    sister_presence <- data_all %>%
      filter(peltigera_id %in% sister_levels) %>%
      distinct(site_year, sister = peltigera_id)

    partner_presence <- data_all %>%
      filter(nostoc_otu != "") %>%
      distinct(site_year, partner = nostoc_otu)

    interactions <- data_all %>%
      filter(peltigera_id %in% sister_levels, nostoc_otu != "") %>%
      distinct(site_year, sister = peltigera_id, partner = nostoc_otu) %>%
      mutate(interacted = 1L)
  } else {
    sister_presence <- data_all %>%
      filter(nostoc_phylogroup %in% sister_levels) %>%
      distinct(site_year, sister = nostoc_phylogroup)

    partner_presence <- data_all %>%
      filter(str_detect(peltigera_id, "^Peltigera")) %>%
      distinct(site_year, partner = peltigera_id)

    interactions <- data_all %>%
      filter(nostoc_phylogroup %in% sister_levels,
             str_detect(peltigera_id, "^Peltigera")) %>%
      distinct(site_year, sister = nostoc_phylogroup, partner = peltigera_id) %>%
      mutate(interacted = 1L)
  }

  # Opportunity: a sister is present at a site-year and a partner is
  # also present there. No climate rows or climate variables are involved.
  sister_presence %>%
    inner_join(partner_presence, by = "site_year", relationship = "many-to-many") %>%
    left_join(interactions, by = c("site_year", "sister", "partner")) %>%
    mutate(
      interacted = replace_na(interacted, 0L),
      sister = factor(sister, levels = sister_levels),
      partner = factor(partner)
    ) %>%
    group_by(partner) %>%
    filter(any(interacted == 1L)) %>%
    ungroup() %>%
    mutate(partner = droplevels(partner))
}

##### BINARY AND WEIGHTED JACCARD IMPLEMENTATION #####

weighted_jaccard <- function(x, y) {
  denominator <- sum(pmax(x, y), na.rm = TRUE)
  if (denominator == 0) return(NA_real_)
  sum(pmin(x, y), na.rm = TRUE) / denominator
}

partner_overlap_summary <- function(opportunity_df, sister_levels) {
  summary_tbl <- opportunity_df %>%
    group_by(partner, sister) %>%
    summarise(
      opportunities = n(),
      interactions = sum(interacted),
      interaction_binary = as.integer(sum(interacted) > 0),
      interaction_rate = mean(interacted),
      .groups = "drop"
    ) %>%
    tidyr::pivot_wider(
      names_from = sister,
      values_from = c(opportunities, interactions, interaction_binary, interaction_rate),
      values_fill = 0
    )

  binary_col_1 <- paste0("interaction_binary_", sister_levels[1])
  binary_col_2 <- paste0("interaction_binary_", sister_levels[2])
  rate_col_1 <- paste0("interaction_rate_", sister_levels[1])
  rate_col_2 <- paste0("interaction_rate_", sister_levels[2])

  for (nm in c(binary_col_1, binary_col_2, rate_col_1, rate_col_2)) {
    if (!nm %in% names(summary_tbl)) summary_tbl[[nm]] <- 0
  }

  binary_jaccard <- weighted_jaccard(
    summary_tbl[[binary_col_1]],
    summary_tbl[[binary_col_2]]
  )
  rate_jaccard <- weighted_jaccard(
    summary_tbl[[rate_col_1]],
    summary_tbl[[rate_col_2]]
  )

  list(
    summary_tbl = summary_tbl,
    binary_jaccard = binary_jaccard,
    rate_jaccard = rate_jaccard
  )
}

##### NULL TEST AND PARTNER-LEVEL BOOTSTRAP #####

run_partner_test <- function(opportunity_df, sister_levels, pair_label, n_null = N_NULL) {
  null_mod <- glm(interacted ~ sister + partner,
                  family = binomial(link = "logit"),
                  data = opportunity_df)
  full_mod <- glm(interacted ~ sister * partner,
                  family = binomial(link = "logit"),
                  data = opportunity_df)

  lrt_p <- tryCatch(
    anova(null_mod, full_mod, test = "LRT")$`Pr(>Chi)`[2],
    error = function(e) NA_real_
  )

  obs <- partner_overlap_summary(opportunity_df, sister_levels)
  p_hat <- predict(null_mod, type = "response")

  sim_binary <- numeric(n_null)
  sim_rate <- numeric(n_null)
  sim_partner_diff <- matrix(NA_real_, nrow = n_distinct(opportunity_df$partner),
                             ncol = n_null)
  partner_names <- as.character(sort(unique(opportunity_df$partner)))
  rownames(sim_partner_diff) <- partner_names

  observed_partners <- opportunity_df %>%
    group_by(partner, sister) %>%
    summarise(rate_obs = mean(interacted), .groups = "drop") %>%
    tidyr::complete(partner, sister = factor(sister_levels, levels = sister_levels),
                    fill = list(rate_obs = 0)) %>%
    tidyr::pivot_wider(names_from = sister, values_from = rate_obs,
                       values_fill = 0)

  observed_diff <- observed_partners[[sister_levels[2]]] - observed_partners[[sister_levels[1]]]

  for (b in seq_len(n_null)) {
    sim_df <- opportunity_df
    sim_df$interacted <- rbinom(nrow(sim_df), 1, p_hat)
    sim <- partner_overlap_summary(sim_df, sister_levels)
    sim_binary[b] <- sim$binary_jaccard
    sim_rate[b] <- sim$rate_jaccard

    sim_diff <- sim_df %>%
      group_by(partner, sister) %>%
      summarise(rate = mean(interacted), .groups = "drop") %>%
      tidyr::complete(partner, sister = factor(sister_levels, levels = sister_levels),
                      fill = list(rate = 0)) %>%
      tidyr::pivot_wider(names_from = sister, values_from = rate, values_fill = 0)

    idx <- match(partner_names, as.character(sim_diff$partner))
    diff_b <- sim_diff[[sister_levels[2]]] - sim_diff[[sister_levels[1]]]
    sim_partner_diff[, b] <- diff_b[idx]
  }

  p_raw <- map_dbl(seq_along(observed_diff), function(i) {
    vals <- sim_partner_diff[i, ]
    vals <- vals[!is.na(vals)]
    if (!length(vals)) return(NA_real_)
    (1 + sum(abs(vals) >= abs(observed_diff[i]))) / (1 + length(vals))
  })
  p_adj <- p.adjust(p_raw, method = "BH")

  partner_bootstrap <- tibble(
    pair = pair_label,
    partner = partner_names,
    observed_diff_sister2_minus_sister1 = observed_diff,
    p_boot_two_sided = p_raw,
    p_adj_bh_boot = p_adj,
    significant_bh_boot = p_adj < 0.05
  )

  test_tbl <- tibble(
    pair = pair_label,
    n_opportunities = nrow(opportunity_df),
    n_partners = n_distinct(opportunity_df$partner),
    observed_partner_overlap_jaccard = obs$rate_jaccard,
    observed_partner_binary_overlap_jaccard = obs$binary_jaccard,
    expected_binary_overlap_median_null = median(sim_binary, na.rm = TRUE),
    expected_binary_overlap_q025_null = quantile(sim_binary, 0.025, na.rm = TRUE),
    expected_binary_overlap_q975_null = quantile(sim_binary, 0.975, na.rm = TRUE),
    p_observed_binary_more_differentiated_than_null = mean(sim_binary <= obs$binary_jaccard, na.rm = TRUE),
    sister_partner_interaction_lrt_p = as.numeric(lrt_p)
  )

  list(test_tbl = test_tbl,
       partner_summary = obs$summary_tbl,
       partner_bootstrap = partner_bootstrap,
       null_mod = null_mod,
       opportunity_df = opportunity_df)
}

pelt_opp <- make_partner_opportunities(regional, "peltigera", FOCAL_PELTIGERA_PAIR)
nostoc_opp <- make_partner_opportunities(regional, "nostoc", FOCAL_NOSTOC_PAIR)

# Match the original script's fixed per-pair Monte Carlo seeds.
set.seed(20260403)
pelt_partner <- run_partner_test(
  pelt_opp,
  FOCAL_PELTIGERA_PAIR,
  "Peltigera leucophlebia 1 vs 2",
  n_null = N_NULL
)
set.seed(20260404)
nostoc_partner <- run_partner_test(
  nostoc_opp,
  FOCAL_NOSTOC_PAIR,
  "Nostoc V vs XLII",
  n_null = N_NULL
)

partner_tests <- bind_rows(pelt_partner$test_tbl, nostoc_partner$test_tbl)
write_csv(partner_tests, output_table)

##### PUBLICATION PLOTS #####

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.75),
  axis.text = element_text(color = "black", size = 9),
  axis.title = element_text(color = "black", size = 10),
  legend.position = "bottom",
  plot.margin = margin(5, 5, 5, 5)
)

make_partner_plot <- function(opportunity_df, sister_levels, pair_label,
                              null_mod, bootstrap_tbl, sister_colors,
                              sister_labels, partner_label_prefix = "",
                              partner_label_special_map = NULL,
                              reverse_order = TRUE) {
  partners_with_interaction <- opportunity_df %>%
    group_by(partner) %>%
    summarise(any_interaction = any(interacted == 1), .groups = "drop") %>%
    filter(any_interaction) %>%
    pull(partner)

  observed <- opportunity_df %>%
    filter(partner %in% partners_with_interaction) %>%
    group_by(partner, sister) %>%
    summarise(
      rate_obs = mean(interacted),
      interacted_binary = as.integer(sum(interacted) > 0),
      .groups = "drop"
    ) %>%
    tidyr::complete(
      partner,
      sister = factor(sister_levels, levels = sister_levels),
      fill = list(rate_obs = 0, interacted_binary = 0)
    )

  expected <- opportunity_df %>%
    filter(partner %in% partners_with_interaction) %>%
    mutate(p_null = predict(null_mod, type = "response")) %>%
    group_by(partner, sister) %>%
    summarise(rate_expected = mean(p_null), .groups = "drop") %>%
    tidyr::complete(
      partner,
      sister = factor(sister_levels, levels = sister_levels),
      fill = list(rate_expected = 0)
    )

  plot_df <- observed %>%
    left_join(expected, by = c("partner", "sister")) %>%
    mutate(delta = rate_obs - rate_expected)

  order_tbl <- plot_df %>%
    group_by(partner) %>%
    summarise(
      shared = sum(interacted_binary) == 2,
      max_abs_delta = max(abs(delta), na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(order_group = if_else(shared, 0L, 1L)) %>%
    arrange(order_group, desc(max_abs_delta), as.character(partner))

  partner_levels <- as.character(order_tbl$partner)
  if (reverse_order) partner_levels <- rev(partner_levels)

  significance <- bootstrap_tbl %>%
    transmute(partner = as.character(partner), p = p_adj_bh_boot)

  partner_label_strings <- setNames(
    map_chr(partner_levels, function(pp) {
      base <- if (!is.null(partner_label_special_map) && pp %in% names(partner_label_special_map)) {
        partner_label_special_map[[pp]]
      } else {
        paste0(partner_label_prefix, pp)
      }
      p_val <- significance$p[match(pp, significance$partner)]
      symbol <- if (is.na(p_val)) "" else if (p_val <= 0.001) "***" else
        if (p_val <= 0.01) "**" else if (p_val <= 0.05) "*" else
          if (p_val <= 0.1) "." else ""
      if (symbol == "") base else paste0(base, " (", symbol, ")")
    }),
    partner_levels
  )

  plot_df <- plot_df %>%
    mutate(partner = factor(as.character(partner), levels = partner_levels))

  partner_n_sites <- opportunity_df %>%
    distinct(partner, site_year) %>%
    count(partner, name = "partner_n_sites") %>%
    mutate(partner = factor(as.character(partner), levels = partner_levels))

  shared_tbl <- plot_df %>%
    distinct(partner, sister, interacted_binary) %>%
    tidyr::pivot_wider(names_from = sister, values_from = interacted_binary,
                       values_fill = 0)

  shared_col_names <- as.character(sister_levels)
  if (all(shared_col_names %in% names(shared_tbl))) {
    shared_tbl <- shared_tbl %>%
      mutate(shared = .data[[shared_col_names[1]]] == 1 &
                     .data[[shared_col_names[2]]] == 1)
  } else {
    shared_tbl <- shared_tbl %>% mutate(shared = FALSE)
  }

  partner_n_sites <- partner_n_sites %>%
    left_join(shared_tbl %>% select(partner, shared), by = "partner")

  delta_max <- max(abs(plot_df$delta), na.rm = TRUE)
  if (!is.finite(delta_max) || delta_max == 0) delta_max <- 0.1

  div_plot <- plot_df %>%
    ggplot(aes(x = partner, y = delta, color = sister)) +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.5) +
    geom_point(aes(shape = factor(interacted_binary, levels = c(0, 1),
                                  labels = c("Not observed", "Observed"))),
               size = 2.5, position = position_dodge(width = 0.55),
               stroke = 0.9, fill = "white") +
    coord_flip() +
    scale_x_discrete(labels = function(xx) partner_label_strings[xx]) +
    scale_y_continuous(limits = c(-delta_max, delta_max)) +
    scale_color_manual(values = setNames(sister_colors, sister_levels),
                       labels = sister_labels) +
    scale_shape_manual(values = c("Not observed" = 1, "Observed" = 16)) +
    labs(x = NULL, y = "Partner use deviation\n(obs - exp interaction rate)",
         color = "Sister", shape = "Interaction") +
    custom_theme

  bar_plot <- partner_n_sites %>%
    ggplot(aes(x = partner, y = partner_n_sites,
               fill = shared, color = shared)) +
    geom_col(width = 0.8, linewidth = 0.4) +
    coord_flip() +
    scale_x_discrete(labels = NULL) +
    scale_fill_manual(values = c("TRUE" = "gray80", "FALSE" = "transparent"), guide = "none") +
    scale_color_manual(values = c("TRUE" = "gray40", "FALSE" = "gray50"), guide = "none") +
    labs(x = NULL, y = "Partner n sites") +
    custom_theme +
    theme(panel.border = element_blank(), axis.text.y = element_blank(),
          axis.ticks.y = element_blank())

  div_plot + bar_plot + plot_layout(widths = c(4.2, 1.3))
}

pelt_plot <- make_partner_plot(
  pelt_partner$opportunity_df,
  FOCAL_PELTIGERA_PAIR,
  "Peltigera leucophlebia 1 vs 2",
  pelt_partner$null_mod,
  pelt_partner$partner_bootstrap,
  c(PELT_COLOR_1, PELT_COLOR_2),
  c("P. leucophlebia 1", "P. leucophlebia 2"),
  partner_label_prefix = "N. ",
  partner_label_special_map = c(
    "sppcomplex31a" = "N. spp. complex 3.1a"
  )
)

nostoc_plot <- make_partner_plot(
  nostoc_partner$opportunity_df,
  FOCAL_NOSTOC_PAIR,
  "Nostoc V vs XLII",
  nostoc_partner$null_mod,
  nostoc_partner$partner_bootstrap,
  c(NOSTOC_COLOR_1, NOSTOC_COLOR_2),
  c("N. phylogroup V", "N. phylogroup XLII")
)

combined_plot <- pelt_plot | nostoc_plot
combined_plot <- combined_plot + plot_annotation(tag_levels = "a")

ggsave(
  filename = output_pdf,
  plot = combined_plot,
  width = 14,
  height = 9,
  units = "in"
)

cat("Wrote partner-overlap table:", output_table, "\n")
cat("Wrote combined Fig. 3e-f plot:", output_pdf, "\n")
print(partner_tests)
