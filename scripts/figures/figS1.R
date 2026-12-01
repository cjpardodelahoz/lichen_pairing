#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(tidyverse)
  library(readxl)
  library(ggnewscale)
})

##### INPUTS AND OUTPUTS #####

regional_file <- "data/SupplementaryData.xlsx"
output_pdf <- "results/figS1/figS1.pdf"
output_table <- "results/tables/tableS4.csv"

if (!file.exists(regional_file)) stop("Missing data/SupplementaryData.xlsx")

dir.create(dirname(output_pdf), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(output_table), recursive = TRUE, showWarnings = FALSE)

##### MODEL DEFINITIONS #####

# C1: Pair-level co-occurrence probability independent of environment.
C1 <- function(data, selection = FALSE) {
  with(as.list(data), {
    model <- list(ij = glm(Xij ~ 1, family = "binomial"))
    if (selection) return(list(ij = step(model$ij, trace = 0)))
    model
  })
}

# C2: Co-occurrence probability with all four environmental covariates.
C2 <- function(data, Enames, selection = FALSE) {
  with(as.list(data), {
    formula <- as.formula(paste("Xij ~", paste(Enames, collapse = " + ")))
    model <- list(ij = glm(formula, family = "binomial", data = E))
    if (selection) return(list(ij = step(model$ij, trace = 0)))
    model
  })
}

# L1: Interaction probability conditional on co-occurrence, independent of environment.
L1 <- function(data, selection = FALSE) {
  with(as.list(data), {
    model <- glm(Lij[Xij == 1] ~ 1, family = "binomial")
    if (selection) return(step(model, trace = 0))
    model
  })
}

# L0: Interaction probability independent of co-occurrence and environment.
L0 <- function(data, selection = FALSE) {
  with(as.list(data), {
    Lij_trick <- if (sum(Lij) > 0) rep(1, length(Lij)) else rep(0, length(Lij))
    model <- glm(Lij_trick ~ 1, family = "binomial")
    if (selection) return(step(model, trace = 0))
    model
  })
}

# L2: Interaction probability conditional on co-occurrence and environment.
L2 <- function(data, Enames, selection = FALSE) {
  with(as.list(data), {
    subLij <- Lij[Xij == 1]
    subE <- E[Xij == 1, , drop = FALSE]

    valid_vars <- Enames[!sapply(Enames, function(var) {
      if (is.factor(subE[[var]]) || is.character(subE[[var]])) {
        length(unique(subE[[var]])) <= 1
      } else {
        FALSE
      }
    })]

    subE <- subE[, valid_vars, drop = FALSE]
    formula <- as.formula(paste("subLij ~", paste(valid_vars, collapse = " + ")))
    model <- glm(formula, family = "binomial", data = subE)
    if (selection) return(step(model, trace = 0, direction = "forward"))
    model
  })
}

fit_models_explicit <- function(data, Enames, funC, funL, c_env, l_env) {
  if (sum(data$Xij) == 0) {
    modelC <- NULL
    modelL <- NULL
  } else {
    modelC <- if (c_env) funC(data, Enames, FALSE) else funC(data, FALSE)
    modelL <- if (l_env) funL(data, Enames, FALSE) else funL(data, FALSE)
  }
  list(i = as.character(data$IDi[1]), j = as.character(data$IDj[1]),
       modelC = modelC, modelL = modelL)
}

get_probs <- function(model_list, newE) {
  modelC <- model_list$modelC
  modelL <- model_list$modelL
  if (is.null(modelC)) return(list(PXij = NA_real_, PLij = NA_real_, PLijXij = NA_real_))

  if (is.null(modelC$ij)) {
    PXij <- predict(modelC$i, type = "response", newdata = newE) *
      predict(modelC$j, type = "response", newdata = newE)
  } else {
    PXij <- predict(modelC$ij, type = "response", newdata = newE)
  }

  PLij <- predict(modelL, type = "response", newdata = newE)
  list(PXij = PXij, PLij = PLij, PLijXij = PXij * PLij)
}

get_LL <- function(model_list, data) {
  modelC <- model_list$modelC
  modelL <- model_list$modelL
  if (is.null(modelC)) return(c(0, 0))

  nparsXij <- if (is.null(modelC$ij)) {
    length(modelC$i$coefficients) * 2
  } else {
    length(modelC$ij$coefficients)
  }
  npars <- nparsXij + length(modelL$coefficients)

  probs <- get_probs(model_list, data$E)
  PLijXij <- probs$PXij * probs$PLij

  LL <- numeric(length(data$Xij))
  positive <- data$Lij == 1
  LL[positive] <- suppressWarnings(log(PLijXij[positive]))
  LL[!positive] <- suppressWarnings(log1p(-PLijXij[!positive]))
  c(sum(LL), npars)
}

##### READ DATA S1/S2 AND BUILD THE PAIR DATA #####

regional <- read_excel(regional_file, sheet = "Data S1", skip = 1)

site <- read_excel(regional_file, sheet = "Data S2", skip = 1) %>%
  transmute(
    site_year = as.character(SiteYear),
    MAT = suppressWarnings(as.numeric(`Mean annual temperature`)),
    MAP = suppressWarnings(as.numeric(`Mean annual precipitation`)),
    Elevation = suppressWarnings(as.numeric(Elevation)),
    proportion_conifer = suppressWarnings(as.numeric(`Conifer ratio`))
  ) %>%
  distinct(site_year, .keep_all = TRUE)

abmi <- regional %>%
  transmute(
    dna_id = as.character(`DNA ID`),
    mycobiont_molecular_id = str_remove_all(`Peltigera species`, "[ .]"),
    nostoc_otu = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
    ),
    site_year = paste0(
      "ABMI_",
      str_remove_all(as.character(Site), "^ABMI | "),
      "_",
      as.character(Year)
    )
  ) %>%
  filter(
    str_detect(mycobiont_molecular_id, "^Peltigera"),
    !is.na(nostoc_otu), nostoc_otu != "NA",
    !str_detect(site_year, "SK")
  )

mycobiont_occurrence <- paste0(abmi$mycobiont_molecular_id, abmi$site_year)
nostoc_occurrence <- paste0(abmi$nostoc_otu, abmi$site_year)
interaction_occurrence <- paste0(abmi$mycobiont_molecular_id, abmi$nostoc_otu, abmi$site_year)

complete_site_years <- site$site_year[complete.cases(site[, c("MAT", "MAP", "Elevation", "proportion_conifer")])]
climate_site_years <- unique(abmi$site_year[abmi$site_year %in% complete_site_years])

pairs_data <- expand_grid(
  IDi = unique(abmi$mycobiont_molecular_id),
  IDj = unique(abmi$nostoc_otu),
  site_year = climate_site_years
) %>%
  mutate(
    Xi = if_else(paste0(IDi, site_year) %in% mycobiont_occurrence, 1L, 0L),
    Xj = if_else(paste0(IDj, site_year) %in% nostoc_occurrence, 1L, 0L),
    Xij = if_else(Xi == 1 & Xj == 1, 1L, 0L),
    Lij = if_else(paste0(IDi, IDj, site_year) %in% interaction_occurrence, 1L, 0L)
  ) %>%
  filter(str_detect(IDi, "^Peltigera"))

pairs_cooccur <- pairs_data %>%
  group_by(IDi, IDj) %>%
  filter(sum(Xij) > 10) %>%
  ungroup()

# Environment block aligned to every pair x site row.
edata <- pairs_cooccur %>%
  select(site_year) %>%
  left_join(site, by = "site_year") %>%
  select(MAT, MAP, Elevation, proportion_conifer)

Enames <- c("MAT", "MAP", "Elevation", "proportion_conifer")
DF <- as.data.frame(pairs_cooccur)
DF$E <- as.data.frame(edata)
DF_split <- split(DF, as.factor(paste(DF$IDi, DF$IDj)))

##### FIT THE THREE REQUIRED MODELS #####

fit_result <- bind_rows(lapply(seq_along(DF_split), function(pair_index) {
  data <- DF_split[[pair_index]]

  c1l1 <- fit_models_explicit(data, Enames, C1, L0, FALSE, FALSE)
  c2l1 <- fit_models_explicit(data, Enames, C2, L1, TRUE, FALSE)
  c2l2 <- fit_models_explicit(data, Enames, C2, L2, TRUE, TRUE)

  ll_c1l1 <- get_LL(c1l1, data)
  ll_c2l1 <- get_LL(c2l1, data)
  ll_c2l2 <- get_LL(c2l2, data)

  LL <- c(ll_c1l1[1], ll_c2l1[1], ll_c2l2[1])
  npars <- c(ll_c1l1[2], ll_c2l1[2], ll_c2l2[2])
  tibble(
    LL = LL,
    npars = npars,
    AIC = -2 * LL + 2 * npars,
    model = c("C1L1", "C2L1", "C2L2"),
    mycobiont = c1l1$i,
    nostoc = c1l1$j
  )
}))

full_fit_summary <- fit_result %>%
  group_by(model) %>%
  summarise(LL = sum(LL), npars = sum(npars), AIC = -2 * LL + 2 * npars, .groups = "drop") %>%
  mutate(model = factor(model, levels = c("C1L1", "C2L1", "C2L2"))) %>%
  arrange(model)

write_csv(full_fit_summary, output_table)

##### DELTA AIC FIGURE #####

pairs_cooccur_20 <- pairs_data %>%
  group_by(IDi, IDj) %>%
  filter(sum(Xij) > 20, sum(Lij) > 1) %>%
  ungroup() %>%
  distinct(IDi, IDj)

pairs_cooccur_summary <- pairs_cooccur %>%
  group_by(IDi, IDj) %>%
  summarise(cooccurring_sites = sum(Xij), .groups = "drop")

module_letter_to_number <- c("A" = "1", "B" = "5", "C" = "2", "D" = "4", "E" = "3", "F" = "6")

pelt_modules <- regional %>%
  transmute(
    mycobiont_molecular_id = str_remove_all(`Peltigera species`, "[ .]"),
    module = as.character(unname(module_letter_to_number[as.character(`Peltigera module`)]))
  ) %>%
  distinct(mycobiont_molecular_id, module) %>%
  mutate(module = factor(module))

nos_modules <- regional %>%
  transmute(
    nostoc_otu = case_when(
      `Nostoc OTU` == "XIII.XLIII" ~ "XIII.XLIII",
      `Nostoc OTU` == "XVI.XVIII" ~ "XVI.XVIII",
      TRUE ~ str_remove_all(`Nostoc OTU`, "[ .]")
    ),
    module = as.character(unname(module_letter_to_number[as.character(`Nostoc module`)]))
  ) %>%
  distinct(nostoc_otu, module) %>%
  mutate(module = factor(module))

delta_aic <- fit_result %>%
  filter(model %in% c("C2L1", "C2L2")) %>%
  select(mycobiont, nostoc, model, AIC) %>%
  pivot_wider(names_from = model, values_from = AIC) %>%
  mutate(delta_aic = C2L2 - C2L1) %>%
  right_join(pairs_cooccur_20, by = c("mycobiont" = "IDi", "nostoc" = "IDj")) %>%
  left_join(pairs_cooccur_summary, by = c("mycobiont" = "IDi", "nostoc" = "IDj")) %>%
  left_join(pelt_modules, by = c("mycobiont" = "mycobiont_molecular_id")) %>%
  left_join(nos_modules, by = c("nostoc" = "nostoc_otu"), suffix = c(".pelt", ".nostoc"))

pair_order <- delta_aic %>%
  arrange(desc(mycobiont), desc(nostoc)) %>%
  mutate(pair = paste(mycobiont, nostoc)) %>%
  pull(pair)

module_colors <- c("1" = "#8a708a", "2" = "#7e937b", "3" = "#3277b0",
                   "4" = "#be8551", "5" = "gray70", "6" = "gray20")

delta_range <- range(delta_aic$delta_aic, na.rm = TRUE)
delta_ymin <- delta_range[1] - 0.30 * diff(delta_range)
delta_ymax <- delta_range[2] + 0.10 * diff(delta_range)
module_y1 <- delta_range[1] - 0.12 * diff(delta_range)
module_y2 <- delta_range[1] - 0.20 * diff(delta_range)

custom_theme <- theme(
  panel.grid = element_blank(),
  panel.background = element_blank(),
  panel.border = element_blank(),
  axis.text = element_text(color = "black", size = 7),
  legend.text = element_text(color = "black", size = 7),
  legend.title = element_text(color = "black", size = 7)
)

plot_df <- delta_aic %>%
  arrange(desc(mycobiont), desc(nostoc)) %>%
  mutate(pair_with_n = factor(
    paste0(mycobiont, " ", nostoc, " (n = ", cooccurring_sites, ")"),
    levels = paste0(mycobiont, " ", nostoc, " (n = ", cooccurring_sites, ")")
  ))

p <- plot_df %>%
  ggplot(aes(x = pair_with_n, y = delta_aic, fill = delta_aic > 0)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c("TRUE" = "#c7d19f", "FALSE" = "#aaa58d"), guide = "none") +
  labs(x = NULL, y = "\u0394AIC (C2L2 - C2L1)") +
  new_scale_color() +
  geom_point(aes(y = module_y1, color = module.pelt), alpha = 0.85, shape = 17, size = 1.9) +
  scale_color_manual(values = module_colors, na.value = "gray80", guide = "none") +
  new_scale_color() +
  geom_point(aes(y = module_y2, color = module.nostoc), alpha = 0.85, shape = 16, size = 1.9) +
  scale_color_manual(values = module_colors, na.value = "gray80", guide = "none") +
  scale_y_continuous(limits = c(delta_ymin, delta_ymax)) +
  coord_flip() +
  custom_theme

ggsave(
  filename = output_pdf,
  plot = p,
  width = 12,
  height = 12,
  units = "cm"
)

cat("Wrote:", output_pdf, "\n")
cat("Wrote:", output_table, "\n")
print(full_fit_summary)
