#!/usr/bin/env Rscript

##### LOAD REQUIRED LIBRARIES #####

suppressPackageStartupMessages({
  library(readxl)
  library(tidyverse)
  library(bipartite)
})

##### LOAD OR REBUILD THE SHARED NETWORK CACHE #####

cache_file <- "data/rdatasets/fig2_network.RData"
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)

if (file.exists(cache_file)) {
  # Use the trimmed precomputed assets to avoid the intensive null analyses.
  load(cache_file)
  cat("Using precomputed Fig. 2 network cache:", cache_file, "\n")
} else {
  cat("Cache not found; rebuilding network and metrics from Data S1...\n")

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

  # Count specimens for each Peltigera–Nostoc pair and reshape to a matrix.
  abmi_matrix_peltigera <- regional_pairs %>%
    count(nostoc_id, peltigera_id) %>%
    pivot_wider(names_from = peltigera_id, values_from = n, values_fill = 0) %>%
    column_to_rownames("nostoc_id") %>%
    as.matrix() %>%
    t()

  ##### DETECT PELTIGERA AND NOSTOC MODULES #####

  # Seed module detection to make the workbook-only fallback reproducible.
  set.seed(12345)
  peltigera_modules <- bipartite::metaComputeModules(
    abmi_matrix_peltigera, N = 5, method = "Beckett"
  )
  partitions <- bipartite::module2constraints(peltigera_modules)
  row_parts <- partitions[seq_len(nrow(abmi_matrix_peltigera))]
  col_parts <- partitions[(nrow(abmi_matrix_peltigera) + 1):(nrow(abmi_matrix_peltigera) + ncol(abmi_matrix_peltigera))]

  # Store module assignments separately for Peltigera and Nostoc taxa.
  peltigera_module_assignments <- tibble(
    mycobiont_molecular_id = rownames(abmi_matrix_peltigera),
    module = row_parts
  )
  nostoc_module_assignments <- tibble(
    nostoc_otu = colnames(abmi_matrix_peltigera),
    module = col_parts
  )

  ##### QUANTIFY NETWORK MODULARITY AND WNODA #####

  # Reproduce the original null-model analyses when the cache is absent.
  quantify_network_topology <- function(interaction_matrix) {
    set.seed(12345)

    # Vaznull null matrices and their modularity values.
    free_null_matrices <- bipartite::nullmodel(interaction_matrix, method = "vaznull", N = 999)
    free_null_modularity <- vapply(free_null_matrices, function(x) {
      bipartite::metaComputeModules(x, method = "Beckett")@likelihood
    }, numeric(1))

    # Observed modularity and associated partitions.
    set.seed(12345)
    observed_modularity <- bipartite::metaComputeModules(
      interaction_matrix, N = 5, method = "Beckett"
    )
    observed_modularity_value <- observed_modularity@likelihood

    expected_modularity <- mean(free_null_modularity)
    z_modularity <- (observed_modularity_value - expected_modularity) / sd(free_null_modularity)
    p_modularity <- 1 / rank(c(observed_modularity_value, free_null_modularity))[1]

    module_partitions <- bipartite::module2constraints(observed_modularity)
    row_partitions <- module_partitions[seq_len(nrow(interaction_matrix))]
    col_partitions <- module_partitions[(nrow(interaction_matrix) + 1):(nrow(interaction_matrix) + ncol(interaction_matrix))]

    # Observed weighted nestedness within and between modules.
    observed_nestedness <- bipartite::nest.smdm(
      interaction_matrix, constraints = module_partitions,
      weighted = TRUE, decreasing = "abund"
    )

    # Module-constrained equiprobable and proportional null matrices.
    equiprobable_null_matrices <- bipartite::restrictednull(
      interaction_matrix, Prior.Pij = "equiprobable", conditional.level = "modules",
      R.partitions = row_partitions, C.partitions = col_partitions, N = 999
    )
    proportional_null_matrices <- bipartite::restrictednull(
      interaction_matrix, Prior.Pij = "degreeprob", conditional.level = "modules",
      R.partitions = row_partitions, C.partitions = col_partitions, N = 999
    )

    # Recompute module partitions for each set of restricted null matrices.
    equiprobable_modularity <- lapply(equiprobable_null_matrices, function(x) {
      bipartite::metaComputeModules(x, method = "Beckett")
    })
    proportional_modularity <- lapply(proportional_null_matrices, function(x) {
      bipartite::metaComputeModules(x, method = "Beckett")
    })

    equiprobable_partitions <- lapply(equiprobable_modularity, bipartite::module2constraints)
    proportional_partitions <- lapply(proportional_modularity, bipartite::module2constraints)

    # WNODA estimates for each restricted null realization.
    equiprobable_nestedness <- mapply(function(x, y) {
      bipartite::nest.smdm(x, constraints = y, weighted = TRUE, decreasing = "abund")
    }, equiprobable_null_matrices, equiprobable_partitions, SIMPLIFY = FALSE)
    proportional_nestedness <- mapply(function(x, y) {
      bipartite::nest.smdm(x, constraints = y, weighted = TRUE, decreasing = "abund")
    }, proportional_null_matrices, proportional_partitions, SIMPLIFY = FALSE)

    sm_equip <- vapply(equiprobable_nestedness, function(x) x$WNODA_SM_matrix, numeric(1))
    dm_equip <- vapply(equiprobable_nestedness, function(x) x$WNODA_DM_matrix, numeric(1))

    sm_proportional <- vapply(proportional_nestedness, function(x) x$WNODA_SM_matrix, numeric(1))
    dm_proportional <- vapply(proportional_nestedness, function(x) x$WNODA_DM_matrix, numeric(1))

    observed_sm <- observed_nestedness$WNODA_SM_matrix
    observed_dm <- observed_nestedness$WNODA_DM_matrix

    # Collect observed, expected, z-score, and p-value columns.
    tibble(
      network = "peltigera",
      observed_modularity = observed_modularity_value,
      expected_modularity = expected_modularity,
      z_score_modularity = z_modularity,
      p_modularity = p_modularity,
      observed_wnoda_full = observed_nestedness$WNODAmatrix,
      observed_wnoda_sm = observed_sm,
      observed_wnoda_dm = observed_dm,
      expected_wnoda_sm_equiprobable = mean(sm_equip),
      expected_wnoda_dm_equiprobable = mean(dm_equip),
      expected_wnoda_sm_proportional = mean(sm_proportional),
      expected_wnoda_dm_proportional = mean(dm_proportional),
      z_score_wnoda_sm_equiprobable = (observed_sm - mean(sm_equip)) / sd(sm_equip),
      z_score_wnoda_dm_equiprobable = (observed_dm - mean(dm_equip)) / sd(dm_equip),
      z_score_wnoda_sm_proportional = (observed_sm - mean(sm_proportional)) / sd(sm_proportional),
      z_score_wnoda_dm_proportional = (observed_dm - mean(dm_proportional)) / sd(dm_proportional),
      p_value_wnoda_sm_equiprobable = 1 / rank(c(observed_sm, sm_equip))[1],
      p_value_wnoda_dm_equiprobable = 1 / rank(c(observed_dm, dm_equip))[1],
      p_value_wnoda_sm_proportional = 1 / rank(c(observed_sm, sm_proportional))[1],
      p_value_wnoda_dm_proportional = 1 / rank(c(observed_dm, dm_proportional))[1]
    )
  }

  peltigera_network_metrics <- quantify_network_topology(abmi_matrix_peltigera)

  ##### SAVE THE SHARED NETWORK CACHE #####

  dir.create(dirname(cache_file), recursive = TRUE, showWarnings = FALSE)
  save(abmi_matrix_peltigera, peltigera_module_assignments,
       nostoc_module_assignments, peltigera_network_metrics,
       file = cache_file, compress = "xz")
}

##### PRINT TABLE S5 #####

m <- peltigera_network_metrics

# Format the published modularity and within/between-module nestedness metrics.
table_s5 <- tibble(
  Metric = c("Modularity (Q)", "WNODA$_{sm}$", "WNODA$_{dm}$"),
  Observed = c(m$observed_modularity, m$observed_wnoda_sm, m$observed_wnoda_dm),
  Expected_Z = c(m$expected_modularity,
                 m$expected_wnoda_sm_equiprobable,
                 m$expected_wnoda_dm_equiprobable),
  Z_score = c(m$z_score_modularity,
              m$z_score_wnoda_sm_equiprobable,
              m$z_score_wnoda_dm_equiprobable),
  P_value = c(m$p_value_modularity,
              m$p_value_wnoda_sm_equiprobable,
              m$p_value_wnoda_dm_equiprobable)
)

write_csv(table_s5, "results/tables/table_s5_network_metrics.csv")
print(table_s5)
cat("Wrote: results/tables/table_s5_network_metrics.csv\n")
