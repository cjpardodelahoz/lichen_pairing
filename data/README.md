# Data inputs

This directory contains data and preprocessed inputs used by the figure and table scripts.

## Data

`SupplementaryData.xlsx` — This is the same spreadsheet published alongside the manuscript and the main data source for the code. Used through Data S1–S5 for specimen identities, local/regional interactions, site observations, and Scy copy counts.

## GIS and trees

- `gis/` — Alberta natural-region shapefile and hillshade/climate raster inputs.
- `trees/peltigera_its_placements.tree` — *Peltigera* placement tree. *Peltigera ITS sequences were placed on the multi-locus tree from [Chagnon et al. 2019](https://lutzonilab.org/wp-content/uploads/Chagnon_et_al-2019-Journal_of_Ecology.pdf) using the evolutionary placement algorithm in [T-BAS](https://guide-tbas.cifr.ncsu.edu/tbas)
- `trees/nostoc_rbclx_placement.tree` — *Nostoc rbcLX* placement tree. *Nostoc rbcLX* sequences were placed on a phylogenomic tree from [Pardo-De la Hoz et al 2025](https://lutzonilab.org/wp-content/uploads/Pardo_De_la_Hoz_et_al_2025.pdf) using the evolutionary placement algorithm in [T-BAS](https://guide-tbas.cifr.ncsu.edu/tbas).
- `trees/tbas_nostocales_asvs.tree` — *Nostoc* 16S placement tree. *Nostoc* 16S ASVs were placed on a phylogenomic tree from [Pardo-De la Hoz et al 2025](https://lutzonilab.org/wp-content/uploads/Pardo_De_la_Hoz_et_al_2025.pdf) using the evolutionary placement algorithm in [T-BAS](https://guide-tbas.cifr.ncsu.edu/tbas).

## Preprocessed tables

- `tables/peltigera_network_to_tree_tip_map.csv` — Curated network-to-ITS-placement-tree tip mapping for *Peltigera* taxa.
- `tables/its_multiscale_haplotypes.tsv` — ITS haplotype-cluster mapping used by clonality analysis.
- `tables/rbclx_multiscale_haplotypes.tsv` — *rbcLX* haplotype-cluster mapping used by clonality analysis.
- `tables/site_supplement.csv` — Supplementary climate values for selected sites.

## Intermediary data caches

Some of the analyses rely on computationally intensive simulations or MCMC sampling. In those cases, I included pre-computed caches for the scripts to run faster:

- `rdatasets/fig2_network.RData` — Precomputed *Peltigera–Nostoc* interaction matrix, module assignments, and network metrics.
- `rdatasets/gjam_output.RData` — Preprocessed joint-species GJAM model output.
- `rdatasets/phyloseq_objects_scrub.RData` — Scrubbed phyloseq site objects used for environmental and thallus detection plots.
- `rdatasets/fig4a-b_simulation_results.RDS` — Cached results from the 20,000 regional and local simulation runs used by Fig. 4a-b. The script regenerates this file if absent or incompatible.
- `rdatasets/fig4c_regional_clonality_pseudoreplicates.csv` — 1,000 regional pseudoreplicates per eligible Peltigera species used by Fig. 4c.
- `rdatasets/fig4a-b_simulation_results.RDS` — Precomputed 20,000-simulation results for the Fig. 4 regional and local expected-versus-observed analyses.
- `rdatasets/fig4c_regional_clonality_pseudoreplicates.csv` — Precomputed 1,000 regional pseudoreplicates per eligible *Peltigera* species used by Fig. 4c.

The scripts that use these caches will rerun these computationally intentsive steps if these files are not present in the repository.