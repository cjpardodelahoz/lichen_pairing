# Lichen symbiont pairing

This repository reproduces the figures and tables from our paper on lichen symbiotic pairing. It uses the Supplementary Datasets and some pre-processed tables to produce PDF and CSV files of the figure panels and tabels.

## Setup

You will need [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html) to recreate the environment with all the packages and dependencies needed to run the code. Recreate the environment with:

```bash
scripts/software/setup_environment.sh
```

This creates or updates the `lichen_pairing` micromamba environment from `scripts/software/environment.yml` and installs some R/Bioconductor  packages for tree plotting.

## Directory layout

- `data/` — Supplementary workbook, preprocessed tables, RData caches, GIS assets, and placement trees.
- `scripts/figures/` — Figure and linked-table reproduction scripts.
- `scripts/tables/` — Standalone table reproduction scripts.
- `scripts/software/` — Environment manifest, R installers, and result wrappers.
- `results/` — Output figure panels and tables.

See [data/README.md](data/README.md) for preprocessed input descriptions.

## Reproduce results

Run every figure script (~10 minutes):

```bash
scripts/software/run_all_figures.sh
```

Run the standalone table script and every figure script that writes tables:

```bash
scripts/software/run_all_tables.sh
```

Individual scripts can also be run directly:

```bash
micromamba run -n lichen_pairing Rscript scripts/figures/fig1.R
micromamba run -n lichen_pairing Rscript scripts/tables/table_s5.R
```

Both wrappers require the configured `lichen_pairing` environment and are intended to be run from the repository root.