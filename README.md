# Lichen symbiont pairing

This repository reproduces the figures and tables from our paper on lichen symbiotic pairing. It uses the Supplementary Datasets and some pre-processed tables to produce PDF and CSV files of the figure panels and tabels.

## Setup

Recreate the environment with the required packages and dependencies  from the repository root:

```bash
scripts/software/setup_environment.sh
```

This requires [micromamba](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html). If it is not found, it downloads micromamba 2.10.0 for supported macOS or Linux architectures and installs it under `~/.local/bin`. It then creates or updates the `lichen_pairing` environment from `scripts/software/environment.yml` and installs the pinned R/Bioconductor tree-plotting packages.

The script does not edit shell startup files. The repository wrappers find the user-local installation automatically. To use `micromamba` directly in the current terminal after it was installed, run:

```bash
export PATH="$HOME/.local/bin:$PATH"
```

To select a different micromamba release during setup, set `MICROMAMBA_VERSION`, for example `MICROMAMBA_VERSION=2.10.0 scripts/software/setup_environment.sh`. Manual installation instructions are available in the [official micromamba guide](https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html).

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