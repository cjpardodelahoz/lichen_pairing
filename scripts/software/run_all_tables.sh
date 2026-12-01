#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
environment_name="${1:-lichen_pairing}"

cd "$repo_root"

scripts=(scripts/tables/table_s5.R)

for script in scripts/figures/*.R; do
  scripts+=("$script")
done

for script in "${scripts[@]}"; do
  echo "Running $script"
  micromamba run -n "$environment_name" Rscript "$script"
done
