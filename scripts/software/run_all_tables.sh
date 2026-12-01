#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
environment_name="${1:-lichen_pairing}"

cd "$repo_root"

micromamba_bin="$(command -v micromamba || true)"
if [[ -z "$micromamba_bin" && -x "$HOME/.local/bin/micromamba" ]]; then
  micromamba_bin="$HOME/.local/bin/micromamba"
fi
if [[ -z "$micromamba_bin" ]]; then
  echo "Error: micromamba not found. Run scripts/software/setup_environment.sh first." >&2
  exit 1
fi

scripts=(scripts/tables/table_s5.R)

for script in scripts/figures/*.R; do
  scripts+=("$script")
done

for script in "${scripts[@]}"; do
  echo "Running $script"
  "$micromamba_bin" run -n "$environment_name" Rscript "$script"
done
