#!/usr/bin/env bash
# Run the standalone table script and figure scripts that emit tables.
# Stop on the first failure instead of leaving a partially updated result set.
set -euo pipefail

# Resolve the repository root relative to this wrapper, not the caller's cwd.
repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
# Optional first argument overrides the default environment name.
environment_name="${1:-lichen_pairing}"

cd "$repo_root"

# Match the bootstrap's lookup order, including its user-local install path.
micromamba_bin="$(command -v micromamba || true)"
if [[ -z "$micromamba_bin" && -x "$HOME/.local/bin/micromamba" ]]; then
  micromamba_bin="$HOME/.local/bin/micromamba"
fi
if [[ -z "$micromamba_bin" ]]; then
  echo "Error: micromamba not found. Run scripts/software/setup_environment.sh first." >&2
  exit 1
fi

# Run the standalone network table first, then figure scripts that also write tables.
scripts=(scripts/tables/table_s5.R)

for script in scripts/figures/*.R; do
  scripts+=("$script")
done

# Each R process runs in the selected environment from the repository root.
for script in "${scripts[@]}"; do
  echo "Running $script"
  "$micromamba_bin" run -n "$environment_name" Rscript "$script"
done
