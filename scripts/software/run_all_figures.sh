#!/usr/bin/env bash
# Run every figure script in the selected micromamba environment.
# Stop on the first script failure so incomplete runs are visible to the caller.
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

# Run scripts in filename order, each with the same configured environment.
for script in scripts/figures/*.R; do
  echo "Running $script"
  "$micromamba_bin" run -n "$environment_name" Rscript "$script"
done
