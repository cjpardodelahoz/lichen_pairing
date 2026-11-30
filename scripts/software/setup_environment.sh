#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
environment_file="$repo_root/scripts/software/environment.yml"
environment_name="${1:-lichen_pairing}"
r_setup="$repo_root/scripts/software/install_exact_r_plotting_stack.R"

cd "$repo_root"

if ! command -v micromamba >/dev/null 2>&1; then
  echo "Error: micromamba is required." >&2
  exit 1
fi

if micromamba env list | awk '{print $1}' | grep -Fxq "$environment_name"; then
  echo "Updating existing environment: $environment_name"
  micromamba update -y -n "$environment_name" -f "$environment_file"
else
  echo "Creating environment: $environment_name"
  micromamba create -y -n "$environment_name" -f "$environment_file"
fi

micromamba run -n "$environment_name" Rscript "$r_setup"

echo "Environment '$environment_name' is ready."
