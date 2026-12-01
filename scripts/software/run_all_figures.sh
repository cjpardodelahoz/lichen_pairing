#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
environment_name="${1:-lichen_pairing}"

cd "$repo_root"

for script in scripts/figures/*.R; do
  echo "Running $script"
  micromamba run -n "$environment_name" Rscript "$script"
done
