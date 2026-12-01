#!/usr/bin/env bash
set -euo pipefail

repo_root="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
environment_file="$repo_root/scripts/software/environment.yml"
environment_name="${1:-lichen_pairing}"
r_setup="$repo_root/scripts/software/install_exact_r_plotting_stack.R"
micromamba_version="${MICROMAMBA_VERSION:-2.10.0}"
user_bin_dir="$HOME/.local/bin"

cd "$repo_root"

micromamba_bin="$(command -v micromamba || true)"
if [[ -z "$micromamba_bin" && -x "$user_bin_dir/micromamba" ]]; then
  micromamba_bin="$user_bin_dir/micromamba"
fi

if [[ -z "$micromamba_bin" ]]; then
  case "$(uname -s):$(uname -m)" in
    Darwin:arm64) platform="osx-arm64" ;;
    Darwin:x86_64) platform="osx-64" ;;
    Linux:x86_64) platform="linux-64" ;;
    Linux:aarch64|Linux:arm64) platform="linux-aarch64" ;;
    *)
      echo "Error: unsupported platform $(uname -s)/$(uname -m) for automatic micromamba installation." >&2
      exit 1
      ;;
  esac

  for required_command in curl tar install; do
    if ! command -v "$required_command" >/dev/null 2>&1; then
      echo "Error: '$required_command' is required to install micromamba." >&2
      exit 1
    fi
  done

  temp_dir="$(mktemp -d "${TMPDIR:-/tmp}/micromamba-install.XXXXXX")"
  trap 'rm -rf "$temp_dir"' EXIT
  archive="$temp_dir/micromamba.tar.bz2"
  download_url="https://micro.mamba.pm/api/micromamba/${platform}/${micromamba_version}"

  echo "Downloading micromamba $micromamba_version for $platform..."
  if ! curl --fail --location --silent --show-error "$download_url" --output "$archive"; then
    echo "Error: failed to download micromamba from $download_url" >&2
    exit 1
  fi
  if ! tar -xjf "$archive" -C "$temp_dir" bin/micromamba; then
    echo "Error: could not extract the micromamba archive." >&2
    exit 1
  fi

  mkdir -p "$user_bin_dir"
  install -m 0755 "$temp_dir/bin/micromamba" "$user_bin_dir/micromamba"
  micromamba_bin="$user_bin_dir/micromamba"
  installed_version="$("$micromamba_bin" --version)"
  if [[ "$installed_version" != "$micromamba_version" ]]; then
    rm -f "$micromamba_bin"
    echo "Error: expected micromamba $micromamba_version, got $installed_version." >&2
    exit 1
  fi
  echo "Installed micromamba $installed_version at $micromamba_bin"
fi

if "$micromamba_bin" env list | awk '{print $1}' | grep -Fxq "$environment_name"; then
  echo "Updating existing environment: $environment_name"
  "$micromamba_bin" update -y -n "$environment_name" -f "$environment_file"
else
  echo "Creating environment: $environment_name"
  "$micromamba_bin" create -y -n "$environment_name" -f "$environment_file"
fi

"$micromamba_bin" run -n "$environment_name" Rscript "$r_setup"

echo "Environment '$environment_name' is ready."
