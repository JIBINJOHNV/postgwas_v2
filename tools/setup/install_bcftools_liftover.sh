#!/usr/bin/env bash
set -euo pipefail

script_directory="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=tools/setup/software_versions.env
source "$script_directory/software_versions.env"
source "$script_directory/environment_manager.sh"
POSTGWAS_SETUP_DIRECTORY="${POSTGWAS_SETUP_DIRECTORY:-$script_directory}"
source "$script_directory/recipes/bcftools.sh"

default_bcftools_version="$POSTGWAS_BCFTOOLS_VERSION"
default_score_revision="$POSTGWAS_SCORE_COMMIT"
default_bcftools_sha256="$POSTGWAS_BCFTOOLS_SHA256"
default_liftover_sha256="$POSTGWAS_LIFTOVER_SHA256"

bcftools_version="${1:-$default_bcftools_version}"
score_revision="${2:-$default_score_revision}"
bcftools_sha256="${3:-}"
liftover_sha256="${4:-}"
build_jobs="${POSTGWAS_INSTALL_JOBS:-2}"

if [[ ! "$build_jobs" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: POSTGWAS_INSTALL_JOBS must be a positive integer; found %s.\n' \
        "$build_jobs" >&2
    exit 2
fi

if [[ -z "$bcftools_sha256" ]]; then
    if [[ "$bcftools_version" != "$default_bcftools_version" ]]; then
        printf 'ERROR: provide the expected bcftools archive SHA-256 as argument 3 when overriding version %s.\n' \
            "$bcftools_version" >&2
        exit 2
    fi
    bcftools_sha256="$default_bcftools_sha256"
fi
if [[ -z "$liftover_sha256" ]]; then
    if [[ "$score_revision" != "$default_score_revision" ]]; then
        printf 'ERROR: provide the expected liftover.c SHA-256 as argument 4 when overriding score revision %s.\n' \
            "$score_revision" >&2
        exit 2
    fi
    liftover_sha256="$default_liftover_sha256"
fi

install_prefix="${CONDA_PREFIX:?Activate the target conda environment first.}"

verify_sha256() {
    local expected="$1"
    local path="$2"
    local observed
    if command -v sha256sum >/dev/null 2>&1; then
        observed="$(sha256sum "$path" | awk '{print $1}')"
    elif command -v shasum >/dev/null 2>&1; then
        observed="$(shasum -a 256 "$path" | awk '{print $1}')"
    else
        printf 'ERROR: sha256sum or shasum is required to verify downloads.\n' >&2
        exit 1
    fi
    if [[ "$observed" != "$expected" ]]; then
        printf 'ERROR: SHA-256 mismatch for %s; expected %s, observed %s.\n' \
            "$path" "$expected" "$observed" >&2
        exit 1
    fi
}


plugin_outputs=()
for plugin in "${postgwas_bcftools_plugins[@]}"; do
    plugin_outputs+=(--output "$install_prefix/libexec/bcftools/$plugin.so")
done

postgwas_component bcftools \
    --input "$script_directory/install_bcftools_liftover.sh" \
    --input "$install_prefix/conda-meta/*.json" \
    --value "$bcftools_version:$score_revision:$bcftools_sha256:$liftover_sha256" \
    --output "$install_prefix/bin/bcftools" \
    "${plugin_outputs[@]}" \
    -- build_bcftools
