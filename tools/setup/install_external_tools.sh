#!/usr/bin/env bash
set -Eeuo pipefail

# Isolated runtimes must resolve only packages installed for this checkout.
export PYTHONNOUSERSITE=1
unset PYTHONPATH

script_directory="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=tools/setup/environment_manager.sh
source "$script_directory/environment_manager.sh"
repository_root="$(cd "$script_directory/../.." && pwd)"
# shellcheck source=tools/setup/software_versions.env
source "$script_directory/software_versions.env"
POSTGWAS_SETUP_DIRECTORY="${POSTGWAS_SETUP_DIRECTORY:-$script_directory}"
for recipe in "$script_directory"/recipes/*.sh; do
    source "$recipe"
done

mamba_executable=""
build_jobs="${POSTGWAS_INSTALL_JOBS:-2}"

usage() {
    cat <<'EOF'
Usage: install_external_tools.sh --mamba PATH [--jobs N]

Install checksum- or commit-verified scientific programs into the active
PostGWAS Conda prefix on Apple-silicon macOS or glibc Linux x86-64. This
script is called by install_postgwas.sh; it is not a standalone
environment creator.
EOF
}

while (($#)); do
    case "$1" in
        --mamba)
            mamba_executable="${2:-}"
            shift 2
            ;;
        --jobs)
            build_jobs="${2:-}"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            printf 'ERROR: unknown option: %s\n' "$1" >&2
            usage >&2
            exit 2
            ;;
    esac
done

if [[ -z "$mamba_executable" || ! -x "$mamba_executable" ]]; then
    printf 'ERROR: --mamba must name an executable Mamba binary.\n' >&2
    exit 2
fi
if [[ ! "$build_jobs" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: --jobs must be a positive integer; found %s.\n' \
        "$build_jobs" >&2
    exit 2
fi

install_prefix="${CONDA_PREFIX:?Run this script inside the target Conda environment.}"
host_os="$(uname -s)"
host_architecture="$(uname -m)"
case "$host_os:$host_architecture" in
    Linux:x86_64|Linux:amd64)
        ;;
    Darwin:arm64)
        /usr/bin/arch -x86_64 /usr/bin/true || {
            printf 'ERROR: Rosetta 2 is required for pinned Intel-only macOS tools.\n' >&2
            exit 1
        }
        xcrun --find clang >/dev/null || {
            printf 'ERROR: Apple Command Line Tools are required for source builds.\n' >&2
            exit 1
        }
        xcrun --find install_name_tool >/dev/null || {
            printf 'ERROR: Apple install_name_tool is required to relocate pinned Intel tool libraries.\n' >&2
            exit 1
        }
        xcrun --find codesign >/dev/null || {
            printf 'ERROR: Apple codesign is required to sign relocated Intel tool binaries.\n' >&2
            exit 1
        }
        ;;
    *)
        printf 'ERROR: the complete tool stack supports Apple-silicon macOS or glibc Linux x86-64.\n' >&2
        exit 1
        ;;
esac
if [[ "$host_os" == "Linux" ]] && ldd --version 2>&1 | grep -qi musl; then
    printf 'ERROR: Alpine/musl Linux is not supported.\n' >&2
    exit 1
fi

for executable in curl git install make cmake tar unzip python; do
    command -v "$executable" >/dev/null 2>&1 || {
        printf 'ERROR: required build command is unavailable: %s\n' \
            "$executable" >&2
        exit 1
    }
done

temporary_root="$(mktemp -d "${TMPDIR:-/tmp}/postgwas-tools.XXXXXX")"
cleanup() {
    rm -rf -- "$temporary_root"
}
trap cleanup EXIT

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

download() {
    local url="$1"
    local expected="$2"
    local destination="$3"
    postgwas_download "$expected" "$destination" curl --fail --location --silent --show-error "$url"
}

download_ghcr_blob() {
    local repository="$1"
    local sha256="$2"
    local destination="$3"
    local token
    token="$(
        curl --fail --location --silent --show-error \
            "https://ghcr.io/token?scope=repository:${repository}:pull" | \
            python -c 'import json,sys; print(json.load(sys.stdin)["token"])'
    )"
    postgwas_download "$sha256" "$destination" curl --fail --location --silent --show-error \
        --header "Authorization: Bearer $token" \
        "https://ghcr.io/v2/${repository}/blobs/sha256:${sha256}"
}

checkout_commit() {
    local repository="$1"
    local commit="$2"
    local destination="$3"
    local recursive="${4:-false}"
    mkdir -p "$destination"
    git -C "$destination" init --quiet
    git -C "$destination" remote add origin "$repository"
    git -C "$destination" fetch --quiet --depth 1 origin "$commit"
    git -C "$destination" checkout --quiet --detach FETCH_HEAD
    if [[ "$(git -C "$destination" rev-parse HEAD)" != "$commit" ]]; then
        printf 'ERROR: downloaded commit does not match %s.\n' "$commit" >&2
        exit 1
    fi
    if [[ "$recursive" == true ]]; then
        git -C "$destination" submodule update --init --recursive --depth 1
    fi
    rm -rf -- "$destination/.git"
}

create_isolated_environments() {
    local environments_root="$install_prefix/share/postgwas/environments"
    local ldsc_environment="$environments_root/ldsc"
    local enrichment_environment="$environments_root/enrichment"
    local vep_environment="$environments_root/vep"
    local intel_tools_environment="$environments_root/intel-tools"
    local mixer_environment="$environments_root/mixer"
    local environment_platform=()

    if [[ "$host_os" == "Darwin" ]]; then
        environment_platform=(--platform osx-64)
    fi

    mkdir -p "$environments_root"
    postgwas_runtime_environment "$mamba_executable" "$ldsc_environment" \
        "$script_directory/environments/ldsc.yml" ${environment_platform[@]+"${environment_platform[@]}"}
    postgwas_component ldsc \
        --input "$script_directory/install_external_tools.sh" \
        --input "$ldsc_environment/conda-meta/*.json" --value "$POSTGWAS_LDSC_COMMIT" \
        --output "$ldsc_environment/bin/ldsc.py" --output "$ldsc_environment/bin/munge_sumstats.py" \
        --output "$ldsc_environment/lib/python*/site-packages/ldscore" \
        -- install_ldsc "$ldsc_environment"
    "$mamba_executable" run --prefix "$ldsc_environment" python -m pip check
    ln -sf "$ldsc_environment/bin/ldsc.py" "$install_prefix/bin/ldsc.py"
    ln -sf \
        "$ldsc_environment/bin/munge_sumstats.py" \
        "$install_prefix/bin/munge_sumstats.py"

    postgwas_runtime_environment "$mamba_executable" "$enrichment_environment" \
        "$script_directory/environments/enrichment.yml" ${environment_platform[@]+"${environment_platform[@]}"}
    "$mamba_executable" run --prefix "$enrichment_environment" \
        python -I "$script_directory/python_runtime.py" package \
        --repository-root "$repository_root" --wheel-directory "${POSTGWAS_WHEEL_DIRECTORY:-$temporary_root/wheels}"
    "$mamba_executable" run --prefix "$enrichment_environment" python -m pip check

    local vep_manifest="$temporary_root/vep.yml"
    printf 'channels:\n  - conda-forge\n  - bioconda\n  - nodefaults\ndependencies:\n  - ensembl-vep=%s\n' \
        "$POSTGWAS_VEP_VERSION" > "$vep_manifest"
    postgwas_runtime_environment "$mamba_executable" "$vep_environment" \
        "$vep_manifest" ${environment_platform[@]+"${environment_platform[@]}"}
    install -m 0755 \
        "$script_directory/vep_wrapper.sh" \
        "$install_prefix/bin/vep"

    if [[ "$host_os" == "Darwin" ]]; then
        postgwas_runtime_environment "$mamba_executable" "$intel_tools_environment" \
            "$script_directory/environments/intel-tools-macos.yml" --platform osx-64
        postgwas_runtime_environment "$mamba_executable" "$mixer_environment" \
            "$script_directory/environments/mixer-macos.yml" --platform osx-64
        postgwas_component mixer-venn \
            --input "$script_directory/install_external_tools.sh" \
            --input "$mixer_environment/conda-meta/*.json" \
            --value "$POSTGWAS_MIXER_MATPLOTLIB_VENN_SHA256" \
            --output "$mixer_environment/lib/python*/site-packages/matplotlib_venn" \
            -- install_mixer_venn "$mixer_environment"
        "$mamba_executable" run --prefix "$mixer_environment" \
            python -m pip check
    fi

    mkdir -p "$install_prefix/etc/conda/activate.d"
    printf "export POSTGWAS_ENRICHMENT_PYTHON='%s/bin/python'\n" \
        "$enrichment_environment" \
        >"$install_prefix/etc/conda/activate.d/postgwas-enrichment.sh"
}

printf 'Installing pinned external scientific programs into %s\n' "$install_prefix"
create_isolated_environments
postgwas_component kpops-caldera \
    --input "$script_directory/install_external_tools.sh" \
    --input "$repository_root/tools/resource_preparation/prepare_kpops_caldera_resources.sh" \
    --value "$POSTGWAS_KPOPS_COMMIT:$POSTGWAS_KPOPS_SHA256:$POSTGWAS_CALDERA_COMMIT:$POSTGWAS_CALDERA_SHA256" \
    --output "$install_prefix/bin/k-pops.py" \
    --output "$install_prefix/share/postgwas/caldera" \
    -- install_kpops_and_caldera
component_inputs=(--input "$script_directory/install_external_tools.sh")
binary_outputs=(--output "$install_prefix/bin/magma" --output "$install_prefix/bin/finemap"
    --output "$install_prefix/bin/ldstore")
if [[ "$host_os" == Darwin ]]; then
    binary_outputs+=(--output "$install_prefix/share/postgwas/software/intel-tools"
        --output "$install_prefix/bin/plink2")
else
    binary_outputs+=(--output "$install_prefix/share/postgwas/software/linux-tools")
fi
postgwas_component binary-archives "${component_inputs[@]}" \
    --input "$script_directory/intel_tool_wrapper.sh" --input "$script_directory/linux_tool_wrapper.sh" \
    --value "$POSTGWAS_MAGMA_SHA256:$POSTGWAS_MAGMA_MACOS_SHA256:$POSTGWAS_FINEMAP_SHA256:$POSTGWAS_FINEMAP_MACOS_SHA256:$POSTGWAS_LDSTORE_SHA256:$POSTGWAS_LDSTORE_MACOS_SHA256:$POSTGWAS_GCC10_MACOS_SHA256:$POSTGWAS_PLINK2_MACOS_SHA256" \
    --value "$POSTGWAS_MAGMA_VERSION:$POSTGWAS_FINEMAP_VERSION:$POSTGWAS_LDSTORE_VERSION:$POSTGWAS_GCC10_MACOS_PREFIX:$POSTGWAS_GCC10_MACOS_LIBRARY_SUBDIRECTORY:$POSTGWAS_PLINK2_MACOS_VERSION" \
    "${binary_outputs[@]}" -- install_binary_archives
if [[ "$host_os" == Darwin ]]; then
    postgwas_component gcta "${component_inputs[@]}" \
        --input "$script_directory/environments/gcta-macos.yml" \
        --value "$POSTGWAS_GCTA_COMMIT" \
        --output "$install_prefix/bin/gcta64" \
        --output "$install_prefix/share/postgwas/environments/gcta/conda-meta/*.json" \
        -- install_gcta_macos
    postgwas_component bgenix "${component_inputs[@]}" \
        --input "$install_prefix/conda-meta/*.json" --value "$POSTGWAS_BGENIX_SOURCE_SHA256" \
        --output "$install_prefix/bin/bgenix" -- install_bgenix_macos
fi
mixer_inputs=(--input "$install_prefix/conda-meta/*.json")
if [[ "$host_os" == Darwin ]]; then
    mixer_inputs+=(--input "$install_prefix/share/postgwas/environments/mixer/conda-meta/*.json")
fi
postgwas_component mixer "${component_inputs[@]}" "${mixer_inputs[@]}" \
    --input "$script_directory/mixer_wrapper.py" \
    --value "$POSTGWAS_MIXER_COMMIT:$POSTGWAS_MIXER_BOOST_SHA256" \
    --output "$install_prefix/share/postgwas/mixer" \
    --output "$install_prefix/bin/mixer.py" --output "$install_prefix/bin/mixer_figures.py" \
    --output "$install_prefix/bin/mixer_dev.py" \
    -- install_mixer
trait_installer="$script_directory/install_trait_architecture.sh"
postgwas_component trait-architecture "${component_inputs[@]}" \
    --input "$trait_installer" --input "$install_prefix/conda-meta/*.json" \
    --value "$POSTGWAS_HDL_COMMIT:$POSTGWAS_LDAK_COMMIT:$POSTGWAS_LDAK_VERSION:$POSTGWAS_GCTB_COMMIT:$POSTGWAS_EIGEN_VERSION:$POSTGWAS_EIGEN_SHA256" \
    --output "$install_prefix/bin/ldak" --output "$install_prefix/bin/gctb" \
    --output "$("$install_prefix/bin/R" RHOME)/library/HDL" \
    -- env POSTGWAS_TRAIT_BUILD_JOBS="$build_jobs" bash "$trait_installer" --default-runtime "$install_prefix"
printf 'Installed external scientific programs successfully.\n'
