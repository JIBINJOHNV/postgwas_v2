#!/usr/bin/env bash
set -euo pipefail

# Installation must not inherit modules from a sibling checkout or user site.
export PYTHONNOUSERSITE=1
unset PYTHONPATH

script_directory="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=tools/setup/environment_manager.sh
source "$script_directory/environment_manager.sh"
repository_root="$(cd "$script_directory/../.." && pwd)"
environment_file="$repository_root/environment.yml"
editable=false
update=false
all_tools=false
rebuild_tools=false
cache_directory="${POSTGWAS_DOWNLOAD_CACHE:-${XDG_CACHE_HOME:-$HOME/.cache}/postgwas/downloads}"
build_jobs="${POSTGWAS_INSTALL_JOBS:-2}"
work_directory="${TMPDIR:-$repository_root}"

usage() {
    cat <<'EOF'
Usage: bash tools/setup/install_postgwas.sh [options]

Create or explicitly update a PostGWAS environment, install this checkout and its
dependencies, and verify the installation. --all-tools also downloads and
installs the complete scientific-software stack on Apple-silicon macOS or
glibc Linux x86-64.

Options:
  --all-tools       Install all supported software into one user-facing Mamba env.
  --name NAME       Override the environment.yml environment name.
  --jobs N          Use N parallel jobs for source builds (default: 2).
  --work-directory PATH
                    Parent for temporary caches and builds; created if needed.
                    Default: TMPDIR when set, otherwise the checkout directory.
  --cache-directory PATH
                    Reuse checksum-verified downloads and built wheels here.
  --rebuild-tools   Rebuild selected native tools even when their records match.
  --editable        Install the checkout in editable development mode.
  --update          Update an existing environment, reusing verified native tools.
  -h, --help        Show this help message.

Supported hosts:
  --all-tools: Apple-silicon macOS or glibc Linux x86-64 with Mamba.
  Portable mode: macOS arm64/x86_64 or glibc-based Linux x86-64.

Scientific reference datasets, API credentials, and licensed cache data are
analysis inputs and are not installed. No separate gwas2vcf package or binary
is downloaded.
EOF
}

environment_name="$(awk '$1 == "name:" { print $2; exit }' "$environment_file")"

while (($#)); do
    case "$1" in
        --name)
            if (($# < 2)); then
                printf 'ERROR: --name requires a value.\n' >&2
                exit 2
            fi
            environment_name="$2"
            shift 2
            ;;
        --rebuild-tools)
            rebuild_tools=true
            shift
            ;;
        --cache-directory)
            if (($# < 2)) || [[ -z "$2" || "$2" == --* ]]; then
                printf 'ERROR: --cache-directory requires a directory path.\n' >&2
                exit 2
            fi
            cache_directory="$2"
            shift 2
            ;;
        --editable)
            editable=true
            shift
            ;;
        --update)
            update=true
            shift
            ;;
        --all-tools)
            all_tools=true
            shift
            ;;
        --jobs)
            if (($# < 2)); then
                printf 'ERROR: --jobs requires a value.\n' >&2
                exit 2
            fi
            build_jobs="$2"
            shift 2
            ;;
        --work-directory)
            if (($# < 2)) || [[ -z "$2" || "$2" == --* ]]; then
                printf 'ERROR: --work-directory requires a directory path.\n' >&2
                exit 2
            fi
            work_directory="$2"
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

if [[ ! "$build_jobs" =~ ^[1-9][0-9]*$ ]]; then
    printf 'ERROR: --jobs must be a positive integer; found %s.\n' \
        "$build_jobs" >&2
    exit 2
fi
if [[ ! "$environment_name" =~ ^[A-Za-z0-9._-]+$ ]] ||
   [[ "$environment_name" == "base" || "$environment_name" == "root" ]]; then
    printf 'ERROR: invalid or protected Conda environment name: %s\n' \
        "$environment_name" >&2
    exit 2
fi

host_os="$(uname -s)"
host_architecture="$(uname -m)"
case "$host_os:$host_architecture" in
    Darwin:arm64)
        if $all_tools && ! /usr/bin/arch -x86_64 /usr/bin/true; then
            printf 'ERROR: --all-tools requires Rosetta 2 for pinned Intel-only macOS tools. Install it with softwareupdate --install-rosetta and rerun.\n' >&2
            exit 1
        fi
        ;;
    Darwin:x86_64)
        if $all_tools; then
            printf 'ERROR: --all-tools supports Apple-silicon macOS and glibc Linux x86-64; found Intel macOS.\n' >&2
            exit 1
        fi
        ;;
    Linux:x86_64|Linux:amd64)
        if ldd --version 2>&1 | grep -qi musl; then
            printf 'ERROR: Alpine/musl Linux is not supported; use a glibc-based Linux host.\n' >&2
            exit 1
        fi
        ;;
    *)
        printf 'ERROR: unsupported native host %s/%s.\n' \
            "$host_os" "$host_architecture" >&2
        printf 'Supported hosts are macOS arm64/x86_64 and glibc Linux x86_64.\n' >&2
        exit 1
        ;;
esac

environment_manager=conda
if $all_tools; then
    if ! command -v mamba >/dev/null 2>&1; then
        printf 'ERROR: mamba was not found. Install and initialise Miniforge with Mamba, then rerun this command.\n' >&2
        exit 1
    fi
    if ! command -v conda >/dev/null 2>&1; then
        printf 'ERROR: conda was not found beside Mamba. Install Miniforge, then rerun this command.\n' >&2
        exit 1
    fi
    environment_manager=mamba
elif command -v mamba >/dev/null 2>&1; then
    environment_manager=mamba
elif ! command -v conda >/dev/null 2>&1; then
    printf 'ERROR: Conda was not found. Install and initialise Miniforge, then rerun this command.\n' >&2
    exit 1
fi
environment_manager_path="$(command -v "$environment_manager")"
environment_runner_path="$environment_manager_path"
if $all_tools; then
    environment_runner_path="$(command -v conda)"
fi

environment_exists=false
if "$environment_manager" run -n "$environment_name" true >/dev/null 2>&1; then
    environment_exists=true
fi

printf 'PostGWAS installation\n'
printf '  Host: %s/%s\n' "$host_os" "$host_architecture"
printf '  Environment: %s\n' "$environment_name"
printf '  Solver: %s\n' "$environment_manager"
printf '  Source-build jobs: %s\n' "$build_jobs"
if $all_tools; then
    printf '  Software coverage: complete native stack\n'
else
    printf '  Software coverage: portable stack\n'
fi

if $environment_exists && ! $update; then
    printf 'ERROR: Conda environment %s already exists.\n' "$environment_name" >&2
    printf 'Select a new environment with --name, or use --update to update this environment.\n' >&2
    exit 1
fi
if $all_tools && $update && ! $environment_exists; then
    printf 'ERROR: --update requires an existing environment: %s. Omit --update for a new installation.\n' "$environment_name" >&2
    exit 2
fi

# Keep this invocation independent of a damaged or concurrently modified shared
# cache. All isolated runtimes reuse this cache during installation. Copy files
# so post-link scripts cannot alter cached packages reused by another runtime.
if ! mkdir -p -- "$work_directory" || [[ ! -w "$work_directory" ]]; then
    printf 'ERROR: --work-directory must name a writable directory: %s\n' \
        "$work_directory" >&2
    exit 2
fi
work_directory="$(cd "$work_directory" && pwd -P)"
if ! installation_workspace="$(mktemp -d "$work_directory/.postgwas-install.XXXXXX")"; then
    printf 'ERROR: cannot create installation workspace in %s. Check free space, inodes and permissions, or select another --work-directory.\n' \
        "$work_directory" >&2
    exit 1
fi
cleanup_installation() {
    local status=$?
    rm -rf -- "$installation_workspace"
    if [[ "$status" -ne 0 ]]; then
        printf 'ERROR: PostGWAS installation did not complete. Environment %s may be partial; correct the reported failure and retry with --update, or select a new --name.\n' \
            "$environment_name" >&2
    fi
    return "$status"
}
trap cleanup_installation EXIT
export POSTGWAS_SETUP_DIRECTORY="$script_directory"
export POSTGWAS_INSTALL_UPDATE="$update"
export POSTGWAS_REBUILD_TOOLS="$rebuild_tools"
if ! mkdir -p -- "$cache_directory" || [[ ! -w "$cache_directory" ]]; then
    printf 'ERROR: --cache-directory must name a writable directory: %s\n' "$cache_directory" >&2
    exit 2
fi
export POSTGWAS_DOWNLOAD_CACHE="$(cd "$cache_directory" && pwd -P)"
export POSTGWAS_WHEEL_DIRECTORY="$POSTGWAS_DOWNLOAD_CACHE/wheels"
if command -v conda >/dev/null 2>&1; then
    setup_base="$(conda info --base)"
    if [[ -x "$setup_base/bin/python" ]]; then
        export POSTGWAS_SETUP_PYTHON="$setup_base/bin/python"
    fi
fi
export POSTGWAS_INSTALL_STATE_STAGE="$installation_workspace/receipts"
# Propagate the chosen filesystem to Python/pip, Conda launchers and all native
# build helpers, not just the package extraction cache.
export TMPDIR="$installation_workspace/tmp"
export XDG_CACHE_HOME="$installation_workspace/cache"
mkdir -p "$TMPDIR" "$XDG_CACHE_HOME"
export CONDA_PKGS_DIRS="$installation_workspace/pkgs"
export MAMBA_PKGS_DIRS="$CONDA_PKGS_DIRS"
export CONDA_ALWAYS_COPY=true MAMBA_ALWAYS_COPY=true
export CONDA_ALLOW_SOFTLINKS=false MAMBA_ALLOW_SOFTLINKS=false
export CONDA_ALWAYS_SOFTLINK=false MAMBA_ALWAYS_SOFTLINK=false
export CONDA_SAFETY_CHECKS=enabled MAMBA_SAFETY_CHECKS=enabled
resolved_environment_file="$installation_workspace/environment.yml"
postgwas_render_environment "$environment_file" "$host_os" > "$resolved_environment_file"
printf '  Build workspace: %s\n' "$installation_workspace"
printf '  Package cache: %s (isolated for this installation)\n' "$CONDA_PKGS_DIRS"

requirements_satisfied=false
if $environment_exists && [[ -x "${POSTGWAS_SETUP_PYTHON:-}" ]]; then
    target_prefix="$("$environment_runner_path" run -n "$environment_name" \
        python -I -c 'import sys; print(sys.prefix)')"
    if [[ -n "$target_prefix" ]] && "$POSTGWAS_SETUP_PYTHON" -I "$script_directory/environment_health.py" \
        --prefix "$target_prefix" --manifest "$resolved_environment_file"; then
        requirements_satisfied=true
    fi
fi
if $requirements_satisfied; then
    printf 'Main environment requirements satisfied; skipping dependency solve.\n'
elif $environment_exists; then
    postgwas_environment "$environment_manager" update \
        --name "$environment_name" \
        --file "$resolved_environment_file"
else
    postgwas_environment "$environment_manager" create \
        --name "$environment_name" \
        --file "$resolved_environment_file"
fi

# Resolve Python only after the requested environment has been activated by
# Conda/Mamba. Never fall back to a Python found on the caller's PATH.
run_target_python() {
    "$environment_runner_path" run -n "$environment_name" \
        bash -c 'exec "${CONDA_PREFIX:?Target Conda environment was not activated}/bin/python" "$@"' \
        bash "$@"
}

run_target_python -I -c '
import os
from pathlib import Path
import sys
import pip
prefix = Path(os.environ["CONDA_PREFIX"]).resolve()
if Path(sys.prefix).resolve() != prefix or not Path(pip.__file__).resolve().is_relative_to(prefix):
    raise SystemExit("ERROR: Python and pip must both belong to the selected Conda environment.")
print("  Installation Python: " + sys.executable)
'

printf 'Installing canonical Python analysis dependencies into %s\n' "$environment_name"
# Explicitly enforce the pip section even if the environment manager skipped it.
# Do not install overlapping analysis extras: polars-lts-cpu supplies polars.
run_target_python -I "$script_directory/python_runtime.py" install \
    --environment-file "$environment_file"

printf 'Checking PostGWAS Python package in %s\n' "$environment_name"
package_arguments=(package --repository-root "$repository_root" --wheel-directory "$POSTGWAS_WHEEL_DIRECTORY")
if $editable; then
    package_arguments+=(--editable)
fi
run_target_python -I "$script_directory/python_runtime.py" "${package_arguments[@]}"
# Isolated Python cannot accidentally import a checkout via the working directory.
# Check the reported failing module before beginning lengthy external builds.
run_target_python -I -m postgwas sample_sheet_generator --help >/dev/null
run_target_python -I "$script_directory/python_runtime.py" verify
POSTGWAS_INSTALL_JOBS="$build_jobs" \
    "$environment_manager" run -n "$environment_name" \
    bash "$script_directory/install_bcftools_liftover.sh"

if $all_tools; then
    # Use Conda only as the environment launcher here. Running this through
    # `mamba run` would keep a parent Mamba process alive while the child
    # installer creates its isolated Mamba runtimes, which can contend for the
    # shared package-cache lock on Linux.
    "$environment_runner_path" run --no-capture-output \
        -n "$environment_name" \
        bash "$script_directory/install_external_tools.sh" \
        --mamba "$environment_manager_path" \
        --jobs "$build_jobs"
fi

printf 'Verifying installation\n'
run_target_python -I -m pip --isolated check
if ! $all_tools; then
    # Complete installations repeat this check in the full software verifier.
    run_target_python -I "$script_directory/python_runtime.py" verify
fi
"$environment_manager" run -n "$environment_name" postgwas --help >/dev/null
"$environment_manager" run -n "$environment_name" \
    bcftools plugin -l | grep -qx liftover

portable_commands=(python Rscript bcftools tabix bedtools pigz plink scdrs)
for executable in "${portable_commands[@]}"; do
    "$environment_manager" run -n "$environment_name" \
        bash -c 'command -v "$1" >/dev/null' bash "$executable"
done

if [[ "$host_os" == "Linux" ]]; then
    linux_commands=(plink2 gcta64 bgenix)
    for executable in "${linux_commands[@]}"; do
        "$environment_manager" run -n "$environment_name" \
            bash -c 'command -v "$1" >/dev/null' bash "$executable"
    done
fi

if $all_tools; then
    "$environment_manager" run -n "$environment_name" \
        bash "$script_directory/verify_mamba_installation.sh"
fi
run_target_python -I "$script_directory/installation_state.py" commit \
    --staging "$POSTGWAS_INSTALL_STATE_STAGE"

printf '\nPostGWAS software installation completed successfully.\n'
printf 'Activate it with: conda activate %s\n' "$environment_name"
if $all_tools; then
    printf 'MAGMA, LDSC, FLaMEs, PoPS, FINEMAP, MiXeR, K-POPS, CALDERA, and supporting tools were verified.\n'
else
    printf 'This is the portable subset. Use --all-tools for the complete stack.\n'
fi
printf 'Scientific reference datasets, API credentials, and licensed cache data are not installed by this command.\n'
