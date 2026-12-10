#!/usr/bin/env bash
set -euo pipefail

default_runtime=false
if [[ ${1:-} == --default-runtime ]]; then
    default_runtime=true
    shift
fi
if [[ $# != 1 ]]; then
    echo "Usage: bash $0 [--default-runtime] INSTALL_PREFIX" >&2
    exit 2
fi
prefix="$1"
script_directory=$(cd -- "$(dirname -- "$0")" && pwd)
source "$script_directory/software_versions.env"
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
mkdir -p "$prefix/bin"
prefix=$(cd -- "$prefix" && pwd)
boost_headers=${BOOST_LIB:-$prefix/include}
if [[ ! -f "$boost_headers/boost/format.hpp" ]]; then
    printf 'ERROR: Boost headers are missing under %s. Install libboost-headers in the target runtime.\n' "$boost_headers" >&2
    exit 2
fi
if $default_runtime; then
    r_library="$("$prefix/bin/R" RHOME)/library"
    r_command="$prefix/bin/R"
    rscript="$prefix/bin/Rscript"
else
    r_library="$prefix/R"
    r_command=R
    rscript="$(command -v Rscript)"
fi
mkdir -p "$r_library"

download_source() {
    curl -fsSL --retry 2 "https://codeload.github.com/$1/tar.gz/$2" -o "$build/source.tar.gz"
    tar -xzf "$build/source.tar.gz" -C "$build"
}

download_source zhenin/HDL "$POSTGWAS_HDL_COMMIT"
R_LIBS_USER="$r_library" "$r_command" CMD INSTALL --library="$r_library" "$build/HDL-$POSTGWAS_HDL_COMMIT/HDL"
R_LIBS_USER="$r_library" "$rscript" --vanilla -e 'stopifnot(requireNamespace("HDL", quietly=TRUE))'

case "$(uname -s)/$(uname -m)" in
    Darwin/arm64) ldak_platform=mac ;;
    Linux/x86_64|Linux/amd64) ldak_platform=linux ;;
    *) echo "No verified LDAK executable for this platform." >&2; exit 2 ;;
esac
curl -fsSL --retry 2 "https://raw.githubusercontent.com/dougspeed/LDAK/$POSTGWAS_LDAK_COMMIT/ldak$POSTGWAS_LDAK_VERSION.$ldak_platform" -o "$build/ldak"
install -m 755 "$build/ldak" "$prefix/bin/ldak"

download_source jianzeng/GCTB "$POSTGWAS_GCTB_COMMIT"
eigen_dir="$build/eigen-$POSTGWAS_EIGEN_VERSION"
curl -fsSL --retry 2 "https://gitlab.com/libeigen/eigen/-/archive/$POSTGWAS_EIGEN_VERSION/eigen-$POSTGWAS_EIGEN_VERSION.tar.gz" -o "$build/eigen.tar.gz"
if command -v sha256sum >/dev/null 2>&1; then
    checksum=(sha256sum)
else
    checksum=(shasum -a 256)
fi
printf '%s  %s\n' "$POSTGWAS_EIGEN_SHA256" "$build/eigen.tar.gz" | "${checksum[@]}" -c -
tar -xzf "$build/eigen.tar.gz" -C "$build"
gctb_source="$build/GCTB-$POSTGWAS_GCTB_COMMIT/scr"
if [[ "$(uname -s)" == Darwin ]]; then
    omp=${LIBOMP_PREFIX:-$prefix}
    if [[ ! -f "$omp/include/omp.h" || ! -f "$omp/lib/libomp.dylib" ]]; then
        printf 'ERROR: OpenMP headers or library are missing under %s. Install llvm-openmp in the target runtime.\n' "$omp" >&2
        exit 2
    fi
    flags="-I$eigen_dir -I$boost_headers -I$omp/include -DUNIX -Dfopen64=fopen -Xpreprocessor -fopenmp -O1 -std=c++14"
    make -C "$gctb_source" -j "${POSTGWAS_TRAIT_BUILD_JOBS:-2}" \
        CXX="$(xcrun -f clang++)" CXXFLAGS="$flags" LIB="-L$prefix/lib -lz -L$omp/lib -Wl,-rpath,$omp/lib -lomp"
else
    # The upstream C++11 setting cannot compile the runtime's Boost.Math headers.
    flags="-I$eigen_dir -I$boost_headers -DUNIX -DNDEBUG -msse2 -m64 -fopenmp -O3 -std=c++17"
    make -C "$gctb_source" -j "${POSTGWAS_TRAIT_BUILD_JOBS:-2}" \
        CXX="${CXX:-g++}" CXXFLAGS="$flags"
fi
install -m 755 "$gctb_source/gctb" "$prefix/bin/gctb"
# Upstream LDAK exits 1 after printing help. Require the expected banner
# and allow only its documented-by-probe help status.
ldak_status=0
(cd "$build" && "$prefix/bin/ldak" --help) >"$build/ldak-help.log" 2>&1 || ldak_status=$?
if ((ldak_status > 1)) || ! grep -Fq -- '--sum-hers' "$build/ldak-help.log"; then
    cat "$build/ldak-help.log" >&2
    exit 1
fi
(cd "$build" && "$prefix/bin/gctb" --help) >"$build/gctb-help.log" 2>&1
grep -Fq 'Genome-wide Complex Trait Bayesian analysis' "$build/gctb-help.log"

if ! $default_runtime; then
    python3 - "$prefix" "$rscript" "$r_library" <<'PYTHON'
import json
from pathlib import Path
import sys

prefix = Path(sys.argv[1])
values = {
    "resources": {"executables": {
        "rscript": sys.argv[2],
        "ldak": str(prefix / "bin" / "ldak"),
        "gctb": str(prefix / "bin" / "gctb"),
    }},
    "modules": {"trait_architecture": {"hdl": {"r_library": sys.argv[3]}}},
}
(prefix / "native-runtime.yaml").write_text(json.dumps(values, indent=2) + "\n", encoding="utf-8")
PYTHON
fi
printf 'LDAK and GCTB executables: %s/bin\nHDL R library: %s\n' "$prefix" "$r_library"
