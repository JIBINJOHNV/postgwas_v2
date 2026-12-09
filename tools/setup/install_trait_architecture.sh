#!/usr/bin/env bash
set -euo pipefail

if [[ $# != 1 ]]; then
    echo "Usage: BOOST_LIB=/path/to/boost/include bash $0 INSTALL_PREFIX" >&2
    exit 2
fi
prefix="$1"
: "${BOOST_LIB:?Set BOOST_LIB to the directory containing the Boost headers}"
test -f "$BOOST_LIB/boost/format.hpp"
script_directory=$(cd -- "$(dirname -- "$0")" && pwd)
source "$script_directory/software_versions.env"
build=$(mktemp -d)
trap 'rm -rf -- "$build"' EXIT
mkdir -p "$prefix/bin" "$prefix/R"
prefix=$(cd -- "$prefix" && pwd)

download_source() {
    curl -fsSL --retry 2 "https://codeload.github.com/$1/tar.gz/$2" -o "$build/source.tar.gz"
    tar -xzf "$build/source.tar.gz" -C "$build"
}

download_source zhenin/HDL "$POSTGWAS_HDL_COMMIT"
R_LIBS_USER="$prefix/R" R CMD INSTALL --library="$prefix/R" "$build/HDL-$POSTGWAS_HDL_COMMIT/HDL"
R_LIBS_USER="$prefix/R" Rscript --vanilla -e 'stopifnot(requireNamespace("HDL", quietly=TRUE))'

case "$(uname -s)/$(uname -m)" in
    Darwin/arm64) ldak_platform=mac ;;
    Linux/x86_64) ldak_platform=linux ;;
    *) echo "No verified LDAK executable for this platform." >&2; exit 2 ;;
esac
curl -fsSL --retry 2 "https://raw.githubusercontent.com/dougspeed/LDAK/$POSTGWAS_LDAK_COMMIT/ldak$POSTGWAS_LDAK_VERSION.$ldak_platform" -o "$build/ldak"
install -m 755 "$build/ldak" "$prefix/bin/ldak"

download_source jianzeng/GCTB "$POSTGWAS_GCTB_COMMIT"
eigen_dir="$build/eigen-$POSTGWAS_EIGEN_VERSION"
curl -fsSL --retry 2 "https://gitlab.com/libeigen/eigen/-/archive/$POSTGWAS_EIGEN_VERSION/eigen-$POSTGWAS_EIGEN_VERSION.tar.gz" -o "$build/eigen.tar.gz"
printf '%s  %s\n' "$POSTGWAS_EIGEN_SHA256" "$build/eigen.tar.gz" | shasum -a 256 -c -
tar -xzf "$build/eigen.tar.gz" -C "$build"
gctb_source="$build/GCTB-$POSTGWAS_GCTB_COMMIT/scr"
if [[ "$(uname -s)" == Darwin ]]; then
    omp=${LIBOMP_PREFIX:-$(brew --prefix libomp)}
    flags="-I$eigen_dir -I$BOOST_LIB -I$omp/include -DUNIX -Dfopen64=fopen -Xpreprocessor -fopenmp -O1 -std=c++14"
    make -C "$gctb_source" -j "${POSTGWAS_TRAIT_BUILD_JOBS:-2}" \
        CXX="$(xcrun -f clang++)" CXXFLAGS="$flags" LIB="-lz -L$omp/lib -Wl,-rpath,$omp/lib -lomp"
else
    make -C "$gctb_source" -j "${POSTGWAS_TRAIT_BUILD_JOBS:-2}" EIGEN3_INCLUDE_DIR="$eigen_dir" BOOST_LIB="$BOOST_LIB"
fi
install -m 755 "$gctb_source/gctb" "$prefix/bin/gctb"
python3 - "$prefix" "$(command -v Rscript)" <<'PYTHON'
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
    "modules": {"trait_architecture": {"hdl": {"r_library": str(prefix / "R")}}},
}
(prefix / "native-runtime.yaml").write_text(json.dumps(values, indent=2) + "\n", encoding="utf-8")
PYTHON
printf 'LDAK and GCTB executables: %s/bin\nHDL R library: %s/R\n' "$prefix" "$prefix"
