# Native build recipe; sourced by the installer.
install_gcta_macos() {
    [[ "$host_os" == Darwin ]] || return 0
    local source_root="$temporary_root/gcta"
    local source_build="$source_root/build"
    local gcta_environment="$install_prefix/share/postgwas/environments/gcta"
    local gcta_root="$install_prefix/share/postgwas/software/gcta"
    postgwas_runtime_environment "$mamba_executable" "$gcta_environment" \
        "$script_directory/environments/gcta-macos.yml"
    checkout_commit \
        "$POSTGWAS_GCTA_REPOSITORY" "$POSTGWAS_GCTA_COMMIT" "$source_root" true

    # Only relocate dependency paths and select static compression libraries.
    # Keep the upstream ARM numerical implementation and its Eigen version.
    python - "$source_root/CMakeLists.txt" "$gcta_environment" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
replacements = {
    "/opt/homebrew/opt/libomp": (sys.argv[2], 3),
    "/opt/homebrew/opt/openblas": (sys.argv[2], 1),
    '"ZSTD_BUILD_SHARED ON"': ('"ZSTD_BUILD_SHARED OFF"', 1),
    "libzstd Threads::Threads zlib)": ("libzstd Threads::Threads zlibstatic)", 1),
}
for old, (new, count) in replacements.items():
    if text.count(old) != count:
        raise SystemExit("Unexpected pinned GCTA build declaration: " + old)
    text = text.replace(old, new)
path.write_text(text, encoding="utf-8")
PY
    "$gcta_environment/bin/cmake" \
        -S "$source_root" -B "$source_build" \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_C_COMPILER="$(xcrun --find clang)" \
        -DCMAKE_CXX_COMPILER="$(xcrun --find clang++)" \
        -DCMAKE_PREFIX_PATH="$gcta_environment" \
        -DCMAKE_BUILD_RPATH="$gcta_environment/lib" \
        -DBUILD_TESTING=OFF -DEIGEN_BUILD_DOC=OFF \
        -DCMAKE_Fortran_COMPILER=NOTFOUND
    # GCTA uses C/C++; Eigen's optional Fortran BLAS target is not consumed.
    "$gcta_environment/bin/cmake" --build "$source_build" \
        --target gcta64 --parallel "$build_jobs"
    install -m 0755 "$source_build/gcta64" "$install_prefix/bin/gcta64"
    mkdir -p "$gcta_root"
    install -m 0644 "$source_root/LICENSE" "$gcta_root/LICENSE"
    printf '%s\n' "$POSTGWAS_GCTA_COMMIT" > "$gcta_root/POSTGWAS_UPSTREAM_COMMIT"
}
