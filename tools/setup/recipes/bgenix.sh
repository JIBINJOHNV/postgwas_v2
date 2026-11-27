# Native build recipe; sourced by the installer.
install_bgenix_macos() {
    local archive="$temporary_root/bgenix.tar.gz"
    local source_root="$temporary_root/bgenix-${POSTGWAS_BGENIX_VERSION}"
    local wscript="$source_root/wscript"

    [[ "$host_os" == "Darwin" ]] || return 0
    download \
        "$POSTGWAS_BGENIX_SOURCE_URL" "$POSTGWAS_BGENIX_SOURCE_SHA256" \
        "$archive"
    tar -xzf "$archive" -C "$temporary_root"
    python - "$wscript" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
needle = (
    "cfg.env.CXXFLAGS = [ '-Wall', '-pedantic', "
    "'-Wno-unused-local-typedefs', '-Wno-c++11-long-long', "
    "'-Wno-deprecated-declarations', '-Wno-long-long', '-fPIC' ]"
)
replacement = needle[:-2] + (
    ", '-D_LIBCPP_ENABLE_CXX17_REMOVED_AUTO_PTR', "
    "'-D_LIBCPP_ENABLE_CXX17_REMOVED_UNARY_BINARY_FUNCTION' ]"
)
if text.count(needle) != 1:
    raise SystemExit("Unexpected pinned bgenix compiler configuration")
path.write_text(text.replace(needle, replacement), encoding="utf-8")
PY
    (
        cd "$source_root"
        ./waf configure --prefix="$install_prefix"
        ./waf -j"$build_jobs"
        ./build/test/unit/test_bgen
        ./waf install
    )
    bgenix -help >/dev/null
}
