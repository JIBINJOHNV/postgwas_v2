# Native build recipe; sourced by the installer.
install_mixer() {
    if [[ "$host_os" == "Darwin" ]]; then
        install_mixer_macos
        return
    fi

    local build_root="$temporary_root/mixer"
    local boost_archive="$build_root/boost.tar.gz"
    local boost_root="$build_root/boost_1_69_0"
    local source_root="$build_root/gsa-mixer"
    local mixer_root="$install_prefix/share/postgwas/mixer"
    mkdir -p "$build_root"

    download \
        "$POSTGWAS_MIXER_BOOST_URL" "$POSTGWAS_MIXER_BOOST_SHA256" \
        "$boost_archive"
    tar -xzf "$boost_archive" -C "$build_root"
    (
        cd "$boost_root"
        ./bootstrap.sh \
            --with-libraries=program_options,filesystem,system,date_time
        ./b2 \
            -j"$build_jobs" \
            cxxflags=-fPIC \
            variant=release \
            link=static \
            threading=multi \
            --with-program_options \
            --with-filesystem \
            --with-system \
            --with-date_time
    )

    checkout_commit \
        "$POSTGWAS_MIXER_REPOSITORY" "$POSTGWAS_MIXER_COMMIT" "$source_root"
    sed -i 's/-march=native/-mssse3 -msse4.1/g' "$source_root/src/CMakeLists.txt"
    local bitutil="$source_root/src/TurboPFor/bitutil.c"
    local nlopt_stop="$source_root/src/nlopt/stop.c"
    [[ "$(grep -c 'const _md = _md_;' "$bitutil")" -eq 2 ]]
    sed -i 's/const _md = _md_;/const _t_ _md = _md_;/g' "$bitutil"
    [[ "$(grep -c 'const _t_ _md = _md_;' "$bitutil")" -eq 2 ]]
    [[ "$(grep -c '^#include <stdarg.h>$' "$nlopt_stop")" -eq 1 ]]
    [[ "$(grep -c '^#include <stdlib.h>$' "$nlopt_stop")" -eq 0 ]]
    sed -i '/^#include <stdarg.h>$/a #include <stdlib.h>' "$nlopt_stop"
    [[ "$(grep -c '^#include <stdlib.h>$' "$nlopt_stop")" -eq 1 ]]

    cmake \
        -S "$source_root/src" \
        -B "$source_root/src/build" \
        -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
        -DBoost_NO_BOOST_CMAKE=ON \
        -DBOOST_ROOT="$boost_root" \
        -DBoost_USE_STATIC_LIBS=ON
    cmake \
        --build "$source_root/src/build" \
        --target bgmg \
        --parallel "$build_jobs"

    mkdir -p "$mixer_root/lib"
    postgwas_replace_directory "$source_root/precimed" "$mixer_root/precimed"
    install -m 0755 "$source_root/src/build/lib/libbgmg.so" "$mixer_root/lib/libbgmg.so"
    install -m 0644 "$source_root/LICENSE" "$mixer_root/LICENSE"
    rm -rf -- "$mixer_root/precimed/mixer-test" "$mixer_root/precimed/__pycache__"
    find "$mixer_root/precimed" -type f \
        \( -name '*.pyc' -o -name '*.pyo' \) -delete
    for command_name in mixer.py mixer_dev.py mixer_figures.py; do
        install -m 0755 \
            "$script_directory/mixer_wrapper.py" \
            "$install_prefix/bin/$command_name"
    done
}

install_mixer_macos() {
    local build_root="$temporary_root/mixer"
    local boost_archive="$build_root/boost.tar.gz"
    local boost_root="$build_root/boost_1_69_0"
    local source_root="$build_root/gsa-mixer"
    local source_build="$source_root/src/build"
    local mixer_root="$install_prefix/share/postgwas/mixer"
    local mixer_environment="$install_prefix/share/postgwas/environments/mixer"
    local compile_flags="-arch x86_64 -I${mixer_environment}/include"
    local linker_flags="-arch x86_64 -L${mixer_environment}/lib -lomp -Wl,-rpath,${mixer_environment}/lib"
    local c_compiler
    local cxx_compiler
    # Resolve the native toolchain before entering the Intel runtime. The
    # /usr/bin compiler shims can invoke an Intel xcrun under Rosetta, while
    # recent Apple Command Line Tools ship an ARM-only libxcrun.
    c_compiler="$(xcrun --find clang)"
    cxx_compiler="$(xcrun --find clang++)"
    mkdir -p "$build_root"

    download \
        "$POSTGWAS_MIXER_BOOST_URL" "$POSTGWAS_MIXER_BOOST_SHA256" \
        "$boost_archive"
    tar -xzf "$boost_archive" -C "$build_root"
    checkout_commit \
        "$POSTGWAS_MIXER_REPOSITORY" "$POSTGWAS_MIXER_COMMIT" "$source_root"

    python - "$boost_root" "$source_root" <<'PY'
from pathlib import Path
import sys

boost_root = Path(sys.argv[1])
source_root = Path(sys.argv[2])

def replace(path: Path, old: str, new: str, count: int = 1) -> None:
    text = path.read_text(encoding="utf-8")
    if text.count(old) != count:
        raise SystemExit(
            "Unexpected pinned source while patching %s: %r" % (path, old)
        )
    path.write_text(text.replace(old, new), encoding="utf-8")

replace(
    boost_root / "tools/build/src/tools/darwin.jam",
    "        flags darwin.compile.c++ OPTIONS $(condition) : -fcoalesce-templates ;",
    "        # Modern Apple Clang removed -fcoalesce-templates.",
)
replace(
    boost_root / "tools/build/src/tools/darwin.jam",
    "        flags darwin.compile OPTIONS $(condition) : -Wno-long-double ;",
    "        # Modern Apple Clang removed -Wno-long-double.",
)
replace(
    boost_root / "boost/mpl/aux_/integral_wrapper.hpp",
    "#if BOOST_WORKAROUND(__EDG_VERSION__, <= 243)",
    "#if BOOST_WORKAROUND(__EDG_VERSION__, <= 243) \\\n    || __cplusplus >= 201103L",
)
replace(
    source_root / "src/CMakeLists.txt",
    "-march=native -mfpmath=sse",
    "-mssse3 -msse4.1",
    count=2,
)
replace(
    source_root / "src/TurboPFor/bitutil.c",
    "const _md = _md_;",
    "const _t_ _md = _md_;",
    count=2,
)
replace(
    source_root / "src/nlopt/stop.c",
    "#include <stdarg.h>\n",
    "#include <stdarg.h>\n#include <stdlib.h>\n",
)
replace(
    source_root / "src/zlib/zutil.h",
    "#if defined(MACOS) || defined(TARGET_OS_MAC)",
    "#if defined(MACOS)",
)
replace(
    source_root / "src/strict_fstream.hpp",
    "#elif (_POSIX_C_SOURCE >= 200112L || _XOPEN_SOURCE >= 600) && ! _GNU_SOURCE",
    "#elif defined(__APPLE__) || \\\n    ((_POSIX_C_SOURCE >= 200112L || _XOPEN_SOURCE >= 600) && ! _GNU_SOURCE)",
)
PY

    "$mamba_executable" run --prefix "$mixer_environment" \
        bash -c \
        'cd "$1" && ./bootstrap.sh --with-libraries=program_options,filesystem,system,date_time' \
        bash "$boost_root"
    python - "$boost_root/project-config.jam" <<'PY'
from pathlib import Path
import sys

path = Path(sys.argv[1])
text = path.read_text(encoding="utf-8")
old = "    using darwin ; "
new = "    using darwin : : /usr/bin/clang++ ;"
if text.count(old) != 1:
    raise SystemExit("Unexpected Boost project-config.jam compiler declaration")
path.write_text(text.replace(old, new), encoding="utf-8")
PY
    "$mamba_executable" run --prefix "$mixer_environment" \
        bash -c \
        'cd "$1" && ./b2 -j"$2" cxxflags="-fPIC -arch x86_64" linkflags="-arch x86_64" architecture=x86 address-model=64 variant=release link=static threading=multi --with-program_options --with-filesystem --with-system --with-date_time' \
        bash "$boost_root" "$build_jobs"

    "$mamba_executable" run --prefix "$mixer_environment" \
        env \
        CC="$c_compiler" \
        CXX="$cxx_compiler" \
        CFLAGS="$compile_flags" \
        CXXFLAGS="$compile_flags" \
        cmake \
        -S "$source_root/src" \
        -B "$source_build" \
        -DCMAKE_OSX_ARCHITECTURES=x86_64 \
        -DCMAKE_SHARED_LINKER_FLAGS="$linker_flags" \
        -DCMAKE_EXE_LINKER_FLAGS="$linker_flags" \
        -DBoost_NO_SYSTEM_PATHS=ON \
        -DBOOST_ROOT="$boost_root" \
        -DBoost_LIBRARY_DIR="$boost_root/stage/lib"
    "$mamba_executable" run --prefix "$mixer_environment" \
        cmake --build "$source_build" \
        --target bgmg bgmg-test --parallel "$build_jobs"

    DYLD_LIBRARY_PATH="$mixer_environment/lib" \
        /usr/bin/arch -x86_64 "$source_build/bin/bgmg-test" \
        --gtest_filter='BgmgTest.CalcLikelihood:TestLd.SingleMarker:UgmgTest.CalcUnifiedGaussianLikelihood'

    mkdir -p "$mixer_root/lib"
    postgwas_replace_directory "$source_root/precimed" "$mixer_root/precimed"
    install -m 0755 "$source_build/lib/libbgmg.dylib" \
        "$mixer_root/lib/libbgmg.dylib"
    install -m 0644 "$source_root/LICENSE" "$mixer_root/LICENSE"
    rm -rf -- "$mixer_root/precimed/mixer-test" "$mixer_root/precimed/__pycache__"
    find "$mixer_root/precimed" -type f \
        \( -name '*.pyc' -o -name '*.pyo' \) -delete
    for command_name in mixer.py mixer_dev.py mixer_figures.py; do
        install -m 0755 \
            "$script_directory/mixer_wrapper.py" \
            "$install_prefix/bin/$command_name"
    done
}
