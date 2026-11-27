# Native build recipe; sourced by the installer.
install_binary_archives() {
    local install_root="$temporary_root/binaries"
    local linux_tools_root="$install_prefix/share/postgwas/software/linux-tools"
    mkdir -p "$install_root/magma" "$install_root/finemap" "$install_root/ldstore"

    if [[ "$host_os" == "Linux" ]]; then
        download \
            "$POSTGWAS_MAGMA_URL" "$POSTGWAS_MAGMA_SHA256" \
            "$install_root/magma/magma.zip"
        unzip -q "$install_root/magma/magma.zip" -d "$install_root/magma"
        install -m 0755 "$install_root/magma/magma" "$install_prefix/bin/magma"

        download \
            "$POSTGWAS_FINEMAP_URL" "$POSTGWAS_FINEMAP_SHA256" \
            "$install_root/finemap/finemap.tgz"
        tar -xzf "$install_root/finemap/finemap.tgz" -C "$install_root/finemap"
        mkdir -p "$linux_tools_root/bin"
        install -m 0755 \
            "$install_root/finemap/finemap_v${POSTGWAS_FINEMAP_VERSION}_x86_64/finemap_v${POSTGWAS_FINEMAP_VERSION}_x86_64" \
            "$linux_tools_root/bin/finemap"

        download \
            "$POSTGWAS_LDSTORE_URL" "$POSTGWAS_LDSTORE_SHA256" \
            "$install_root/ldstore/ldstore.tgz"
        tar -xzf "$install_root/ldstore/ldstore.tgz" -C "$install_root/ldstore"
        install -m 0755 \
            "$install_root/ldstore/ldstore_v${POSTGWAS_LDSTORE_VERSION}_x86_64/ldstore_v${POSTGWAS_LDSTORE_VERSION}_x86_64" \
            "$linux_tools_root/bin/ldstore"
        for command_name in finemap ldstore; do
            install -m 0755 \
                "$script_directory/linux_tool_wrapper.sh" \
                "$install_prefix/bin/$command_name"
        done
        return
    fi

    install_macos_binary_archives "$install_root"
    relocate_macos_intel_tools
}

install_macos_binary_archives() {
    local install_root="$1"
    local software_root="$install_prefix/share/postgwas/software/intel-tools"
    local gcc_archive="$install_root/gcc10.tar.gz"
    local gcc_extraction="$install_root/gcc10"

    download \
        "$POSTGWAS_MAGMA_MACOS_URL" "$POSTGWAS_MAGMA_MACOS_SHA256" \
        "$install_root/magma/magma.zip"
    unzip -q "$install_root/magma/magma.zip" -d "$install_root/magma"
    install -m 0755 "$install_root/magma/magma" "$install_prefix/bin/magma"

    download \
        "$POSTGWAS_FINEMAP_MACOS_URL" "$POSTGWAS_FINEMAP_MACOS_SHA256" \
        "$install_root/finemap/finemap.tgz"
    tar -xzf "$install_root/finemap/finemap.tgz" -C "$install_root/finemap"
    download \
        "$POSTGWAS_LDSTORE_MACOS_URL" "$POSTGWAS_LDSTORE_MACOS_SHA256" \
        "$install_root/ldstore/ldstore.tgz"
    tar -xzf "$install_root/ldstore/ldstore.tgz" -C "$install_root/ldstore"

    mkdir -p "$software_root/bin" "$gcc_extraction"
    install -m 0755 \
        "$install_root/finemap/finemap_v${POSTGWAS_FINEMAP_VERSION}_MacOSX/finemap_v${POSTGWAS_FINEMAP_VERSION}_MacOSX" \
        "$software_root/bin/finemap"
    install -m 0755 \
        "$install_root/ldstore/ldstore_v${POSTGWAS_LDSTORE_VERSION}_MacOSX/ldstore_v${POSTGWAS_LDSTORE_VERSION}_MacOSX" \
        "$software_root/bin/ldstore"
    download_ghcr_blob \
        "$POSTGWAS_GCC10_MACOS_REPOSITORY" \
        "$POSTGWAS_GCC10_MACOS_SHA256" \
        "$gcc_archive"
    tar -xzf "$gcc_archive" -C "$gcc_extraction"
    postgwas_replace_directory \
        "$gcc_extraction/$POSTGWAS_GCC10_MACOS_PREFIX/$POSTGWAS_GCC10_MACOS_LIBRARY_SUBDIRECTORY" \
        "$software_root/gcc/runtime"
    for command_name in finemap ldstore; do
        install -m 0755 \
            "$script_directory/intel_tool_wrapper.sh" \
            "$install_prefix/bin/$command_name"
    done

    download \
        "$POSTGWAS_PLINK2_MACOS_URL" "$POSTGWAS_PLINK2_MACOS_SHA256" \
        "$install_root/plink2.zip"
    unzip -q "$install_root/plink2.zip" -d "$install_root/plink2"
    install -m 0755 "$install_root/plink2/plink2" "$install_prefix/bin/plink2"
}

relocate_macos_dependency() {
    local install_name_tool_executable="$1"
    local binary_path="$2"
    local original_path="$3"
    local relocated_path="$4"

    if ! otool -L "$binary_path" | awk '{print $1}' | \
        grep -F -x -q "$original_path"; then
        printf 'ERROR: pinned macOS dependency was not found in %s: %s\n' \
            "$binary_path" "$original_path" >&2
        exit 1
    fi
    "$install_name_tool_executable" \
        -change "$original_path" "$relocated_path" "$binary_path"
}

relocate_macos_library_id() {
    local install_name_tool_executable="$1"
    local library_path="$2"
    local expected_id="$3"
    local current_id

    current_id="$(otool -D "$library_path" | tail -n 1)"
    if [[ "$current_id" != "$expected_id" ]]; then
        printf 'ERROR: unexpected pinned macOS library ID in %s: %s\n' \
            "$library_path" "$current_id" >&2
        exit 1
    fi
    "$install_name_tool_executable" \
        -id "@rpath/$(basename "$library_path")" "$library_path"
}

relocate_macos_intel_tools() {
    [[ "$host_os" == "Darwin" ]] || return 0

    local software_root="$install_prefix/share/postgwas/software/intel-tools"
    local gcc_runtime="$software_root/gcc/runtime"
    local finemap_binary="$software_root/bin/finemap"
    local ldstore_binary="$software_root/bin/ldstore"
    local install_name_tool_executable
    local codesign_executable
    local binary_path
    local library_name
    local library_path
    install_name_tool_executable="$(xcrun --find install_name_tool)"
    codesign_executable="$(xcrun --find codesign)"

    relocate_macos_dependency "$install_name_tool_executable" \
        "$finemap_binary" /usr/local/lib/libzstd.1.dylib \
        @rpath/libzstd.1.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$finemap_binary" /usr/local/opt/gcc/lib/gcc/10/libgfortran.5.dylib \
        @rpath/libgfortran.5.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$finemap_binary" /usr/local/opt/gcc/lib/gcc/10/libquadmath.0.dylib \
        @rpath/libquadmath.0.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$finemap_binary" /usr/local/opt/gcc/lib/gcc/10/libstdc++.6.dylib \
        @rpath/libstdc++.6.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$finemap_binary" /usr/local/opt/libomp/lib/libomp.dylib \
        @rpath/libomp.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$finemap_binary" /usr/local/lib/gcc/10/libgcc_s.1.dylib \
        @rpath/libgcc_s.1.dylib

    relocate_macos_dependency "$install_name_tool_executable" \
        "$ldstore_binary" /usr/local/lib/libzstd.1.dylib \
        @rpath/libzstd.1.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$ldstore_binary" /usr/local/opt/openblas/lib/libopenblas.0.dylib \
        @rpath/libopenblas.0.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$ldstore_binary" /usr/local/opt/gcc/lib/gcc/9/libstdc++.6.dylib \
        @rpath/libstdc++.6.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$ldstore_binary" /usr/local/opt/gcc/lib/gcc/9/libgomp.1.dylib \
        @rpath/libgomp.1.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$ldstore_binary" /usr/local/lib/gcc/9/libgcc_s.1.dylib \
        @rpath/libgcc_s.1.dylib

    relocate_macos_dependency "$install_name_tool_executable" \
        "$gcc_runtime/libgfortran.5.dylib" \
        '@@HOMEBREW_CELLAR@@/gcc@10/10.5.0/lib/gcc/10/libquadmath.0.dylib' \
        @rpath/libquadmath.0.dylib
    relocate_macos_dependency "$install_name_tool_executable" \
        "$gcc_runtime/libgcc_s.1.dylib" \
        '@@HOMEBREW_CELLAR@@/gcc@10/10.5.0/lib/gcc/10/libgcc_s.1.1.dylib' \
        @rpath/libgcc_s.1.1.dylib

    for binary_path in "$finemap_binary" "$ldstore_binary"; do
        "$install_name_tool_executable" \
            -add_rpath '@loader_path/../gcc/runtime' "$binary_path"
        "$install_name_tool_executable" \
            -add_rpath '@loader_path/../../../environments/intel-tools/lib' \
            "$binary_path"
    done

    for library_name in \
        libgfortran.5.dylib \
        libquadmath.0.dylib \
        libstdc++.6.dylib \
        libgcc_s.1.dylib \
        libgcc_s.1.1.dylib \
        libgomp.1.dylib; do
        library_path="$gcc_runtime/$library_name"
        relocate_macos_library_id "$install_name_tool_executable" \
            "$library_path" \
            "@@HOMEBREW_PREFIX@@/opt/gcc@10/lib/gcc/10/$library_name"
        "$codesign_executable" --force --sign - "$library_path"
    done
    "$codesign_executable" --force --sign - "$finemap_binary"
    "$codesign_executable" --force --sign - "$ldstore_binary"
}
