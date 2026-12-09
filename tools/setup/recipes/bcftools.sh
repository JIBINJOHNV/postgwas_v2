# Native build recipe and plugin checks shared by the installers.
postgwas_bcftools_plugins=(liftover split-vep)

postgwas_verify_bcftools_plugins() (
    local prefix="$1" available plugin
    # Check the selected executable's built-in plugin directory.
    unset BCFTOOLS_PLUGINS
    available="$("$prefix/bin/bcftools" plugin -l)" || return
    for plugin in "${postgwas_bcftools_plugins[@]}"; do
        if ! grep -qxF "$plugin" <<< "$available"; then
            printf 'ERROR: bcftools in %s cannot load the %s plugin.\n' "$prefix" "$plugin" >&2
            return 1
        fi
    done
)

build_bcftools() {
    build_directory="$(mktemp -d "${TMPDIR:-/tmp}/postgwas-liftover.XXXXXX")"
    cleanup() {
        rm -rf -- "$build_directory"
    }
    trap cleanup EXIT

    archive="$build_directory/bcftools.tar.bz2"
    source_directory="$build_directory/bcftools-$bcftools_version"
    postgwas_download "$bcftools_sha256" "$archive" curl -fsSL \
        "https://github.com/samtools/bcftools/releases/download/$bcftools_version/bcftools-$bcftools_version.tar.bz2"
    tar -xjf "$archive" -C "$build_directory"
    postgwas_download "$liftover_sha256" "$source_directory/plugins/liftover.c" curl -fsSL \
        "https://raw.githubusercontent.com/freeseek/score/$score_revision/liftover.c"

    cd "$source_directory"
    ./configure --prefix="$install_prefix" --with-htslib="$install_prefix"
    make -j "$build_jobs" bcftools
    local plugin plugin_targets=()
    for plugin in "${postgwas_bcftools_plugins[@]}"; do
        plugin_targets+=("plugins/$plugin.so")
    done
    make -j "$build_jobs" "${plugin_targets[@]}"
    install -d "$install_prefix/bin" "$install_prefix/share/man/man1"
    install -m 755 bcftools "$install_prefix/bin/bcftools"
    install -m 755 misc/* "$install_prefix/bin/"
    install -m 644 doc/bcftools.1 "$install_prefix/share/man/man1/bcftools.1"
    install -d "$install_prefix/libexec/bcftools"
    install -m 755 "${plugin_targets[@]}" "$install_prefix/libexec/bcftools/"

    installed_bcftools_version="$("$install_prefix/bin/bcftools" --version-only)"
    installed_bcftools_version="${installed_bcftools_version%%+*}"
    if [[ "$installed_bcftools_version" != "$bcftools_version" ]]; then
        printf 'ERROR: installed bcftools version does not match %s.\n' \
            "$bcftools_version" >&2
        exit 1
    fi
    postgwas_verify_bcftools_plugins "$install_prefix"
    printf 'Installed bcftools %s with liftover and split-vep in %s\n' \
        "$bcftools_version" "$install_prefix"
}
