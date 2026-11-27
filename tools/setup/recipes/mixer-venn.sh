# Native build recipe; sourced by the installer.
install_mixer_venn() {
    local mixer_environment="$1"
    local archive="${temporary_root}/matplotlib-venn-${POSTGWAS_MIXER_MATPLOTLIB_VENN_VERSION}.zip"
    download "$POSTGWAS_MIXER_MATPLOTLIB_VENN_URL" \
        "$POSTGWAS_MIXER_MATPLOTLIB_VENN_SHA256" "$archive"
    "$mamba_executable" run --prefix "$mixer_environment" \
        python -m pip install --no-deps --no-build-isolation "$archive"
}
