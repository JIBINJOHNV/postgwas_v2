# Native build recipe; sourced by the installer.
install_ldsc() {
    local ldsc_environment="$1"
    local ldsc_source="$temporary_root/ldsc/$POSTGWAS_LDSC_COMMIT"
    checkout_commit "$POSTGWAS_LDSC_REPOSITORY" "$POSTGWAS_LDSC_COMMIT" "$ldsc_source"
    "$mamba_executable" run --prefix "$ldsc_environment" \
        python -m pip install --no-deps --no-build-isolation "$ldsc_source"
}
