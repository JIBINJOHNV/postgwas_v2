# Native build recipe; sourced by the installer.
install_kpops_and_caldera() {
    local resource_root="$install_prefix/share/postgwas/upstream"
    mkdir -p "$resource_root"
    local update_arguments=()
    if [[ "${POSTGWAS_INSTALL_UPDATE:-false}" == true ]]; then
        update_arguments=(--update-software)
    fi
    bash "$repository_root/tools/resource_preparation/prepare_kpops_caldera_resources.sh" \
        --resource-root "$resource_root" \
        --python "$install_prefix/bin/python" \
        --software-only ${update_arguments[@]+"${update_arguments[@]}"}
}
