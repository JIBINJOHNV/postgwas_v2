"""List validated artifacts from the stages that ran for this invocation."""

from pathlib import Path

import yaml

from postgwas.core.ui import print_screen_block, screen_field, screen_line


def output_inventory(output_root, manifests, metadata=()):
    """Return run-relative folders and files without scanning old outputs."""
    root = Path(output_root).resolve()
    files = set()

    def add(path):
        path = Path(path).resolve()
        if path.is_relative_to(root) and path.is_file():
            files.add(path.relative_to(root))

    for manifest in manifests:
        document = yaml.safe_load(Path(manifest).read_text(encoding="utf-8"))
        if document["status"] != "COMPLETED":
            continue
        add(manifest)
        for record in document["outputs"].values():
            add(record["path"])
    for path in metadata:
        if path is not None:
            add(path)

    directories = {parent for file in files for parent in file.parents if parent != Path(".")}
    return sorted(directories), sorted(files)


def print_output_inventory(output_root, manifests, *, metadata=(), console=None):
    directories, files = output_inventory(output_root, manifests, metadata)
    lines = [
        screen_line("success", "Trait Architecture output inventory"),
        screen_field("info", "Output directory", output_root),
        *(screen_field("info", "Folder", f"{directory.as_posix()}/") for directory in directories),
        *(screen_field("info", "File", file.as_posix()) for file in files),
    ]
    print_screen_block("\n".join(lines), console=console)
