"""Content-verified reuse of installer components, without importing PostGWAS.

Bootstrap runs before the package is available. Receipts describe software,
not scientific results, and are published only after the installer verifies
the complete selected software stack.
"""

from __future__ import annotations

import argparse
import glob
import hashlib
import json
import os
from pathlib import Path
import platform
import re
import sys
import tempfile
from types import SimpleNamespace


def snapshot(patterns: list[str]) -> dict:
    result = {}
    for pattern in patterns:
        roots = sorted(glob.glob(pattern))
        if not roots:
            raise OSError(f"Required component path is missing: {pattern}")
        for root_text in roots:
            root = Path(root_text).absolute()
            paths = [root, *sorted(root.rglob("*"))] if root.is_dir() else [root]
            for path in paths:
                # Interpreter caches do not define installed source/software.
                if "__pycache__" in path.parts or path.suffix in {".pyc", ".pyo"}:
                    continue
                entry = {"mode": path.stat().st_mode & 0o777}
                if path.is_symlink():
                    entry["link"] = os.readlink(path)
                if path.is_file():
                    digest = hashlib.sha256()
                    with path.open("rb") as handle:
                        for block in iter(lambda: handle.read(1024 * 1024), b""):
                            digest.update(block)
                    entry["sha256"] = digest.hexdigest()
                elif not path.is_dir():
                    raise OSError(f"Unsupported component path: {path}")
                result[str(path)] = entry
    return result


def atomic_write(path: Path, document: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    descriptor, temporary = tempfile.mkstemp(dir=path.parent, prefix=".receipt-")
    try:
        with os.fdopen(descriptor, "w", encoding="utf-8") as handle:
            json.dump(document, handle, sort_keys=True, indent=2)
            handle.write("\n")
        os.replace(temporary, path)
    finally:
        Path(temporary).unlink(missing_ok=True)


def _catalog(args):
    path = args.source_root / "tools/setup/component_recipes.json"
    catalog = json.loads(path.read_text()) if path.is_file() else {}
    if not isinstance(catalog, dict) or not isinstance(catalog.get(args.component, {}), dict):
        raise ValueError("Component recipe catalog must contain component mappings")
    return catalog.get(args.component, {})


def _logical(path, args):
    path = Path(path).absolute()
    for root, label in ((args.prefix.absolute(), "environment"), (args.source_root.absolute(), "source")):
        if path.is_relative_to(root):
            return label + ":" + path.relative_to(root).as_posix()
    return str(path)


def _selected_dependencies(pattern, args, entry):
    records = {json.loads(p.read_text())["name"]: p for p in sorted(Path(pattern).parent.glob("*.json"))}
    roots = entry.get("main_dependencies", {})
    names = roots.get(platform.system(), roots.get("all")) if Path(pattern).parent.parent.resolve() == args.prefix.resolve() else None
    if names is None:
        return list(records.values())
    selected, todo = set(), list(names)
    while todo:
        name = todo.pop()
        if name in selected or name not in records:
            continue
        selected.add(name)
        record = json.loads(records[name].read_text())
        todo.extend(re.split(r"[ <>=!~]", dependency, maxsplit=1)[0] for dependency in record.get("depends", []))
    return [records[name] for name in sorted(selected)]


def _input_paths(args, entry):
    paths = []
    excluded = {"environment_manager.sh", "installation_state.py", entry.get("legacy_script")}
    for value in args.input:
        path = Path(value)
        if entry and path.parent == args.source_root / "tools/setup" and path.name in excluded:
            continue
        if "conda-meta" in path.parts and path.name == "*.json":
            selected = _selected_dependencies(value, args, entry)
            if not selected:
                raise ValueError("No dependency metadata matches " + value)
            paths.extend(str(p) for p in selected)
        else:
            paths.append(value)
    if entry:
        paths.append(str(args.source_root / "tools/setup" / entry["recipe"]))
    return list(dict.fromkeys(paths))


def _normal_snapshot(paths, args):
    result = {}
    for name, value in snapshot(paths).items():
        path = Path(name)
        if path.parent.name == "conda-meta" and path.suffix == ".json":
            metadata = json.loads(path.read_text())
            # Package content identity, not extraction-cache paths or timestamps.
            value = {key: metadata.get(key) for key in
                     ("name", "version", "build", "build_number", "subdir", "sha256", "md5", "depends", "constrains")}
        result[_logical(path, args)] = value
    return result


def component_document(args) -> dict:
    if not args.input or not args.output:
        raise ValueError("A component requires declared inputs and outputs")
    entry = _catalog(args)
    paths = _input_paths(args, entry)
    return {
        "format": 2, "prefix": str(args.prefix.resolve()),
        "platform": [platform.system(), platform.machine()], "values": args.value,
        "source_root": str(args.source_root.absolute()), "component": args.component,
        "input_paths": paths, "output_paths": args.output,
        "dependency_roots": entry.get("main_dependencies", {}),
        "build_environment": {name: os.environ.get(name) for name in
            ("CC", "CXX", "CFLAGS", "CXXFLAGS", "CPPFLAGS", "LDFLAGS", "SDKROOT", "MACOSX_DEPLOYMENT_TARGET")},
        "inputs": _normal_snapshot(paths, args), "outputs": _normal_snapshot(args.output, args),
    }


def _identity(document):
    return {key: value for key, value in document.items()
            if key not in {"source_root", "input_paths", "output_paths"}}


def _legacy_matches(old, current, args):
    entry = _catalog(args)
    if not entry or old.get("format") != 1:
        return False
    if any(old.get(key) != current[key] for key in ("prefix", "platform", "values")):
        return False
    recipe = args.source_root / "tools/setup" / entry["recipe"]
    recipe_sha = hashlib.sha256(recipe.read_bytes()).hexdigest()
    if recipe_sha != entry["legacy_recipe_sha256"]:
        return False
    scripts = [name for name in old.get("inputs", {}) if name.endswith("/tools/setup/" + entry["legacy_script"])]
    if len(scripts) != 1 or old["inputs"][scripts[0]].get("sha256") != entry["legacy_script_sha256"]:
        return False
    old_root = Path(scripts[0]).parent.parent.parent
    # Migration proves the old recipe's known-equivalent build, all relevant
    # original dependency bytes and every installed output. Unknown builds fail.
    current_raw = snapshot(current["input_paths"])
    for name, value in current_raw.items():
        path = Path(name)
        if path == recipe:
            continue
        previous = str(old_root / path.relative_to(args.source_root)) if path.is_relative_to(args.source_root) else name
        if old["inputs"].get(previous) != value:
            return False
    # A removed selected root/dependency must not disappear during migration.
    roots = entry.get("main_dependencies", {})
    for name in roots.get(platform.system(), roots.get("all", [])):
        prefix = str(args.prefix / "conda-meta" / (name + "-"))
        before = any(key.startswith(prefix) for key in old["inputs"])
        now = any(key.startswith(prefix) for key in current_raw)
        if before != now:
            return False
    return old.get("outputs") == snapshot(args.output)


def _recheck(document):
    args = SimpleNamespace(prefix=Path(document["prefix"]), source_root=Path(document["source_root"]),
        component=document["component"], input=document["input_paths"], output=document["output_paths"], value=document["values"])
    return component_document(args)


def commit_receipts(prefix: Path, staging: Path) -> None:
    pending = []
    for path in sorted(staging.glob("*.json")):
        document = json.loads(path.read_text())
        if document["prefix"] != str(prefix.resolve()) or _identity(document) != _identity(_recheck(document)):
            raise ValueError(f"Component changed during installation: {path.stem}")
        pending.append((path.name, document))
    for name, document in pending:
        atomic_write(prefix / "share/postgwas/install-state" / name, document)
        (prefix / "share/postgwas/install-pending" / name).unlink(missing_ok=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("check", "record", "commit"))
    parser.add_argument("--prefix", type=Path, default=Path(sys.prefix))
    parser.add_argument("--source-root", type=Path, default=Path(__file__).resolve().parents[2])
    parser.add_argument("--staging", type=Path, required=True)
    parser.add_argument("--component")
    parser.add_argument("--input", action="append", default=[])
    parser.add_argument("--output", action="append", default=[])
    parser.add_argument("--value", action="append", default=[])
    args = parser.parse_args()
    if args.operation != "commit" and not re.fullmatch(r"[a-z][a-z0-9-]*", args.component or ""):
        parser.error("--component must be a lowercase component name")
    try:
        if args.operation == "commit":
            commit_receipts(args.prefix, args.staging)
            return 0
        document = component_document(args)
        name = args.component + ".json"
        pending = args.prefix / "share/postgwas/install-pending" / name
        if args.operation == "record":
            atomic_write(args.staging / name, document)
            atomic_write(pending, document)
            return 0
        for installed in (args.prefix / "share/postgwas/install-state" / name, pending):
            try:
                previous = json.loads(installed.read_text())
            except (OSError, ValueError):
                continue
            if not isinstance(previous, dict):
                continue
            if _identity(previous) == _identity(document) or _legacy_matches(previous, document, args):
                atomic_write(args.staging / name, document)
                print(f"Reusing verified component: {args.component}" + (" (built previously; final verification pending)" if installed == pending else ""))
                return 0
        print(f"Updating {args.component}: build recipe, relevant dependencies or installed files changed; or no verifiable record.")
        return 1
    except (OSError, ValueError, KeyError, TypeError) as exc:
        if args.operation == "check":
            print(f"Updating {args.component}: no matching complete build record ({exc}).")
            return 1
        print(f"ERROR: installation state {args.operation} failed: {exc}")
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
