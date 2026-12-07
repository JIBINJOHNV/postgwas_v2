"""Install canonical pip requirements and exercise installed public commands.

Called only through the selected environment's isolated Python by the installer.
The environment YAML remains the sole source of pip package/version choices.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys

import hashlib
import importlib.metadata as metadata
import importlib.util
import json
import os
import shutil
import tempfile
import zipfile

from pip._vendor.packaging.requirements import Requirement
from pip._vendor.packaging.utils import canonicalize_name, parse_wheel_filename
from pip._vendor.packaging.tags import sys_tags
from pip._vendor.packaging.markers import default_environment


def installed_inventory():
    packages = {}
    for distribution in metadata.distributions():
        name = canonicalize_name(distribution.metadata["Name"])
        if name not in packages:
            packages[name] = {"version": distribution.version,
                "requires": distribution.requires or [],
                "direct_url": json.loads(distribution.read_text("direct_url.json") or "{}")}
    return {"prefix": sys.prefix, "markers": default_environment(), "packages": packages}


def requirements_satisfied(requirements, inventory):
    pending, checked = list(requirements), set()
    while pending:
        requirement = Requirement(pending.pop())
        if requirement.marker and not requirement.marker.evaluate(inventory["markers"]):
            continue
        identity = str(requirement)
        if identity in checked:
            continue
        checked.add(identity)
        name = canonicalize_name(requirement.name)
        installed = inventory["packages"].get(name)
        if not installed or not requirement.specifier.contains(installed["version"], prereleases=True):
            return False, "missing or incompatible Python requirement: " + name
        if requirement.url:
            expected = requirement.url.split("#", 1)[0]
            direct = installed.get("direct_url", {})
            if expected.startswith("git+") and "@" in expected:
                url, revision = expected[4:].rsplit("@", 1)
                if direct.get("url", "").removesuffix(".git") != url.removesuffix(".git") or direct.get("vcs_info", {}).get("commit_id") != revision:
                    return False, "Python source revision changed: " + name
            elif direct.get("url") != expected:
                return False, "Python source changed: " + name
        for dependency in installed.get("requires", []):
            dependency = Requirement(dependency)
            if dependency.marker is None or any(dependency.marker.evaluate(dict(inventory["markers"], extra=extra)) for extra in (requirement.extras or {""})):
                dependency.marker = None
                pending.append(str(dependency))
    return True, "Python requirements satisfied"


def project_sources(root):
    try:
        import tomllib
    except ImportError:
        from pip._vendor import tomli as tomllib
    configuration = tomllib.loads((root / "pyproject.toml").read_text())
    package = root / "src/postgwas"
    paths = set(package.rglob("*.py"))
    for pattern in configuration.get("tool", {}).get("setuptools", {}).get("package-data", {}).get("postgwas", []):
        paths.update(package.glob(pattern))
    paths.add(root / "pyproject.toml")
    readme = configuration["project"].get("readme")
    if isinstance(readme, str):
        paths.add(root / readme)
    elif isinstance(readme, dict) and "file" in readme:
        paths.add(root / readme["file"])
    license_metadata = configuration["project"].get("license")
    if isinstance(license_metadata, dict) and "file" in license_metadata:
        paths.add(root / license_metadata["file"])
    hashes = {p.relative_to(root).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
              for p in sorted(paths) if p.is_file() and "__pycache__" not in p.parts}
    return configuration, hashes


def package_file_hashes(sources):
    return {
        name.removeprefix("src/"): digest
        for name, digest in sources.items()
        if name.startswith("src/")
    }


def wheel_matches_sources(wheel, expected_files):
    """Check the wheel payload against the requested package source."""
    try:
        with zipfile.ZipFile(wheel) as archive:
            members = [
                member for member in archive.infolist()
                if member.filename.startswith("postgwas/") and not member.is_dir()
            ]
            if len(members) != len(expected_files):
                return False
            if {member.filename for member in members} != expected_files.keys():
                return False
            return all(
                hashlib.sha256(archive.read(member)).hexdigest()
                == expected_files[member.filename]
                for member in members
            )
    except (OSError, ValueError, RuntimeError, zipfile.BadZipFile):
        return False


def package_current(root, editable=False, verify_receipt=True):
    configuration, hashes = project_sources(root)
    project = configuration["project"]
    try:
        distribution = metadata.distribution(project["name"])
    except metadata.PackageNotFoundError:
        return False
    if not Path(distribution.locate_file("")).resolve().is_relative_to(Path(sys.prefix).resolve()):
        return False
    direct = json.loads(distribution.read_text("direct_url.json") or "{}")
    if bool(direct.get("dir_info", {}).get("editable")) != editable:
        return False
    if editable and direct.get("url") != root.resolve().as_uri():
        return False
    for field, expected in (("Name", project["name"]), ("Version", project["version"]),
                            ("Summary", project.get("description")), ("Requires-Python", project.get("requires-python"))):
        if distribution.metadata.get(field) != expected:
            return False
    expected = {str(Requirement(value)) for value in project.get("dependencies", [])}
    for extra, requirements in project.get("optional-dependencies", {}).items():
        for value in requirements:
            requirement = Requirement(value)
            marker = str(requirement.marker) if requirement.marker else ""
            requirement.marker = None
            expected.add(str(Requirement(str(requirement) + " ; " + (("(" + marker + ") and ") if marker else "") + 'extra == "' + canonicalize_name(extra) + '"')))
    if {str(Requirement(value)) for value in distribution.requires or []} != expected:
        return False
    if sorted(distribution.metadata.get_all("Classifier", [])) != sorted(project.get("classifiers", [])):
        return False
    actual_urls = set(distribution.metadata.get_all("Project-URL", []))
    if actual_urls != {label + ", " + value for label, value in project.get("urls", {}).items()}:
        return False
    keywords = {value.strip() for value in (distribution.metadata.get("Keywords") or "").split(",") if value.strip()}
    if keywords != set(project.get("keywords", [])):
        return False
    authors = project.get("authors", [])
    if all("email" not in author for author in authors):
        if (distribution.metadata.get("Author") or "") != ", ".join(author.get("name", "") for author in authors):
            return False
    readme = project.get("readme")
    readme_file = readme if isinstance(readme, str) else readme.get("file") if isinstance(readme, dict) else None
    if readme_file and distribution.metadata.get_payload().rstrip() != (root / readme_file).read_text().rstrip():
        return False
    receipt = Path(sys.prefix) / "share/postgwas/install-state/python-package.json"
    if verify_receipt and receipt.is_file():
        try:
            previous = json.loads(receipt.read_text())
            if not isinstance(previous, dict) or not isinstance(previous.get("sources"), dict):
                return False
            relevant = {k:v for k,v in hashes.items() if not editable or not k.startswith("src/")}
            recorded = {k:v for k,v in previous["sources"].items() if not editable or not k.startswith("src/")}
            if relevant != recorded:
                return False
        except (ValueError, KeyError):
            return False
    if editable:
        return Path(importlib.util.find_spec("postgwas").origin).resolve() == (root / "src/postgwas/__init__.py").resolve()
    expected_files = package_file_hashes(hashes)
    installed_files = {str(name) for name in distribution.files or [] if str(name).startswith("postgwas/") and "__pycache__" not in str(name) and not str(name).endswith((".pyc", ".pyo"))}
    if installed_files != set(expected_files):
        return False
    return all(Path(distribution.locate_file(name)).is_file() and hashlib.sha256(Path(distribution.locate_file(name)).read_bytes()).hexdigest() == sha
               for name,sha in expected_files.items())


def install_package(root, wheel_directory, editable=False):
    root = root.resolve()
    configuration, hashes = project_sources(root)
    receipt = Path(sys.prefix) / "share/postgwas/install-state/python-package.json"
    if package_current(root, editable):
        print("Reusing installed PostGWAS — package contents and metadata match")
    elif editable:
        subprocess.run([sys.executable, "-I", "-m", "pip", "--isolated", "install", "--no-deps", "--no-build-isolation", "-e", str(root)], check=True)
    else:
        key = hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest()
        directory = wheel_directory / key
        directory.mkdir(parents=True, exist_ok=True)
        wheel = None
        compatible = set(sys_tags())
        expected_files = package_file_hashes(hashes)
        for candidate in sorted(directory.glob("*.whl")):
            checksum = candidate.with_suffix(candidate.suffix + ".sha256")
            if (
                checksum.is_file()
                and hashlib.sha256(candidate.read_bytes()).hexdigest() == checksum.read_text().strip()
                and parse_wheel_filename(candidate.name)[3] & compatible
                and wheel_matches_sources(candidate, expected_files)
            ):
                wheel = candidate
                break
        if wheel is None:
            with tempfile.TemporaryDirectory(prefix="postgwas-wheel-") as temporary:
                temporary_root = Path(temporary)
                source = temporary_root / "source"
                # Setuptools can reuse build/lib and egg-info from the checkout.
                # A clean snapshot includes only the inputs used for the cache key.
                for name in hashes:
                    target = source / name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    shutil.copyfile(root / name, target)
                subprocess.run(
                    [sys.executable, "-I", "-m", "pip", "--isolated", "wheel",
                     "--no-deps", "--no-build-isolation", "--wheel-dir",
                     temporary, str(source)],
                    check=True,
                )
                candidates = list(temporary_root.glob("*.whl"))
                if len(candidates) != 1 or project_sources(root)[1] != hashes:
                    raise RuntimeError("Package inputs changed or wheel build did not produce exactly one artifact")
                if not wheel_matches_sources(candidates[0], expected_files):
                    raise RuntimeError("Built PostGWAS wheel does not match the requested package source")
                wheel = directory / candidates[0].name
                temporary_wheel = directory / (".wheel-" + str(os.getpid()))
                shutil.copyfile(candidates[0], temporary_wheel)
                os.replace(temporary_wheel, wheel)
                checksum = wheel.with_suffix(wheel.suffix + ".sha256")
                checksum.write_text(hashlib.sha256(wheel.read_bytes()).hexdigest() + "\n")
        # The project version may stay 1.0.0 while its contents change. Reinstall
        # this wheel only; --no-deps preserves the satisfied dependency stack.
        subprocess.run([sys.executable, "-I", "-m", "pip", "--isolated", "install", "--no-deps", "--force-reinstall", str(wheel)], check=True)
    if not package_current(root, editable, verify_receipt=False):
        raise RuntimeError("Installed PostGWAS does not match requested source")
    receipt.parent.mkdir(parents=True, exist_ok=True)
    temporary = receipt.with_name(".python-package-" + str(os.getpid()))
    temporary.write_text(json.dumps({"sources": hashes, "editable": editable}, sort_keys=True))
    os.replace(temporary, receipt)


def install_requirements(environment_file: Path) -> None:
    import yaml
    configuration = yaml.safe_load(environment_file.read_text(encoding="utf-8"))
    dependencies = configuration.get("dependencies") if isinstance(configuration, dict) else None
    if not isinstance(dependencies, list):
        raise ValueError("Environment YAML must contain a dependencies list")
    groups = [entry["pip"] for entry in dependencies if isinstance(entry, dict) and "pip" in entry]
    if len(groups) != 1 or not isinstance(groups[0], list) or not groups[0]:
        raise ValueError("Environment YAML must contain one nonempty pip requirements list")
    requirements = groups[0]
    if any(not isinstance(value, str) or not value.strip() or value.startswith("-")
           for value in requirements):
        raise ValueError("Each pip requirement must be a nonempty package requirement")
    okay, reason = requirements_satisfied(requirements, installed_inventory())
    if okay:
        print("Reusing Python dependencies — " + reason)
        return
    print("Updating Python dependencies — " + reason)
    subprocess.run(
        [sys.executable, "-I", "-m", "pip", "--isolated", "install", *requirements],
        check=True,
    )


def verify_commands() -> None:
    from postgwas.pipeline.registry import REGISTRY

    failures = []
    # --validate is a public dispatcher branch outside the module registry.
    commands = [*REGISTRY.commands(), "--validate"]
    for command in commands:
        result = subprocess.run(
            [sys.executable, "-I", "-m", "postgwas", command, "--help"],
            capture_output=True, text=True, check=False,
        )
        if result.returncode:
            failures.append(command)
            print(f"ERROR: postgwas {command} --help failed (exit {result.returncode})",
                  file=sys.stderr)
            print(result.stdout + result.stderr, file=sys.stderr)
    if failures:
        raise RuntimeError("Python command verification failed: " + ", ".join(failures))
    print(f"Verified {len(commands)} installed public command entry points.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("operation", choices=("install", "verify", "inventory", "package"))
    parser.add_argument("--environment-file", type=Path)
    parser.add_argument("--repository-root", type=Path)
    parser.add_argument("--wheel-directory", type=Path)
    parser.add_argument("--editable", action="store_true")
    args = parser.parse_args()
    if args.operation == "install" and args.environment_file is None:
        parser.error("install requires --environment-file")
    if args.operation == "package" and (args.repository_root is None or args.wheel_directory is None):
        parser.error("package requires --repository-root and --wheel-directory")
    try:
        if args.operation == "inventory":
            print(json.dumps(installed_inventory()))
        elif args.operation == "package":
            install_package(args.repository_root, args.wheel_directory, args.editable)
        elif args.operation == "install":
            install_requirements(args.environment_file)
        else:
            verify_commands()
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: Python runtime {args.operation} failed: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
