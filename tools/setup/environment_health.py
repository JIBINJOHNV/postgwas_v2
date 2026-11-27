"""Check canonical requirements against an existing prefix without solving.

Run with Conda's base Python: its own MatchSpec implements Conda constraints.
Target Python metadata is obtained with that prefix's isolated interpreter.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from python_runtime import requirements_satisfied


def check_environment(prefix: Path, manifest: Path, target: str | None = None) -> tuple[bool, str]:
    from conda.env.env import from_file
    from conda.models.match_spec import MatchSpec
    if not (prefix / "conda-meta").is_dir():
        return False, "environment is missing"
    environment = from_file(str(manifest))
    records = [json.loads(p.read_text()) for p in (prefix / "conda-meta").glob("*.json")]
    native = {r.get("subdir") for r in records if r.get("subdir") not in {None, "noarch"}}
    if target and native and native != {target}:
        return False, "installed target architecture differs from requested architecture"
    for requirement in environment.dependencies.get("conda", []):
        spec = MatchSpec(requirement)
        if not any(spec.match(record) for record in records):
            return False, "missing or incompatible Conda requirement: " + requirement
    variables = environment.variables or {}
    state_path = prefix / "conda-meta/state"
    installed_variables = json.loads(state_path.read_text()).get("env_vars", {}) if state_path.is_file() else {}
    if any(str(installed_variables.get(name)) != str(value) for name, value in variables.items()):
        return False, "configured environment variables changed"
    requirements = environment.dependencies.get("pip", [])
    if requirements:
        inventory = subprocess.run([str(prefix / "bin/python"), "-I", str(Path(__file__).with_name("python_runtime.py")), "inventory"],
                                   capture_output=True, text=True, check=False)
        if inventory.returncode:
            return False, "target Python package inventory is unavailable"
        okay, reason = requirements_satisfied(requirements, json.loads(inventory.stdout))
        if not okay:
            return False, reason
    return True, "requirements and architecture satisfied"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--platform")
    args = parser.parse_args()
    try:
        okay, reason = check_environment(args.prefix, args.manifest, args.platform)
    except (OSError, ValueError, KeyError, ImportError, subprocess.SubprocessError) as exc:
        okay, reason = False, "cannot verify installed requirements: " + str(exc)
    print(("Reusing environment: " if okay else "Updating environment: ") + str(args.prefix) + " — " + reason)
    return 0 if okay else 1


if __name__ == "__main__":
    raise SystemExit(main())
