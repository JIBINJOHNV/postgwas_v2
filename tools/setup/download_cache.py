"""Cache only SHA-256-verified downloads; never share mutable build trees."""
import argparse
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def digest(path):
    value = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            value.update(block)
    return value.hexdigest()


def fetch(cache, expected, output, command):
    if not re.fullmatch(r"[0-9a-f]{64}", expected):
        raise ValueError("Expected SHA-256 must contain 64 lowercase hexadecimal characters")
    output.parent.mkdir(parents=True, exist_ok=True)
    root = cache if cache is not None else output.parent
    root.mkdir(parents=True, exist_ok=True)
    stored = root / expected if cache is not None else None
    if stored is not None and stored.is_symlink():
        raise ValueError("Refusing symlink in verified download cache")
    if stored is not None and stored.is_file() and digest(stored) == expected:
        shutil.copyfile(stored, output)
        print("Reusing verified download: " + expected)
        return
    descriptor, temporary = tempfile.mkstemp(prefix=".download-", dir=root)
    os.close(descriptor)
    try:
        subprocess.run([*command, "-o", temporary], check=True)
        if digest(temporary) != expected:
            raise ValueError("SHA-256 mismatch; downloaded artifact was not installed or cached")
        if stored is not None:
            os.replace(temporary, stored)
            shutil.copyfile(stored, output)
        else:
            shutil.copyfile(temporary, output)
    finally:
        Path(temporary).unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-directory", type=Path)
    parser.add_argument("--sha256", required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("a download command is required after --")
    try:
        fetch(args.cache_directory, args.sha256, args.output, command)
    except (OSError, ValueError, subprocess.CalledProcessError) as exc:
        # Do not print command arguments: authenticated download headers may exist.
        print("ERROR: verified download failed: " + (str(exc) if not isinstance(exc, subprocess.CalledProcessError) else "download command failed"), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
