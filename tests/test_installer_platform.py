"""Cross-platform runtime updates preserve architecture without create-only flags."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

HELPER = Path(__file__).resolve().parents[1] / "tools/setup/environment_manager.sh"


@pytest.mark.parametrize("existing", [False, True])
@pytest.mark.parametrize("target", [None, "osx-64", "linux-64"])
@pytest.mark.parametrize("status", [0, 17])
def test_runtime_platform_is_scoped_and_update_avoids_create_only_flag(tmp_path, existing, target, status):
    prefix = tmp_path / "runtime with spaces"
    if existing:
        (prefix / "conda-meta").mkdir(parents=True)
    trace = tmp_path / "manager.json"
    manager = tmp_path / "manager"
    manager.write_text("#!" + sys.executable + "\n" + r'''import json,os,sys
from pathlib import Path
Path(os.environ["TRACE"]).write_text(json.dumps({"args": sys.argv[1:], "platform": os.environ.get("CONDA_SUBDIR")}))
if sys.argv[1:3] == ["env", "update"] and "--platform" in sys.argv:
    print("The following arguments were not expected: osx-64 --platform", file=sys.stderr)
    sys.exit(109)
sys.exit(int(os.environ["STATUS"]))
''')
    manager.chmod(0o755)
    environment = dict(os.environ, CONDA_SUBDIR="osx-arm64", TRACE=str(trace), STATUS=str(status))
    flags = [] if target is None else ["--platform", target]
    result = subprocess.run([
        "bash", "-c", '''set -euo pipefail
source "$1"
postgwas_runtime_environment "$2" "$3" 'manifest with spaces.yml' "${@:4}"
printf 'AFTER=%s\n' "$CONDA_SUBDIR"
''', "bash", str(HELPER), str(manager), str(prefix), *flags],
        env=environment, capture_output=True, text=True)
    assert result.returncode == status, result.stdout + result.stderr
    observed = json.loads(trace.read_text())
    expected = ["env", "update" if existing else "create", "--yes"]
    if target is not None and not existing:
        expected += ["--platform", target]
    expected += ["--prefix", str(prefix), "--file", "manifest with spaces.yml"]
    assert observed["args"] == expected
    assert observed["platform"] == (target if existing and target else "osx-arm64")
    if status == 0:
        assert result.stdout.endswith("AFTER=osx-arm64\n")


@pytest.mark.parametrize("flags", [["--platform"], ["--platform", ""], ["--platform", "--offline"]])
def test_runtime_platform_requires_a_value_before_invoking_manager(tmp_path, flags):
    prefix = tmp_path / "runtime"
    (prefix / "conda-meta").mkdir(parents=True)
    marker = tmp_path / "called"
    result = subprocess.run([
        "bash", "-c", '''set -euo pipefail
source "$1"
manager() { touch "$MARKER"; }
postgwas_runtime_environment manager "$2" ignored.yml "${@:3}"
''', "bash", str(HELPER), str(prefix), *flags],
        env=dict(os.environ, MARKER=str(marker)), capture_output=True, text=True)
    assert result.returncode == 2
    assert "--platform requires a value" in result.stderr
    assert not marker.exists()


def test_installer_runs_full_stack_and_propagates_parallel_build_jobs(tmp_path):
    installer = HELPER.with_name("install_postgwas.sh")
    binaries = tmp_path / "bin"
    binaries.mkdir()
    log = tmp_path / "manager.log"
    executable = '''#!/usr/bin/env bash
set -eu
printf '%s %s\\n' "${0##*/}" "$*" >> "$INSTALL_TEST_LOG"
case "$*" in
  'run -n install-test true') exit 1 ;;
  'info --base') printf '%s\\n' "$INSTALL_TEST_BASE" ;;
  *'bcftools plugin -l') printf 'liftover\\n' ;;
esac
'''
    commands = {
        "conda": executable,
        "mamba": executable,
        "uname": '#!/usr/bin/env bash\ncase "$1" in -s) echo Linux ;; -m) echo x86_64 ;; esac\n',
        "ldd": '#!/usr/bin/env bash\necho "ldd (GNU libc)"\n',
    }
    for name, source in commands.items():
        program = binaries / name
        program.write_text(source)
        program.chmod(0o755)
    environment = dict(os.environ, PATH=f"{binaries}:/usr/bin:/bin", INSTALL_TEST_LOG=str(log),
                       INSTALL_TEST_BASE=str(tmp_path), POSTGWAS_SETUP_PYTHON=sys.executable)
    result = subprocess.run([
        "bash", str(installer), "--name", "install-test", "--jobs", "4",
        "--work-directory", str(tmp_path / "work"), "--cache-directory", str(tmp_path / "cache"),
    ], env=environment, check=False, capture_output=True, text=True)
    assert result.returncode == 0, result.stdout + result.stderr
    commands_called = log.read_text()
    assert "Source-build jobs: 4" in result.stdout
    assert "verify_mamba_installation.sh" in commands_called
    external = next(line for line in commands_called.splitlines() if "install_external_tools.sh" in line)
    assert external.endswith("--jobs 4")


@pytest.mark.parametrize("option", ["--all-tools", "--portable"])
def test_installer_rejects_removed_install_modes(option):
    installer = HELPER.with_name("install_postgwas.sh")
    result = subprocess.run(["bash", str(installer), option], capture_output=True, text=True)
    assert result.returncode == 2
    assert f"unknown option: {option}" in result.stderr
    assert "install the complete supported" in result.stderr
