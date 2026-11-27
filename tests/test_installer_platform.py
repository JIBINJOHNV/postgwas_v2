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
