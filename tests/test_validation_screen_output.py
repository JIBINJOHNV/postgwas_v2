"""End-to-end checks for validation reporting with the screen recorder."""

import os
from pathlib import Path
import subprocess
import sys

import pytest


@pytest.mark.parametrize(("visible", "status"), [(True, "passed"), (True, "failed"), (True, "warning"), (False, "failed")])
def test_file_validation_details_are_logged_and_only_problems_are_visible(tmp_path, visible, status):
    transcript = tmp_path / "screen.log"
    script = """
from pathlib import Path
import sys
from postgwas.config import load_configuration
from postgwas.core.input_validation import InputValidationSession, record_file_validation
from postgwas.core.screen_logging import ScreenSettings, record_screen
from postgwas.core.validation_reporting import FileValidationDisplay, write_validation_audit
log = Path(sys.argv[1])
status = sys.argv[3]
audit = log.with_suffix(".yaml")
with record_screen(ScreenSettings(sys.argv[2] == "True", log)):
    with InputValidationSession() as session:
        record_file_validation(log.parent / "Rscript", "Rscript", checks=("availability",))
        record_file_validation(None, "Output validation", status="deferred", message="Validate generated plot")
        if status != "passed":
            record_file_validation(log.parent / "study.vcf.gz", "VCF", status=status,
                                   message="Check failed\\nDetailed diagnostic")
        write_validation_audit({"report_kind": "screen-test"}, session.records, audit)
        FileValidationDisplay(session, load_configuration()).flush(report_path=audit)
"""
    environment = {
        **os.environ,
        "PYTHONPATH": str(Path(__file__).resolve().parents[1] / "src"),
        "PYTHONDONTWRITEBYTECODE": "1",
    }
    completed = subprocess.run(
        [sys.executable, "-c", script, str(transcript), str(visible), status],
        env=environment, capture_output=True, text=True,
    )
    assert completed.returncode == 0, completed.stderr
    screen = completed.stdout
    assert "File validation" not in screen
    assert "Later checks" not in screen
    assert "Detailed diagnostic" not in screen
    assert ("Check failed" in screen) == (visible and status != "passed")
    assert ("Validation audit" in screen) == (visible and status != "passed")
    log = transcript.read_text()
    assert "File validation" in log and "Later checks" in log and "Rscript" in log
    assert ("Detailed diagnostic" in log) == (status != "passed")


@pytest.mark.parametrize("visible", [True, False])
@pytest.mark.parametrize("succeeds", [True, False])
def test_compact_measured_progress_records_only_the_final_status(tmp_path, visible, succeeds):
    transcript = tmp_path / "progress.log"
    script = """
from pathlib import Path
import sys
from postgwas.core.screen_logging import ScreenSettings, record_screen
from postgwas.core.ui import MeasuredProgress

with record_screen(ScreenSettings(sys.argv[2] == "True", Path(sys.argv[1]))):
    progress = MeasuredProgress(
        "GCTA-COJO chromosome selection", enabled=True, compact=True,
    )
    progress.start("Determine safe chromosome parallelism", total=22)
    progress.set_phase("Select chromosomes · up to 9 in parallel")
    progress.update(11, total=22)
    if sys.argv[3] == "True":
        progress.complete(22, total=22, title=progress.label)
    else:
        progress.fail(title=progress.label)
"""
    completed = subprocess.run(
        [sys.executable, "-c", script, str(transcript), str(visible), str(succeeds)],
        capture_output=True, text=True, check=True,
    )
    lines = transcript.read_text(encoding="utf-8").splitlines()
    assert len(lines) == 1
    if succeeds:
        assert "GCTA-COJO chromosome selection completed · 22/22" in lines[0]
    else:
        assert "Failed 11/22 · GCTA-COJO chromosome selection" in lines[0]
    assert "\x1b" not in lines[0]
    assert completed.stdout.splitlines() == (lines if visible else [])
