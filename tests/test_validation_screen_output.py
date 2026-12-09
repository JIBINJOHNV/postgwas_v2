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
