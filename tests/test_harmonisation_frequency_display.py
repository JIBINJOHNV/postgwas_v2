"""Frequency summaries explain recorded actions without changing QC evidence."""
from copy import deepcopy
from io import StringIO

import pytest

from postgwas.core.pipeline_logging import print_chromosome_summary


def render(qc, width=128):
    summary = {"stage_qc": {"eaf_qc": qc}}
    before = deepcopy(summary)
    text = print_chromosome_summary(
        13, "study", 1, "OK", 1, "", summary, stream=StringIO(), width=width)
    assert summary == before
    return " ".join(text.split())


@pytest.mark.parametrize("width", [80, 128, 200])
def test_recorded_chromosome_13_counts_explain_all_five_removal_reasons(width):
    reasons = {"reference_unmatched": 133,
               "multiallelic_effect_orientation_unsupported": 817,
               "palindromic_frequency_conflict": 9}
    qc = {
        "Total_number_of_variants": 777746, "variants_removed": 176721,
        "final_variants": 601025, "final_eaf_col": "EAF",
        "study_decision_eaf_is_maf": False,
        "eaf_degenerate_count": 175673, "eaf_degenerate_removed": 175673,
        "eaf_degenerate_action": "reject", "strand_af_tolerance": 0.2,
        "strand_non_palindromic_af_comparable": 662864,
        "strand_non_palindromic_af_discordant": 469,
        "strand_af_discordance_action": "warn",
        "strand_palindromic_af_comparable": 113875,
        "strand_palindromic_af_discordant": 89,
        "strand_palindromic_af_discordance_action": "reject",
        "strand_orientation": {**reasons, "reference_population_column": "EUR"},
    }
    assert sum(reasons.values()) + 89 + 175673 == qc["variants_removed"]
    assert qc["Total_number_of_variants"] - qc["variants_removed"] == qc["final_variants"]
    text = render(qc, width)
    for expected in [
        "Allele alignment and frequency QC",
        "Records entering this step : 777,746", "Reference population : EUR",
        "Study/reference AF difference limit : 0.2 (20 percentage points)",
        "Non-palindromic AF check : 662,864 checked, 469 exceed limit, warning only, 0 removed by this check",
        "Palindromic AF check : 113,875 checked, 89 exceed limit, 89 removed by this check",
        "AF differences are compared after allele orientation; no frequencies changed by this check",
        "Reference allele match failed : 133 removed",
        "Multiallelic effect orientation unsupported : 817 removed",
        "Palindromic orientation disagreement : 9 removed; study-wide strand direction and study EAF support opposite orientations",
        "EAF exactly 0 or 1 : 175,673 variants removed (QC policy: reject)",
        "Total records removed : 176,721", "Records remaining after this step : 601,025",
    ]:
        assert expected in text
    assert "Additional AF removals" not in text
    assert "Total strand/EAF removals" not in text


@pytest.mark.parametrize("action,expected", [
    ("warn", "warning only, 0 removed by this check"),
    ("reject", "7 removed by this check"),
    ("fail", "stop on disagreement; removal count not recorded"),
    (None, "QC action not recorded; removal count not recorded"),
])
def test_comparison_uses_recorded_policy_without_inventing_removals(action, expected):
    text = render({"strand_af_tolerance": 0.05,
                   "strand_non_palindromic_af_comparable": 20,
                   "strand_non_palindromic_af_discordant": 7,
                   "strand_af_discordance_action": action})
    assert "0.05 (5 percentage points)" in text
    assert "Non-palindromic AF check : 20 checked, 7 exceed limit, " + expected in text
    assert "Reference allele match failed" not in text
    assert "Records entering this step : not recorded" in text


def test_missing_comparable_count_and_zero_disagreements_are_not_guessed():
    text = render({"strand_non_palindromic_af_discordant": 0,
                   "strand_af_discordance_action": "reject",
                   "strand_orientation": {"reference_unmatched": 0,
                                          "reference_unmatched_retained": 12}})
    assert "not recorded checked, 0 exceed limit, 0 removed by this check" in text
    assert "Reference allele match failed : 0 removed" in text
    assert "Reference allele match failed : 12 removed" not in text
    assert "Total records removed : not recorded" in text


def test_orientation_frequency_failure_is_distinct_from_final_af_difference():
    text = render({"strand_orientation": {"palindromic_frequency_discordant": 2,
                                          "palindromic_frequency_conflict": 3},
                   "strand_palindromic_af_discordant": 4,
                   "strand_palindromic_af_comparable": 30,
                   "strand_palindromic_af_discordance_action": "reject"})
    assert "Palindromic orientation AF mismatch : 2 removed; neither frequency orientation matches the reference within the configured limit" in text
    assert "Palindromic orientation disagreement : 3 removed" in text
    assert "Palindromic AF check : 30 checked, 4 exceed limit, 4 removed by this check" in text


@pytest.mark.parametrize("visible", [True, False])
def test_new_frequency_section_is_saved_when_screen_is_visible_or_hidden(tmp_path, visible):
    import os
    import subprocess
    import sys

    transcript = tmp_path / "screen.log"
    script = """
from pathlib import Path
import sys
from postgwas.core.pipeline_logging import print_chromosome_summary
from postgwas.core.screen_logging import ScreenSettings, record_screen
summary = {"stage_qc": {"eaf_qc": {
    "Total_number_of_variants": 10, "variants_removed": 2, "final_variants": 8,
    "strand_orientation": {"palindromic_frequency_conflict": 2},
}}}
with record_screen(ScreenSettings(sys.argv[1] == "True", Path(sys.argv[2]))):
    print_chromosome_summary(1, "study", 1, "OK", 1, "", summary, width=100)
"""
    completed = subprocess.run(
        [sys.executable, "-B", "-c", script, str(visible), str(transcript)],
        capture_output=True, text=True, check=False, timeout=30,
        env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))
    assert completed.returncode == 0, completed.stderr
    saved = " ".join(transcript.read_text().split())
    assert "Palindromic orientation disagreement : 2 removed" in saved
    assert "Total records removed : 2" in saved
    assert "Records remaining after this step : 8" in saved
    assert ("Allele alignment and frequency QC" in completed.stdout) is visible
