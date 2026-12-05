"""The population-ranking result explains why a closest label is unavailable."""

import pytest

from postgwas.config import load_configuration
from postgwas.modules.harmonisation.population_frequency import assess_population_frequency_table
from postgwas.modules.harmonisation.service import _population_frequency_block


@pytest.mark.parametrize(("african", "comparable", "reason"), [
    ("0.2", 3, "Only one usable reference population (EUR)"),
    (".", 0, "No records have usable allele frequencies across all tested"),
])
def test_inconclusive_ranking_explains_limited_evidence(tmp_path, african, comparable, reason):
    settings = load_configuration().modules.harmonisation.population_frequency_qc.model_dump()
    settings.update(population_fields={"EUR": "%INFO/EUR", "AFR": "%INFO/AFR"},
                    minimum_comparable_variants=3)
    path = tmp_path / "af.tsv"
    path.write_text("STUDY_AF\tEUR\tAFR\n" + "".join(
        f"{frequency}\t{frequency}\t{african}\n" for frequency in ("0.1", "0.2", "0.4")
    ))
    result = assess_population_frequency_table(path, settings, delimiter="\t", null_values=["."])
    assert result["status"] == "inconclusive"
    assert result["closest_population"] is None
    assert result["comparable_variants"] == comparable
    assert result["populations"]["EUR"]["usable_frequency_pairs"] == 3
    assert reason in result["decision_reason"]
    screen = " ".join(_population_frequency_block(result).split())
    assert reason in screen
    assert "shared records=" in screen
    assert ("Pearson r=1.0000" if comparable else "Pearson r=unavailable") in screen
