"""Regression coverage for the trait interpretation of Z-only effects."""

import pytest

from postgwas.modules.harmonisation.effect_from_z import resolve_effect_trait_type


@pytest.mark.parametrize(("configured", "sample", "expected"), [
    ("auto", {"ncase_col": "Cases", "ncontrol_col": "Controls"}, "binary"),
    ("auto", {"ncase": 400, "ncontrol_col": "Controls"}, "binary"),
    ("auto", {"ncase": 400, "ncontrol": 600}, "binary"),
    ("auto", {"ncontrol_col": "Total"}, "auto"),
    ("binary", {}, "binary"),
    ("quantitative", {"ncase": 400, "ncontrol": 600}, "quantitative"),
])
def test_resolve_effect_trait_type(configured, sample, expected):
    assert resolve_effect_trait_type(configured, sample) == expected
