"""Early Z–P agreement against original study values, before P clipping."""

import math
import sys

import numpy as np
import polars as pl

from .effect_type import OR_STANDARD_ERROR_SCALES, odds_ratio_wald_z
from .p_values import (
    LOG_P_COLUMN,
    P_VALUE_SOURCE_TEXT_KEY,
    REPORTED_ZERO_COLUMN,
    _attach_raw_source_provenance,
)
from .shared.runtime import configured_column
from .shared.statistics import two_sided_negative_log10_p_from_z

STUDY_Z_P_SECTION = "Study-wide Z–P agreement"
STUDY_Z_P_POLICY_KEYS = (
    "validation.study_z_p_enabled",
    "validation.study_z_p_strong_lp",
    "validation.study_z_p_strongest_lp",
    "validation.study_z_p_extreme_lp",
    "validation.study_z_p_minimum_pairs",
    "validation.study_z_p_batch_rows",
    "validation.study_z_p_recovery_agreement_fraction",
    "validation.beta_se_z_absolute_tolerance",
    "validation.beta_se_z_relative_tolerance",
    "pvalue.zero_action",
    "pvalue.zero_reported_max_p",
    "pvalue.clip_low",
    "validation.z_pval_tolerance_log10",
    "pvalue.se_tail",
)


def study_z_p_band_label(band):
    """Keep the screen and HTML denominator labels identical."""
    if band["minimum_lp"] is None:
        return "All positive P-values"
    operator = "≥" if band["inclusive"] else ">"
    return f"{band['label']} (LP {operator} {band['minimum_lp']:g})"


def study_z_p_test_summary(agreement):
    tolerance = agreement["tolerance_lp"]
    units = "unit" if tolerance == 1 else "units"
    return f"{agreement['model']} · {tolerance:g} LP {units}"


def _pair_metrics(parts, tolerance, minimum_pairs):
    differences = np.concatenate(parts) if parts else np.empty(0, dtype=float)
    comparable = int(differences.size)
    if not comparable:
        return {"compared": 0, "discordant": 0, "status": "no_pairs"}
    absolute = np.abs(differences)
    discordant = int(np.count_nonzero(absolute > tolerance))
    status = (
        "insufficient_pairs" if comparable < minimum_pairs
        else "discordant" if discordant else "within_tolerance"
    )
    return {
        "compared": comparable,
        "discordant": discordant,
        "discordant_fraction": discordant / comparable,
        "median_signed_lp_gap": float(np.median(differences)),
        "p95_absolute_lp_gap": float(np.quantile(absolute, 0.95)),
        "max_absolute_lp_gap": float(absolute.max()),
        "status": status,
    }


def zero_p_settings(policies):
    """Persist the effective zero-P settings used for concordance replay."""
    return {
        "action": policies.get("pvalue.zero_action"),
        "clip_low": policies.get("pvalue.clip_low"),
        "reporting_limit": policies.get("pvalue.zero_reported_max_p"),
        "z_absolute_tolerance": policies.get("validation.beta_se_z_absolute_tolerance"),
        "z_relative_tolerance": policies.get("validation.beta_se_z_relative_tolerance"),
    }


def _empty_recovery_metrics():
    return {"compared": 0, "within_tolerance": 0, "max_agreeing_lp": None}


def _accumulate_recovery(metrics, comparable, matches, observed):
    metrics["compared"] += int(np.count_nonzero(comparable))
    metrics["within_tolerance"] += int(np.count_nonzero(matches))
    if matches.any():
        strongest = float(observed[matches].max())
        previous = metrics["max_agreeing_lp"]
        metrics["max_agreeing_lp"] = strongest if previous is None else max(previous, strongest)


def _study_inputs(df, mapping, decisions):
    columns = {
        "p": configured_column(mapping, ("pval_col",), df),
        "z": configured_column(mapping, ("imp_z_col",), df),
        "effect": configured_column(mapping, ("beta_or_col", "beta_col"), df),
        "se": configured_column(mapping, ("se_col",), df),
    }
    scale = decisions.get("pvalue_type")
    effect_type = decisions.get("effect_type")
    se_scale = decisions.get("se_scale")
    can_derive_z = bool(columns["effect"] and columns["se"]) and (
        effect_type == "beta" or
        (effect_type == "odds_ratio" and se_scale in OR_STANDARD_ERROR_SCALES)
    )
    return columns, scale, effect_type, se_scale, can_derive_z


def assess_study_z_p(df, mapping, decisions, policies):
    """Measure agreement on source P values and independently supplied statistics."""
    if not policies.get("validation.study_z_p_enabled"):
        return {"status": "disabled"}
    if int(policies.get("pvalue.se_tail")) != 2:
        return {"status": "unsupported_test", "reason": "Study-wide Z–P QC uses a two-sided normal test."}
    columns, scale, effect_type, se_scale, can_derive_z = _study_inputs(df, mapping, decisions)
    if not columns["p"] or scale not in {"raw", "neglog10"}:
        return {"status": "missing_pvalue", "reason": "No original P-value column with a resolved scale."}

    source = configured_column(mapping, (P_VALUE_SOURCE_TEXT_KEY,), df) or columns["p"]
    tolerance = float(policies.get("validation.z_pval_tolerance_log10"))
    minimum_fraction = float(policies.get("validation.study_z_p_recovery_agreement_fraction"))
    minimum_pairs = int(policies.get("validation.study_z_p_minimum_pairs"))
    bands = [
        {"label": "All positive P-values", "minimum_lp": None, "inclusive": True},
        *[
            {"label": label, "minimum_lp": float(policies.get(key)), "inclusive": inclusive}
            for label, key, inclusive in (
                ("Strong P-values", "validation.study_z_p_strong_lp", True),
                ("Strongest P-values", "validation.study_z_p_strongest_lp", False),
                ("P-values", "validation.study_z_p_extreme_lp", False),
            )
        ],
    ]
    differences = [[] for band in bands]
    for band in bands:
        band["valid_positive_p"] = 0
        band["recovery"] = _empty_recovery_metrics()
        band["recovery_by_source"] = {
            "supplied_z": _empty_recovery_metrics(),
            "beta_se": _empty_recovery_metrics(),
        }
    counts = dict.fromkeys((
        "reported_zero", "missing_pvalue", "invalid_pvalue", "missing_z_for_positive_p",
        "supplied_z_pairs", "effect_se_pairs", "z_beta_se_compared", "z_beta_se_discordant",
    ), 0)
    z_absolute = float(policies.get("validation.beta_se_z_absolute_tolerance"))
    z_relative = float(policies.get("validation.beta_se_z_relative_tolerance"))
    selected = df.select(
        pl.col(source).cast(pl.String, strict=False).str.strip_chars().replace("", None).alias("source_p"),
        *[
            (pl.col(columns[key]) if columns[key] else pl.lit(None))
            .cast(pl.Float64, strict=False).alias(key)
            for key in ("z", "effect", "se")
        ],
    )
    for frame in selected.iter_slices(n_rows=int(policies.get("validation.study_z_p_batch_rows"))):
        frame = frame.with_columns(pl.col("source_p").cast(pl.Float64, strict=False).alias("p_numeric"))
        if scale == "raw":
            prepared = _attach_raw_source_provenance(frame, "p_numeric", "source_p")
            observed = -prepared[LOG_P_COLUMN].to_numpy() / math.log(10.0)
            raw = prepared["p_numeric"].to_numpy()
            normal = (raw >= sys.float_info.min) & (raw <= 1.0)
            # Direct log10 avoids a second rounding at boundaries such as
            # source P = 1e-300. Subnormals keep decimal-derived provenance.
            observed[normal] = -np.log10(raw[normal])
            zero = prepared[REPORTED_ZERO_COLUMN].to_numpy()
        else:
            observed = frame["p_numeric"].to_numpy()
            zero = np.zeros(frame.height, dtype=bool)
        valid_p = np.isfinite(observed) & (observed >= 0)
        missing_p = frame["source_p"].is_null().to_numpy()
        counts["reported_zero"] += int(np.count_nonzero(zero))
        counts["missing_pvalue"] += int(np.count_nonzero(missing_p))
        counts["invalid_pvalue"] += int(np.count_nonzero(~valid_p & ~zero & ~missing_p))

        supplied = frame["z"].to_numpy()
        supplied_ok = np.isfinite(supplied)
        derived = np.full(frame.height, np.nan)
        if can_derive_z:
            effect, se = frame["effect"].to_numpy(), frame["se"].to_numpy()
            if effect_type == "odds_ratio":
                derived = odds_ratio_wald_z(effect, se, se_scale)
            else:
                usable = np.isfinite(effect) & np.isfinite(se) & (se > 0)
                with np.errstate(over="ignore"):
                    np.divide(effect, se, out=derived, where=usable)
        derived_ok = np.isfinite(derived)
        both = supplied_ok & derived_ok
        counts["z_beta_se_compared"] += int(np.count_nonzero(both))
        with np.errstate(invalid="ignore", over="ignore"):
            conflict = both & (np.abs(supplied - derived) > z_absolute + z_relative * np.abs(derived))
        counts["z_beta_se_discordant"] += int(np.count_nonzero(conflict))
        z = np.where(supplied_ok, supplied, derived)
        implied = two_sided_negative_log10_p_from_z(z)
        comparable = valid_p & np.isfinite(implied)
        counts["missing_z_for_positive_p"] += int(np.count_nonzero(valid_p & ~comparable))
        counts["supplied_z_pairs"] += int(np.count_nonzero(comparable & supplied_ok))
        counts["effect_se_pairs"] += int(np.count_nonzero(comparable & ~supplied_ok))
        with np.errstate(invalid="ignore"):
            gap = implied - observed
        within = comparable & (np.abs(gap) <= tolerance) & ~conflict
        # Dual-source positives can independently validate beta/SE for zero
        # rows with missing reported Z. The overall numerator still uses the
        # preferred source once per row.
        derived_lp = two_sided_negative_log10_p_from_z(derived) if can_derive_z else derived
        derived_pairs = valid_p & np.isfinite(derived_lp)
        derived_within = derived_pairs & (np.abs(derived_lp - observed) <= tolerance) & ~conflict
        for band, parts in zip(bands, differences):
            cutoff = band["minimum_lp"]
            eligible = valid_p if cutoff is None else valid_p & (
                (observed >= cutoff) if band["inclusive"] else (observed > cutoff)
            )
            pairs = eligible & comparable
            agrees = eligible & within
            band["valid_positive_p"] += int(np.count_nonzero(eligible))
            _accumulate_recovery(band["recovery"], pairs, agrees, observed)
            _accumulate_recovery(
                band["recovery_by_source"]["supplied_z"],
                pairs & supplied_ok, agrees & supplied_ok, observed,
            )
            _accumulate_recovery(
                band["recovery_by_source"]["beta_se"],
                eligible & derived_pairs, eligible & derived_within, observed,
            )
            if pairs.any():
                parts.append(gap[pairs])

    for band in bands:
        recovery = band["recovery"]
        positive = band["valid_positive_p"]
        compared = recovery["compared"]
        within = recovery["within_tolerance"]
        recovery.update(
            outside_tolerance=compared - within,
            unavailable=positive - compared,
            agreement_fraction=within / positive if positive else None,
            comparable_agreement_fraction=within / compared if compared else None,
        )

    results = [
        {**band, **_pair_metrics(parts, tolerance, minimum_pairs)}
        for band, parts in zip(bands, differences)
    ]
    return {
        "status": results[0]["status"], "model": "Two-sided normal",
        "pvalue_column": columns["p"], "pvalue_scale": scale, "z_column": columns["z"],
        "effect_column": columns["effect"], "se_column": columns["se"],
        "effect_type": effect_type, "se_scale": se_scale, "input_rows": df.height,
        "tolerance_lp": tolerance, "minimum_pairs": minimum_pairs,
        "minimum_recovery_agreement_fraction": minimum_fraction, **counts,
        "bands": results,
    }
