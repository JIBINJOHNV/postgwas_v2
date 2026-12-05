"""Study-gated recovery of probabilities reported as literal zero."""

from decimal import Decimal

import numpy as np

from .shared.statistics import two_sided_negative_log10_p_from_z


def configured_probability_lp(probability):
    """Use the configured decimal probability also written to converter input."""
    return float(-Decimal(str(probability)).log10())


def _gate_failure(metrics, denominator, agreement):
    if metrics["compared"] < agreement["minimum_pairs"]:
        return "zero_p_insufficient_evidence"
    required = Decimal(str(agreement["minimum_recovery_agreement_fraction"]))
    if metrics["within_tolerance"] < required * denominator:
        return "zero_p_low_agreement"
    return None


def _strong_band_gates(agreement):
    """Resolve the applicable study and statistic-source gates once per band."""
    if agreement.get("status") == "unsupported_test":
        return "zero_p_test_unsupported", ()
    bands = agreement.get("bands")
    if not bands:
        return None, ()
    overall, *strong_bands = bands
    failure = _gate_failure(overall["recovery"], overall["valid_positive_p"], agreement)
    if failure:
        return failure, ()
    gates = []
    for band in reversed(strong_bands):
        band_failure = _gate_failure(band["recovery"], band["valid_positive_p"], agreement)
        source_gates = {}
        for source, metrics in band["recovery_by_source"].items():
            source_gates[source] = (
                band_failure or _gate_failure(metrics, metrics["compared"], agreement),
                metrics["max_agreeing_lp"],
            )
        gates.append((band["minimum_lp"], band["inclusive"], source_gates))
    return None, gates


def classify_reported_zeros(supplied, beta, se, settings, agreement):
    """Return per-zero decisions and uncapped/exported LP.

    Inputs are already on the additive beta scale. Agreement is calculated on
    source-positive rows before any chromosome filtering or P replacement.
    """
    ceiling = configured_probability_lp(settings["clip_low"])
    size = supplied.size
    uncapped = np.full(size, np.nan)
    exported = np.full(size, np.nan)
    action = settings["action"]
    if action == "force-cap":
        exported.fill(ceiling)
        return ["force_capped"] * size, uncapped, exported
    if action == "reject":
        return ["zero_p_rejected"] * size, uncapped, exported
    if action != "recover":
        raise ValueError(f"Unknown reported-zero P-value action {action!r}.")

    derived = np.full(size, np.nan)
    usable = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    with np.errstate(over="ignore", invalid="ignore"):
        np.divide(beta, se, out=derived, where=usable)
        supplied_ok = np.isfinite(supplied)
        conflict = supplied_ok & np.isfinite(derived) & (
            np.abs(supplied - derived) > settings["z_absolute_tolerance"]
            + settings["z_relative_tolerance"] * np.abs(derived)
        )
    uncapped = two_sided_negative_log10_p_from_z(np.where(supplied_ok, supplied, derived))
    maximum_reported_p = settings["reporting_limit"]
    reporting_lp = configured_probability_lp(maximum_reported_p) if maximum_reported_p is not None else None
    study_failure, gates = _strong_band_gates(agreement)

    # Apply the strongest applicable configured band. A failed stronger band
    # cannot be bypassed by a larger group of less significant observations.
    candidate = np.minimum(uncapped, ceiling)
    outcome = np.full(size, study_failure or "zero_p_insufficient_evidence", dtype=object)
    eligible = np.isfinite(uncapped) & ~conflict
    if reporting_lp is not None:
        above_limit = eligible & (uncapped < reporting_lp)
        outcome[above_limit] = "zero_p_reporting_limit"
        eligible &= ~above_limit
    outcome[~np.isfinite(uncapped)] = "zero_p_no_usable_z"
    outcome[conflict] = "zero_p_conflicting_statistics"
    for cutoff, inclusive, source_gates in gates:
        selected = eligible & ((candidate >= cutoff) if inclusive else (candidate > cutoff))
        for source, source_mask in (("supplied_z", supplied_ok), ("beta_se", ~supplied_ok)):
            rows = selected & source_mask
            failure, strongest = source_gates[source]
            if failure:
                outcome[rows] = failure
            elif strongest is not None:
                supported = rows & (candidate <= strongest)
                outcome[rows & ~supported] = "zero_p_unsupported_magnitude"
                exported[supported] = candidate[supported]
                outcome[supported] = "recovered"
                outcome[supported & (uncapped > ceiling)] = "recovered_capped"
        eligible &= ~selected
    return outcome.tolist(), uncapped, exported
