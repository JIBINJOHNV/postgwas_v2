"""Step 09 (per chromosome) — produce Z from BETA and SE.

Public entry point: ``derive_z_score_from_effect_and_standard_error``.

    Z = BETA / SE

A study-supplied Z score is retained. For missing values this step computes
``Z = BETA / SE`` only where BETA and SE are finite and SE is strictly positive.
The immediately following effect-
statistics step owns the six basic BETA, SE and Z checks and applies their
policies exactly once.

Logging and rejected variants
-----------------------------
Pass ``logger`` (a ``PipelineLogger``) and ``policies`` (a ``Policies``). This
calculation step never removes a variant; invalid-value rejection and its
provenance belong to step 10.

``POLICY_KEYS`` lists every policy this step reads.
"""

from typing import Any, Dict, Optional, Tuple

import polars as pl

from postgwas.core.values import optional_text

from .shared.allele_join import unused_column_name
from .shared.runtime import log_info, resolve_policies


__all__ = ["derive_z_score_from_effect_and_standard_error", "POLICY_KEYS", "STEP_LABEL"]


#: Every policy this step reads.  Pass to ``logger.step(policy_keys=...)``.
POLICY_KEYS = ()

#: The free-text step label recorded in the reject file.
STEP_LABEL = "09 z_from_beta_se"

# Shared mechanics stay outside the scientific implementation.
_info = log_info


# public entry point
# ---------------------------------------------------------------------------
def derive_z_score_from_effect_and_standard_error(
    chromosome: str,
    df: pl.DataFrame,
    sample_column_dict: dict,
    logger: Optional[Any] = None,
    policies: Optional[Any] = None,
) -> Tuple[pl.DataFrame, Dict, dict]:
    """Compute Z = BETA / SE, or retain a study-supplied Z score.

    This step performs no policy-driven filtering. A finite zero BETA produces
    Z=0; unusable inputs produce a null calculated Z and are handled once by
    :func:`effect_validation.validate_effect_statistics` in step 10.
    """
    resolve_policies(policies)
    qc_info = {"initial_variants": df.height}  # type: Dict[str, Any]

    beta_col = optional_text(sample_column_dict.get("beta_col"))
    se_col = optional_text(sample_column_dict.get("se_col"))

    # ==========================================================
    # EXISTING Z COLUMN
    # ==========================================================
    existing_z_col = optional_text(sample_column_dict.get("imp_z_col"))
    has_existing_z = existing_z_col is not None and existing_z_col in df.columns

    has_beta_se = (
        beta_col is not None
        and se_col is not None
        and beta_col in df.columns
        and se_col in df.columns
    )
    qc_info.update({
        "z_source": (
            "study_column:%s" % existing_z_col
            if has_existing_z else "calculated_from_beta_se"
        ),
        "beta_column": beta_col,
        "se_column": se_col,
    })

    # BETA and SE are required only when there is no Z score to retain.
    if not has_beta_se and not has_existing_z:
        raise ValueError(
            "Chromosome {}: a Z score cannot be produced. The effect size column "
            "('{}') and the standard error column ('{}') are not both present, and the "
            "file supplies no Z score column either.".format(chromosome, beta_col, se_col)
        )

    if has_beta_se:
        df = df.with_columns(
            pl.col(beta_col).cast(pl.Float64, strict=False),
            pl.col(se_col).cast(pl.Float64, strict=False),
        )
    recover_partial_z = has_existing_z and has_beta_se and df.get_column(existing_z_col).null_count() > 0
    if not has_existing_z or recover_partial_z:
        beta = pl.col(beta_col)
        se = pl.col(se_col)
        calculated_z = (
            pl.when(beta.is_finite() & se.is_finite() & (se > 0))
            .then(beta / se)
        )
    recovered = 0
    if has_existing_z:
        supplied_z = pl.col(existing_z_col)
        z = supplied_z.cast(pl.Float64, strict=False)
        if recover_partial_z:
            # Keep a row flag through step 10 so a calculated Z does not
            # count as independent evidence of agreement with BETA / SE.
            recovered_column = unused_column_name("__postgwas_z_recovered", df)
            eligible = supplied_z.is_null() & calculated_z.is_finite().fill_null(False)
            df = df.with_columns(eligible.alias(recovered_column))
            recovered = int(df.get_column(recovered_column).sum() or 0)
            if recovered:
                z = pl.when(pl.col(recovered_column)).then(calculated_z).otherwise(z)
                qc_info["z_recovered_column"] = recovered_column
            else:
                df = df.drop(recovered_column)
        df = df.with_columns(z.alias(existing_z_col))
        sample_column_dict["imp_z_col"] = existing_z_col
        _info(logger, "Retained supplied Z scores from '%s'; recovered %d missing values as BETA / SE."
              % (existing_z_col, recovered))
    else:
        output_z_col = unused_column_name("imp_z_col", df)
        df = df.with_columns(calculated_z.alias(output_z_col))
        sample_column_dict["imp_z_col"] = output_z_col
        _info(logger, "No study Z column was supplied; calculated Z as BETA / SE into '%s'."
              % output_z_col)

    qc_info.update({
        "z_recovered_rows": recovered,
        "z_column": sample_column_dict["imp_z_col"],
        "total_variants": df.height,
    })

    return df, qc_info, sample_column_dict
