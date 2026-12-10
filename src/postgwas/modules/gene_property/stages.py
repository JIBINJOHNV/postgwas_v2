"""Ordered progress contract for MAGMA followed by Gene Property Analysis."""

from __future__ import annotations

from typing import Any, Mapping

from postgwas.modules.magma.reporting import (
    MAGMA_GENE_ONLY_STAGE_KEYS,
    MAGMA_STAGE_TITLES,
    magma_pipeline_progress_plan,
)


GENE_PROPERTY_STAGES = (
    "Validate the MAGMA gene-association results",
    "Validate the gene-property covariates against the MAGMA genes",
    "Run MAGMA gene-property analysis",
    "Validate and adjust the MAGMA gene-property results",
)

GENE_PROPERTY_STAGE_KEYS = (
    "gene_results",
    "covariates",
    "analysis",
    "results",
)


def gene_property_pipeline_progress_plan(args) -> dict[str, Any] | None:
    """Build the gene-only MAGMA dependency and Gene Property Analysis stage account."""
    magma_plan = magma_pipeline_progress_plan(args)
    if magma_plan is None:
        return None
    magma_stages = tuple(
        MAGMA_STAGE_TITLES[key] for key in MAGMA_GENE_ONLY_STAGE_KEYS
    )
    magma_stage_numbers = {
        key: number for number, key in enumerate(MAGMA_GENE_ONLY_STAGE_KEYS, 1)
    }
    first = len(magma_stages) + 1
    stage_numbers = {
        key: first + index
        for index, key in enumerate(GENE_PROPERTY_STAGE_KEYS)
    }
    return {
        **magma_plan,
        "kind": "gene_property",
        "label": "Gene Property Analysis pipeline execution progress",
        "stages": (*magma_stages, *GENE_PROPERTY_STAGES),
        "magma_stage_numbers": magma_stage_numbers,
        "stage_numbers": stage_numbers,
        "modules": {
            "formatter": (
                magma_stage_numbers["vcf"],
                magma_stage_numbers["variant_inputs"],
            ),
            "magma": (
                magma_stage_numbers["variant_inputs"],
                magma_stage_numbers["publish"],
            ),
            "gene_property": (first, first + len(GENE_PROPERTY_STAGES) - 1),
        },
        "deferred_completion_modules": {
            "formatter": magma_stage_numbers["variant_inputs"],
        },
    }


def gene_property_pipeline_stage_numbers(args) -> Mapping[str, int] | None:
    """Return the active Gene Property Analysis stage mapping, or ``None`` in direct mode."""
    plan = getattr(args, "_pipeline_progress_plan", None)
    if not isinstance(plan, Mapping) or plan.get("kind") != "gene_property":
        return None
    return plan["stage_numbers"]


__all__ = [
    "GENE_PROPERTY_STAGES",
    "gene_property_pipeline_progress_plan",
    "gene_property_pipeline_stage_numbers",
]
