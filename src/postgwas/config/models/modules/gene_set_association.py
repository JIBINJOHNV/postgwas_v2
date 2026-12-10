"""Configuration for the shared pathway association workflow."""

from typing import Literal

from pydantic import Field

from postgwas.config.models.common import StrictModel

GeneSetMethod = Literal["magma", "fastbat"]


class GeneSetAssociationConfig(StrictModel):
    enabled: bool
    methods: list[GeneSetMethod] = Field(min_length=1)
    ld_reference: str | None
    gene_set_file: str | None
    gene_location_file: str | None
    genome_build: str | None
    reference_population: str | None
    window_upstream: int | None = Field(ge=0)
    window_downstream: int | None = Field(ge=0)
