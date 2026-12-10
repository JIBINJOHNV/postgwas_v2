"""Configuration for the grouped scoring pipeline."""

from typing import Literal

from postgwas.config.models.modules.gene_association import GeneAssociationConfig
from postgwas.config.models.common import GenomeBuild, StrictModel
from pydantic import Field, field_validator

GeneScoringMethod = Literal["pops", "kpops"]


class GeneScoringConfig(StrictModel):
    enabled: bool
    methods: list[GeneScoringMethod] = Field(min_length=1)
    genome_build: GenomeBuild | None
    use_magma_covariates: bool | None
    remove_hla_during_training: bool | None
    verbose: bool | None
    html_report: str

    @field_validator("html_report")
    @classmethod
    def validate_report_path(cls, value):
        return GeneAssociationConfig.report_name(
            GeneAssociationConfig.safe_relative_path(value)
        )
