"""Selection and report layout for the Effector Genes pipeline."""

from typing import Literal

from pydantic import Field, field_validator

from postgwas.config.models.common import StrictModel
from postgwas.config.models.modules.gene_association import GeneAssociationConfig

EffectorGeneMethod = Literal["caldera", "flames"]


class EffectorGenesConfig(StrictModel):
    enabled: bool
    methods: list[EffectorGeneMethod] = Field(min_length=1)
    html_report: str
    comparison_table: str

    @field_validator("html_report", "comparison_table")
    @classmethod
    def validate_report_path(cls, value, info):
        suffix = ".html" if info.field_name == "html_report" else ".tsv"
        if not value.endswith(suffix) or "{dataset_id}" not in value:
            raise ValueError(f"must be a {suffix} path containing {{dataset_id}}")
        return GeneAssociationConfig.safe_relative_path(value)
