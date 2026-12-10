"""Configuration for the shared pathway association workflow."""

from typing import Literal

from pydantic import Field, model_validator

from postgwas.config.models.common import StrictModel

from postgwas.config.models.modules.gcta_gene import GctaResultSchema
from postgwas.core.paths import validate_filename_component

GeneSetMethod = Literal["magma", "fastbat", "mbat_combo"]


class PathwayMbatConfig(StrictModel):
    output_directory: str
    output_prefix: str
    raw_result: str
    normalized_result: str
    snp_count_column: str
    result_schema: GctaResultSchema

    @model_validator(mode="after")
    def validate_outputs(self):
        names = (self.output_directory, self.output_prefix, self.raw_result, self.normalized_result)
        for name in names:
            if validate_filename_component(name, "Pathway mBAT-combo output name") != name:
                raise ValueError("Pathway mBAT-combo output names must have no surrounding whitespace.")
        if not self.raw_result.startswith(self.output_prefix + "."):
            raise ValueError("The native mBAT-combo result must share its configured output prefix.")
        if self.normalized_result.startswith(self.output_prefix + "."):
            raise ValueError("Normalized results must use a name distinct from native outputs.")
        if len(self.result_schema.identifier_columns) != 1 or self.snp_count_column not in self.result_schema.required_columns:
            raise ValueError("Pathway mBAT-combo requires a set identifier and a required SNP count column.")
        return self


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
    mbat_combo: PathwayMbatConfig
