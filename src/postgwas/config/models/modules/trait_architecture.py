"""Schema for the Trait Architecture workflow selection."""

from typing import Literal

from pydantic import Field, field_validator

from postgwas.config.models.common import StrictModel

TraitArchitectureMethod = Literal["ldsc", "mixer", "hdl", "sumher", "sbayess"]


class HDLSettings(StrictModel):
    ld_directory: str | None
    reference_n: int | None = Field(gt=1)
    r_library: str | None


class SumHerSettings(StrictModel):
    tagging_file: str | None


class SBayesSSettings(StrictModel):
    ld_prefix: str | None
    chains: int = Field(ge=2)
    chain_length: int = Field(gt=0)
    burn_in: int = Field(ge=0)


class TraitArchitectureConfig(StrictModel):
    enabled: bool
    html_report_file: str = Field(pattern=r"\.html$")
    native_output_prefix: str
    native_log_file: str
    native_summary_file: str
    methods: list[TraitArchitectureMethod] = Field(min_length=1)
    hdl: HDLSettings
    sumher: SumHerSettings
    sbayess: SBayesSSettings

    @field_validator("methods")
    @classmethod
    def unique_methods(cls, methods):
        return list(dict.fromkeys(methods))
