"""Method selection for the gene association pipeline."""

from pathlib import Path
from typing import Literal

from pydantic import Field, field_validator

from postgwas.config.models.common import StrictModel

GeneAssociationMethod = Literal["magma", "fastbat_gene", "mbat_combo"]


class GeneAssociationConfig(StrictModel):
    enabled: bool
    methods: list[GeneAssociationMethod] = Field(min_length=1)
    html_report: str
    report_sections_directory: str

    @field_validator("html_report", "report_sections_directory")
    @classmethod
    def safe_relative_path(cls, value):
        path = Path(value)
        if path == Path(".") or path.is_absolute() or ".." in path.parts:
            raise ValueError("must be a relative path below the output directory")
        return value

    @field_validator("html_report")
    @classmethod
    def report_name(cls, value):
        if not value.endswith(".html") or "{dataset_id}" not in value:
            raise ValueError("must be an .html path containing {dataset_id}")
        return value

    @field_validator("methods")
    @classmethod
    def unique_methods(cls, methods):
        return list(dict.fromkeys(methods))
