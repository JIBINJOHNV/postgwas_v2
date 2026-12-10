from pathlib import Path

from pydantic import field_validator

from postgwas.config.models.common import StrictModel


class PipelineValidationConfig(StrictModel):
    """Presentation of mandatory pipeline validation; no scientific defaults."""

    report_file: Path

    @field_validator("report_file")
    @classmethod
    def relative_report_file(cls, value: Path) -> Path:
        if value.is_absolute() or value == Path(".") or ".." in value.parts:
            raise ValueError("pipeline.validation.report_file must be a safe relative file path")
        return value


class PipelineGeneAnnotationConfig(StrictModel):
    file: Path | None
    output_directory: Path
    magma_file: Path
    gcta_file: Path
    scoring_file: Path

    @field_validator("output_directory", "magma_file", "gcta_file", "scoring_file")
    @classmethod
    def relative_output_directory(cls, value: Path) -> Path:
        return PipelineValidationConfig.relative_report_file(value)


class PipelineConfig(StrictModel):
    modules: list[str]
    fail_fast: bool
    stop_after: str | None = None
    validation: PipelineValidationConfig
    gene_annotation: PipelineGeneAnnotationConfig
