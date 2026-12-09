import math
from typing import Literal

from pydantic import ConfigDict, Field, field_validator, model_validator

from postgwas.config.models.common import ModuleConfig


VisualizationPlotType = Literal["both", "qq", "manhattan"]


class VisualizationConfig(ModuleConfig):
    model_config = ConfigDict(allow_inf_nan=False)
    plot_type: VisualizationPlotType
    significance_threshold: float = Field(gt=0, le=1)
    suggestive_threshold: float = Field(gt=0, le=1)
    # GRCh37 and GRCh38 both define 22 primary autosomes.
    autosome_count: int = Field(gt=0, le=22)
    minimum_af: float = Field(ge=0, le=0.5)
    minimum_neglog10_p: float = Field(ge=0)
    loglog_pvalue: float = Field(gt=1)
    extreme_lp_threshold: float | None = Field(gt=0)
    extreme_lp_break: float | None = Field(gt=0)
    extreme_lp_gap_fraction: float = Field(gt=0, lt=1)
    extreme_upper_scale_ratio: float = Field(gt=0, le=1)
    maximum_height: float | None = Field(gt=0)
    chromosome_spacing: int = Field(ge=0)
    width: float = Field(gt=0)
    height: float | None = Field(gt=0)
    font_size: int = Field(gt=0)
    allelic_shift: bool
    flag_coding: bool
    highlight_min_lp: float | None = Field(ge=0)
    file_format: Literal["pdf", "png"]
    additional_plot_formats: list[Literal["png", "svg"]]
    output_file: str = Field(min_length=1)
    qq_output_file: str = Field(min_length=1)
    qq_points_file: str = Field(min_length=1)
    qq_height: float = Field(gt=0)
    qq_render_max_points: int = Field(ge=2)
    qq_point_color: str = Field(pattern=r"^#[0-9A-Fa-f]{6}$")
    qq_reference_color: str = Field(pattern=r"^#[0-9A-Fa-f]{6}$")
    qq_point_size: float = Field(gt=0)
    qq_reference_line_width: float = Field(gt=0)
    log_file: str = Field(min_length=1)
    plot_data_file: str = Field(min_length=1)
    plot_data_csv_file: str = Field(min_length=1)
    single_chromosome_height: float = Field(gt=0)
    genomewide_height: float = Field(gt=0)
    png_dpi: int = Field(gt=0)
    pvalue_field: str
    frequency_field: str
    allelic_shift_field: str
    consequence_field: str
    consequence_info_field: str
    coding_terms: list[str] = Field(min_length=1)
    coding_preset_terms: list[str] = Field(min_length=1)
    chromosome_label_policy: Literal["exact", "strip_prefix"]
    chromosome_prefix: str = Field(min_length=1)
    axis_label_rows: int = Field(ge=1)
    axis_label_angle: float = Field(ge=-90, le=90)
    axis_label_font_size: float = Field(gt=0)
    y_axis_tick_font_size: float = Field(gt=0)
    y_axis_title_font_size: float = Field(gt=0)
    axis_tick_length_pt: float = Field(ge=0)
    manhattan_axis_line_width: float = Field(gt=0)
    manhattan_point_size: float = Field(gt=0)
    manhattan_point_size_override: float | None = Field(gt=0)
    manhattan_point_stroke: float = Field(ge=0)
    manhattan_coding_point_size: float = Field(gt=0)
    caption_font_size: float = Field(gt=0)
    caption_template: str

    @property
    def effective_highlight_min_lp(self) -> float:
        if self.highlight_min_lp is not None:
            return self.highlight_min_lp
        return -math.log10(self.significance_threshold)

    @field_validator("plot_type", mode="before")
    @classmethod
    def normalize_plot_type(cls, value):
        return value.casefold() if isinstance(value, str) else value

    @field_validator("pvalue_field", "frequency_field", "allelic_shift_field", "consequence_field", "consequence_info_field")
    @classmethod
    def valid_vcf_field(cls, value):
        from postgwas.core.vcf import VCF_TAG

        if not VCF_TAG.fullmatch(value):
            raise ValueError("must be a valid VCF field name")
        return value

    @field_validator("coding_terms", "coding_preset_terms")
    @classmethod
    def valid_coding_terms(cls, values):
        if len(values) != len({value.lower() for value in values}) or any(
            not value or any(char.isspace() or char == "," for char in value)
            for value in values
        ):
            raise ValueError("consequence terms must be nonempty, unique and contain no whitespace or commas")
        return values

    @model_validator(mode="after")
    def valid_plot_ranges(self):
        if self.allelic_shift and self.plot_type != "manhattan":
            raise ValueError("--allelic-shift requires --plot-type manhattan")
        if self.allelic_shift and self.minimum_af > 0:
            raise ValueError("allelic_shift cannot be combined with minimum_af > 0")
        if (self.plot_type != "qq" and self.maximum_height is not None
                and self.maximum_height < self.minimum_neglog10_p):
            raise ValueError("maximum_height must be at least minimum_neglog10_p")
        if (self.extreme_lp_threshold is not None and self.extreme_lp_break is not None
                and self.extreme_lp_threshold <= self.extreme_lp_break):
            raise ValueError("extreme_lp_threshold must exceed extreme_lp_break")
        return self
