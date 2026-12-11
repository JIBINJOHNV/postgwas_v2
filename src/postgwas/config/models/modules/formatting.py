from pathlib import Path
import re
from typing import Literal, get_args

from pydantic import Field, RootModel, field_validator, model_validator

from postgwas.config.models.common import (
    DelimitedTableReadConfig,
    ModuleConfig,
    StrictModel,
)
from postgwas.core.io.reports import REPORT_SECTION_SUFFIX
from postgwas.core.variant_identifiers import (
    IDENTIFIER_TEMPLATE_FIELDS,
    VariantIdentifierType,
    identifier_template_parts,
)


FormattingTarget = Literal[
    "magma", "susie", "finemap", "pred_ld", "ldsc", "mixer", "gcta_gene",
]
StudyDesignTarget = Literal["ldsc", "mixer"]
FormattingTransform = Literal[
    "negative_log10_to_raw_p", "effect_frequency_to_minor_frequency",
]
FormattingDuplicatePolicy = Literal[
    "exclude_all",
    "error",
    "lowest_p",
    "most_significant",
    "highest_maf",
    "highest_info",
]
FormattingSampleSizeRole = Literal[
    "total_sample_size",
    "effective_sample_size",
    "case_sample_size",
    "control_sample_size",
]
FormattingCustomField = Literal[
    "id", "chr", "pos", "ref", "alt", "beta", "se", "z", "lp", "p",
    "eaf", "maf", "n", "neff", "n_case", "n_control", "info",
]
FormattingCustomConstraint = Literal[
    "none", "positive", "nonnegative", "open_unit_interval",
    "closed_unit_interval",
]


class FormattingVcfFields(RootModel[dict[str, str]]):
    """Canonical table column -> bcftools query expression."""

    @model_validator(mode="after")
    def validate_projection(self):
        if not self.root:
            raise ValueError("vcf_fields must contain at least one configured field")
        invalid = [
            key for key, value in self.root.items()
            if not str(key).strip() or not str(value).strip()
        ]
        if invalid:
            raise ValueError("vcf_fields contains an empty column name or query")
        return self


class FormattingProvenanceHeaders(StrictModel):
    """PostGWAS origin markers required in a formatter input VCF."""

    version: str
    dataset_id: str
    status: str

    @field_validator("*")
    @classmethod
    def valid_metadata_name(cls, value: str) -> str:
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", value):
            raise ValueError("must be a valid VCF metadata name")
        return value

    @model_validator(mode="after")
    def unique_metadata_names(self):
        values = list(self.model_dump().values())
        if len(values) != len(set(values)):
            raise ValueError("provenance metadata names must be unique")
        return self


class FormattingInputContract(StrictModel):
    """Structural and canonical-value contract for harmonised GWAS-VCFs."""

    genome_build_metadata: str
    supported_genome_builds: list[str]
    provenance_headers: FormattingProvenanceHeaders
    chromosome_pattern: str
    allele_pattern: str

    @field_validator("genome_build_metadata")
    @classmethod
    def valid_genome_build_metadata(cls, value: str) -> str:
        if value.count("{build}") != 1 or "=" not in value:
            raise ValueError(
                "must contain {build} exactly once after a metadata name"
            )
        if value.startswith("#"):
            raise ValueError("must omit the VCF ## protocol prefix")
        metadata_name = value.split("=", 1)[0]
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", metadata_name):
            raise ValueError("must begin with a valid VCF metadata name")
        return value

    @field_validator("supported_genome_builds")
    @classmethod
    def valid_supported_builds(cls, values: list[str]) -> list[str]:
        if (
            not values
            or len(values) != len(set(values))
            or any(
                not value.strip() or value != value.strip()
                for value in values
            )
        ):
            raise ValueError("must contain unique non-empty genome builds")
        return values

    @field_validator("chromosome_pattern", "allele_pattern")
    @classmethod
    def valid_contract_pattern(cls, value: str) -> str:
        try:
            re.compile(value)
        except re.error as exc:
            raise ValueError("must be a valid regular expression") from exc
        return value


class FormattingValidationConfig(StrictModel):
    required_columns: list[str] = Field(default_factory=list)
    positive_columns: list[str] = Field(default_factory=list)
    nonnegative_columns: list[str] = Field(default_factory=list)
    open_unit_interval_columns: list[str] = Field(default_factory=list)
    closed_unit_interval_columns: list[str] = Field(default_factory=list)

    @field_validator("*")
    @classmethod
    def unique_columns(cls, values: list[str]) -> list[str]:
        if len(values) != len(set(values)):
            raise ValueError("must not contain duplicate column names")
        return values


class FormattingTableConfig(StrictModel):
    output_file: str
    include_header: bool
    columns: dict[str, str]
    transformations: dict[str, FormattingTransform] = Field(default_factory=dict)
    integer_columns: list[str] = Field(default_factory=list)
    validation: FormattingValidationConfig = Field(
        default_factory=FormattingValidationConfig
    )

    @model_validator(mode="after")
    def validate_mapping(self):
        if not self.output_file.strip():
            raise ValueError("output_file must not be empty")
        if not self.columns:
            raise ValueError("columns must contain at least one source-to-output mapping")
        unknown = sorted(set(self.transformations) - set(self.columns))
        if unknown:
            raise ValueError(
                "transformations reference unmapped source columns: %s"
                % ", ".join(unknown)
            )
        unknown = sorted(set(self.integer_columns) - set(self.columns))
        if unknown:
            raise ValueError(
                "integer_columns reference unmapped source columns: %s"
                % ", ".join(unknown)
            )
        if len(set(self.columns.values())) != len(self.columns):
            raise ValueError("output column names must be unique")
        return self


class FormattingExportConfig(StrictModel):
    output_file: str | None = None
    output_directory: str | None = None
    partition_file: str | None = None
    partition_by: str | None = None
    columns: dict[str, str] = Field(default_factory=dict)
    trait_columns: dict[Literal["binary", "quantitative"], dict[str, str]] = Field(
        default_factory=dict
    )
    trailing_columns: dict[str, str] = Field(default_factory=dict)
    transformations: dict[str, FormattingTransform] = Field(default_factory=dict)
    integer_columns: list[str] = Field(default_factory=list)
    validation: FormattingValidationConfig = Field(
        default_factory=FormattingValidationConfig
    )
    trait_required_columns: dict[
        Literal["binary", "quantitative"], list[str]
    ] = Field(default_factory=dict)
    outputs: dict[str, FormattingTableConfig] = Field(default_factory=dict)

    @model_validator(mode="after")
    def validate_export(self):
        if not self.columns and not self.outputs:
            raise ValueError("an export needs columns or named outputs")
        if self.columns and not self.output_file and not self.partition_file:
            raise ValueError("a mapped export needs output_file or partition_file")
        mapped = set(self.columns) | set(self.trailing_columns)
        for values in self.trait_columns.values():
            mapped.update(values)
        unknown = sorted(set(self.transformations) - mapped)
        if unknown:
            raise ValueError(
                "transformations reference unmapped source columns: %s"
                % ", ".join(unknown)
            )
        unknown = sorted(set(self.integer_columns) - mapped)
        if unknown:
            raise ValueError(
                "integer_columns reference unmapped source columns: %s"
                % ", ".join(unknown)
            )
        return self


class MixerFormattingConfig(StrictModel):
    minimum_info: float | None = Field(default=None, ge=0, le=1)
    minimum_sample_size_fraction: float = Field(gt=0, le=1)
    snps_only: bool
    chromosome_column: str
    position_column: str
    effect_allele_column: str
    other_allele_column: str
    sample_size_column: str
    info_column: str
    allowed_alleles: list[str]


class FormattingCanonicalColumns(StrictModel):
    chromosome: str
    position: str
    variant_id: str
    reference_allele: str
    alternate_allele: str
    resolved_variant_id: str
    negative_log10_p_value: str
    effect_allele_frequency: str
    imputation_quality: str
    total_sample_size: str
    effective_sample_size: str
    case_sample_size: str
    control_sample_size: str

    @model_validator(mode="after")
    def distinct_sample_size_columns(self):
        columns = [
            getattr(self, role)
            for role in get_args(FormattingSampleSizeRole)
        ]
        if len(columns) != len(set(columns)):
            raise ValueError(
                "sample-size roles must reference distinct canonical columns"
            )
        return self


class FormattingTraitDescription(StrictModel):
    """Trait-aware text resolved for one scientific reporting concept."""

    default: str
    binary: str | None = None
    quantitative: str | None = None

    @field_validator("default", "binary", "quantitative")
    @classmethod
    def nonempty_description(cls, value: str | None) -> str | None:
        if value is not None and not value.strip():
            raise ValueError("must not be empty")
        return value

    def resolve(self, trait_type: str | None) -> str:
        if trait_type in ("binary", "quantitative"):
            specific = getattr(self, trait_type)
            if specific is not None:
                return specific
        return self.default


class FormattingSampleSizeReportingConfig(StrictModel):
    """Canonical semantic descriptions used by screen and log reporting."""

    source_semantics: dict[
        FormattingSampleSizeRole, FormattingTraitDescription
    ]
    target_notes: dict[FormattingTarget, FormattingTraitDescription]

    @field_validator("source_semantics")
    @classmethod
    def complete_source_semantics(cls, values):
        expected = set(get_args(FormattingSampleSizeRole))
        if set(values) != expected:
            raise ValueError(
                "must describe every sample-size role exactly once: %s"
                % ", ".join(sorted(expected))
            )
        return values

    @field_validator("target_notes")
    @classmethod
    def complete_target_notes(cls, values):
        expected = set(get_args(FormattingTarget))
        if set(values) != expected:
            raise ValueError(
                "must describe every formatter target exactly once: %s"
                % ", ".join(sorted(expected))
            )
        return values


class FormattingChromosomeLabels(StrictModel):
    """Normalization used only while inspecting external reference IDs."""

    prefix_pattern: str
    aliases: dict[str, str]

    @field_validator("prefix_pattern")
    @classmethod
    def valid_prefix_pattern(cls, value: str) -> str:
        try:
            re.compile(value)
        except re.error as exc:
            raise ValueError("must be a valid regular expression") from exc
        return value

    @field_validator("aliases")
    @classmethod
    def nonempty_aliases(cls, values: dict[str, str]) -> dict[str, str]:
        if any(
            not source.strip() or not target.strip()
            for source, target in values.items()
        ):
            raise ValueError("must not contain empty chromosome labels")
        return values


class FormattingVariantIdentifierConfig(StrictModel):
    """General formatter policy for selecting downstream variant identifiers."""

    default_type: VariantIdentifierType
    target_types: dict[FormattingTarget, VariantIdentifierType]
    default_duplicate_policy: FormattingDuplicatePolicy
    target_duplicate_policies: dict[
        FormattingTarget, FormattingDuplicatePolicy
    ]
    duplicate_rank_tolerance: float = Field(ge=0, allow_inf_nan=False)
    rsid_pattern: str
    rsid_extraction_pattern: str
    unique_id_template: str

    @field_validator("rsid_pattern")
    @classmethod
    def valid_rsid_pattern(cls, value: str) -> str:
        try:
            re.compile(value)
        except re.error as exc:
            raise ValueError("must be a valid regular expression") from exc
        return value

    @field_validator("rsid_extraction_pattern")
    @classmethod
    def valid_rsid_extraction_pattern(cls, value: str) -> str:
        try:
            compiled = re.compile(value)
        except re.error as exc:
            raise ValueError("must be a valid regular expression") from exc
        if compiled.groups != 1:
            raise ValueError("must contain exactly one capturing group for the rsID")
        return value

    @field_validator("unique_id_template")
    @classmethod
    def valid_unique_id_template(cls, value: str) -> str:
        try:
            parsed = identifier_template_parts(value)
        except ValueError as exc:
            raise ValueError("must be a valid format template") from exc
        fields = [field for _, field, _, _ in parsed if field is not None]
        required = set(IDENTIFIER_TEMPLATE_FIELDS)
        if len(fields) != len(required) or set(fields) != required:
            raise ValueError(
                "must contain chromosome, position, reference_allele, and "
                "alternate_allele exactly once"
            )
        if any(
            format_spec or conversion
            for _, field, format_spec, conversion in parsed
            if field is not None
        ):
            raise ValueError("must not use conversions or format specifiers")
        return value


class FormattingLdscReferenceColumns(StrictModel):
    """Column roles in the LDSC ``--merge-alleles`` reference table."""

    variant_id: str
    allele_1: str
    allele_2: str

    @field_validator("*")
    @classmethod
    def nonempty_column(cls, value: str) -> str:
        if not value.strip():
            raise ValueError("must not be empty")
        return value

    @model_validator(mode="after")
    def unique_columns(self):
        values = list(self.model_dump().values())
        if len(values) != len(set(values)):
            raise ValueError("reference column names must be unique")
        return self


class FormattingLdscReferenceConfig(DelimitedTableReadConfig):
    """Optional HapMap3 reference used before the LDSC table is written."""

    merge_alleles_file: Path | None
    columns: FormattingLdscReferenceColumns
    maximum_columns: int = Field(ge=3)


class FormattingLdscSamplePrevalenceConfig(StrictModel):
    """Reduction applied to valid per-variant case fractions for LDSC."""

    aggregation: Literal["median", "mean"]


class FormattingCustomFieldContract(StrictModel):
    """Canonical source, transform, and validity rule for one CLI field role."""

    source: str
    transformation: FormattingTransform | None
    constraint: FormattingCustomConstraint

    @field_validator("source")
    @classmethod
    def nonempty_source(cls, value: str) -> str:
        if not value.strip():
            raise ValueError("source must not be empty")
        return value


class FormattingCustomOutputConfig(StrictModel):
    """Validated optional custom table assembled by direct CLI overrides."""

    output_file: str | None
    columns: dict[FormattingCustomField, str]
    field_contracts: dict[FormattingCustomField, FormattingCustomFieldContract]

    @property
    def active(self) -> bool:
        return self.output_file is not None

    @field_validator("field_contracts")
    @classmethod
    def complete_field_contracts(
        cls,
        values: dict[FormattingCustomField, FormattingCustomFieldContract],
    ) -> dict[FormattingCustomField, FormattingCustomFieldContract]:
        expected = set(get_args(FormattingCustomField))
        if set(values) != expected:
            missing = sorted(expected - set(values))
            extra = sorted(set(values) - expected)
            details = []
            if missing:
                details.append("missing %s" % ", ".join(missing))
            if extra:
                details.append("unknown %s" % ", ".join(extra))
            raise ValueError(
                "field_contracts must define every custom CLI field exactly "
                "once (%s)" % "; ".join(details)
            )
        return values

    @model_validator(mode="after")
    def validate_activation_and_headers(self):
        has_output = self.output_file is not None
        has_columns = bool(self.columns)
        if has_output != has_columns:
            raise ValueError(
                "custom output requires --custom-output and at least one custom "
                "column option"
            )
        if not has_output:
            return self
        if not self.output_file.strip():
            raise ValueError("custom output filename must not be empty")
        if "id" not in self.columns:
            raise ValueError("custom output requires --id NAME")
        invalid = [
            role for role, name in self.columns.items()
            if not name.strip()
            or name != name.strip()
            or any(character in name for character in "\t\r\n\0")
        ]
        if invalid:
            raise ValueError(
                "custom output column names must be non-empty, trimmed, and "
                "contain no control characters: %s" % ", ".join(invalid)
            )
        if len(set(self.columns.values())) != len(self.columns):
            raise ValueError("custom output column names must be unique")
        return self


class FormattingStudyDesign(StrictModel):
    case_count_column: str
    control_count_column: str
    required_formats: list[StudyDesignTarget]

    @field_validator("required_formats")
    @classmethod
    def complete_required_formats(
        cls, values: list[StudyDesignTarget],
    ) -> list[StudyDesignTarget]:
        expected = set(get_args(StudyDesignTarget))
        if len(values) != len(set(values)) or set(values) != expected:
            raise ValueError(
                "must contain ldsc and mixer exactly once because both formats "
                "interpret sample size using the inferred study design"
            )
        return values


class FormattingLocusProjection(StrictModel):
    """Internal pipeline contract for the shared, untransformed VCF table."""

    columns: FormattingVcfFields
    output_file: str


class FormattingRuntimeConfig(StrictModel):
    log_file: str
    html_report_file: str | None
    resolved_config_file: str
    completion_manifest_file: str
    temporary_table_prefix: str
    temporary_table_suffix: str
    atomic_output_suffix: str
    atomic_uncompressed_suffix: str
    table_delimiter: str
    input_null_values: list[str]
    output_null_value: str
    compressed_suffixes: list[str]
    io_buffer_bytes: int = Field(gt=0)
    locus_projection: FormattingLocusProjection | None = None

    @field_validator(
        "log_file", "resolved_config_file",
        "completion_manifest_file",
        "temporary_table_prefix",
        "temporary_table_suffix", "atomic_output_suffix",
        "atomic_uncompressed_suffix", "output_null_value",
    )
    @classmethod
    def nonempty_runtime_value(cls, value: str) -> str:
        if not value.strip():
            raise ValueError("must not be empty")
        return value

    @field_validator("html_report_file")
    @classmethod
    def html_report_suffix(cls, value: str | None) -> str | None:
        if value is not None and not value.endswith((".html", REPORT_SECTION_SUFFIX)):
            raise ValueError("html_report_file must end with .html or .section")
        return value

    @field_validator("table_delimiter")
    @classmethod
    def single_delimiter(cls, value: str) -> str:
        if len(value) != 1:
            raise ValueError("table_delimiter must be exactly one character")
        return value

    @field_validator("input_null_values", "compressed_suffixes")
    @classmethod
    def nonempty_unique_values(cls, values: list[str]) -> list[str]:
        if not values or len(values) != len(set(values)):
            raise ValueError("must contain unique values and must not be empty")
        return values

    @model_validator(mode="after")
    def valid_temporary_prefix(self):
        if "{dataset_id}" not in self.temporary_table_prefix:
            raise ValueError("temporary_table_prefix must contain {dataset_id}")
        if "/" in self.temporary_table_prefix or "\\" in self.temporary_table_prefix:
            raise ValueError("temporary_table_prefix must be a filename prefix")
        for suffix in (self.atomic_output_suffix, self.atomic_uncompressed_suffix):
            if "/" in suffix or "\\" in suffix:
                raise ValueError("atomic output suffixes must not contain directories")
        if self.atomic_output_suffix == self.atomic_uncompressed_suffix:
            raise ValueError("atomic output suffixes must be different")
        return self


class FormattingResolvedConfig(StrictModel):
    """Configuration paths retained in target-scoped formatter metadata."""

    common_fields: list[str]
    reporting_fields: list[str]
    format_fields: dict[FormattingTarget, list[str]]
    custom_fields: list[str]

    @field_validator("common_fields")
    @classmethod
    def unique_common_fields(cls, values: list[str]) -> list[str]:
        if not values or len(values) != len(set(values)):
            raise ValueError("common_fields must contain unique values")
        return values

    @field_validator("reporting_fields")
    @classmethod
    def unique_reporting_fields(cls, values: list[str]) -> list[str]:
        if not values or len(values) != len(set(values)):
            raise ValueError("reporting_fields must contain unique values")
        return values

    @field_validator("format_fields")
    @classmethod
    def complete_format_fields(
        cls, values: dict[FormattingTarget, list[str]],
    ) -> dict[FormattingTarget, list[str]]:
        expected = set(get_args(FormattingTarget))
        if set(values) != expected:
            raise ValueError(
                "format_fields must contain every formatter target exactly once"
            )
        for target, paths in values.items():
            if not paths or len(paths) != len(set(paths)):
                raise ValueError(
                    "format_fields.%s must contain unique values" % target
                )
            if "exports.%s" % target not in paths:
                raise ValueError(
                    "format_fields.%s must include exports.%s" % (target, target)
                )
        return values

    @field_validator("custom_fields")
    @classmethod
    def unique_custom_fields(cls, values: list[str]) -> list[str]:
        if not values or len(values) != len(set(values)):
            raise ValueError("custom_fields must contain unique values")
        if "custom_output" not in values:
            raise ValueError("custom_fields must include custom_output")
        return values


class FormattingConfig(ModuleConfig):
    formats: list[FormattingTarget]
    format_order: list[FormattingTarget]
    module_formats: dict[str, list[FormattingTarget]]
    chromosomes: list[str]
    minimum_p_value: float = Field(gt=0, le=1)
    input_contract: FormattingInputContract
    vcf_fields: FormattingVcfFields
    numeric_columns: list[str]
    canonical_columns: FormattingCanonicalColumns
    sample_size_reporting: FormattingSampleSizeReportingConfig
    chromosome_labels: FormattingChromosomeLabels
    variant_identifiers: FormattingVariantIdentifierConfig
    ldsc_reference: FormattingLdscReferenceConfig
    ldsc_sample_prevalence: FormattingLdscSamplePrevalenceConfig
    custom_output: FormattingCustomOutputConfig
    study_design: FormattingStudyDesign
    runtime: FormattingRuntimeConfig
    vcf_include_expression: str | None = None
    exports: dict[FormattingTarget, FormattingExportConfig]
    mixer: MixerFormattingConfig
    resolved_config: FormattingResolvedConfig

    @field_validator("formats", "format_order", "chromosomes")
    @classmethod
    def unique_values(cls, values: list[str]) -> list[str]:
        if len(values) != len(set(values)):
            raise ValueError("must not contain duplicate values")
        return values

    @model_validator(mode="after")
    def all_targets_have_schemas(self):
        expected = set(get_args(FormattingTarget))
        missing = sorted(expected - set(self.exports))
        if missing:
            raise ValueError("exports is missing formatter targets: %s" % ", ".join(missing))
        if set(self.format_order) != expected:
            raise ValueError("format_order must contain every formatter target exactly once")
        available = self.model_dump(mode="python", exclude={"resolved_config"})
        common_or_reporting = (
            set(self.resolved_config.common_fields)
            | set(self.resolved_config.reporting_fields)
        )
        common_reporting_overlap = (
            set(self.resolved_config.common_fields)
            & set(self.resolved_config.reporting_fields)
        )
        if common_reporting_overlap:
            raise ValueError(
                "resolved_config reporting paths repeat common paths: %s"
                % ", ".join(sorted(common_reporting_overlap))
            )
        custom_overlap = (
            set(self.resolved_config.custom_fields)
            & common_or_reporting
        )
        if custom_overlap:
            raise ValueError(
                "resolved_config custom paths repeat common/reporting paths: %s"
                % ", ".join(sorted(custom_overlap))
            )
        for target, paths in self.resolved_config.format_fields.items():
            overlap = set(paths) & (
                common_or_reporting
                | set(self.resolved_config.custom_fields)
            )
            if overlap:
                raise ValueError(
                    "resolved_config paths are repeated for %s: %s"
                    % (target, ", ".join(sorted(overlap)))
                )
        for path in [
            *self.resolved_config.common_fields,
            *self.resolved_config.reporting_fields,
            *self.resolved_config.custom_fields,
            *(
                path
                for paths in self.resolved_config.format_fields.values()
                for path in paths
            ),
        ]:
            current = available
            for part in path.split("."):
                if not isinstance(current, dict) or part not in current:
                    raise ValueError(
                        "resolved_config references an unknown field: %s" % path
                    )
                current = current[part]
        for module, formats in self.module_formats.items():
            if not module.strip():
                raise ValueError("module_formats contains an empty module name")
            if len(formats) != len(set(formats)):
                raise ValueError(
                    "module_formats.%s must not contain duplicate formats" % module
                )
        known = set(self.vcf_fields.root) | {self.canonical_columns.resolved_variant_id}
        references = set(self.numeric_columns)
        references.update(self.canonical_columns.model_dump().values())
        references.update({
            self.study_design.case_count_column,
            self.study_design.control_count_column,
        })
        references.update({
            self.mixer.chromosome_column,
            self.mixer.position_column,
            self.mixer.effect_allele_column,
            self.mixer.other_allele_column,
            self.mixer.sample_size_column,
            self.mixer.info_column,
        })
        references.update(
            contract.source
            for contract in self.custom_output.field_contracts.values()
        )
        for schema in self.exports.values():
            references.update(schema.columns)
            references.update(schema.trailing_columns)
            validation = schema.validation
            references.update(validation.required_columns)
            references.update(validation.positive_columns)
            references.update(validation.nonnegative_columns)
            references.update(validation.open_unit_interval_columns)
            references.update(validation.closed_unit_interval_columns)
            for values in schema.trait_columns.values():
                references.update(values)
            for values in schema.trait_required_columns.values():
                references.update(values)
            for output in schema.outputs.values():
                references.update(output.columns)
                references.update(output.validation.required_columns)
                references.update(output.validation.positive_columns)
                references.update(output.validation.nonnegative_columns)
                references.update(output.validation.open_unit_interval_columns)
                references.update(output.validation.closed_unit_interval_columns)
        unknown = sorted(references - known)
        if unknown:
            raise ValueError(
                "formatter schemas reference unknown canonical columns: %s"
                % ", ".join(unknown)
            )
        return self
