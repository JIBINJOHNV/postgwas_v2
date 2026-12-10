"""Tests for deterministic publication of canonical docs to GitHub Wiki."""

from __future__ import annotations

import csv
import os
from pathlib import Path
import re
import subprocess
import sys
import xml.etree.ElementTree as ET

import yaml

from postgwas.config import load_configuration
from postgwas.config.models.modules.single_cell import single_cell_pipeline_dependencies
from postgwas.modules.harmonisation.sample_sheet import HarmonisationSampleSheetRow
from postgwas.pipeline.planner import (
    build_pipeline_plan,
    resolve_pipeline_dependency_overrides,
)
from postgwas.pipeline.registry import REGISTRY


REPOSITORY_ROOT = Path(__file__).parents[1]
ROOT_README = REPOSITORY_ROOT / "README.md"
BUILDER = REPOSITORY_ROOT / "tools" / "docs" / "build_wiki.py"
CLI_VALIDATOR = REPOSITORY_ROOT / "tools" / "docs" / "validate_wiki_cli.py"
POLICY_SYNCHRONIZER = (
    REPOSITORY_ROOT / "tools" / "docs" / "update_harmonisation_policies.py"
)
MODULE_TEMPLATE = REPOSITORY_ROOT / "docs" / "templates" / "module-page.md"
MANIFEST = REPOSITORY_ROOT / "docs" / "wiki.yml"
MODULE_DIRECTORY = REPOSITORY_ROOT / "docs" / "wiki" / "modules"
HARMONISATION_ORDER_SOURCE = (
    REPOSITORY_ROOT / "docs" / "wiki" / "harmonisation" / "processing-order.md"
)
HARMONISATION_ORDER_ASSET = HARMONISATION_ORDER_SOURCE.with_name(
    "harmonisation-processing-order.svg"
)
CONFIGURATION_DEFAULTS_SOURCE = (
    REPOSITORY_ROOT / "docs" / "wiki" / "reference" / "configuration-defaults.md"
)
HARMONISATION_CONFIGURATION_SOURCE = (
    REPOSITORY_ROOT / "docs" / "modules" / "harmonisation" / "configuration.md"
)
HARMONISATION_SAMPLE_SHEET_SOURCE = (
    REPOSITORY_ROOT / "docs" / "wiki" / "harmonisation" / "sample-sheet.md"
)
HARMONISATION_POLICY_SOURCE = (
    REPOSITORY_ROOT / "docs" / "wiki" / "harmonisation" / "policies.md"
)
DOCUMENTATION_HOME = REPOSITORY_ROOT / "docs" / "wiki" / "home.md"
WIKI_WORKFLOW = REPOSITORY_ROOT / ".github" / "workflows" / "wiki-docs.yml"
MODULE_HEADINGS = [
    "## On this page",
    "## Input requirements",
    "## Command examples",
    "## CLI options",
    "## Outputs",
    "## Next steps",
]


def _wiki_pages():
    manifest = yaml.safe_load(MANIFEST.read_text(encoding="utf-8"))
    return manifest["wiki"]["pages"]


def test_module_template_preserves_the_researcher_user_journey():
    template = MODULE_TEMPLATE.read_text(encoding="utf-8")
    positions = [template.index(heading) for heading in MODULE_HEADINGS]
    assert positions == sorted(positions)
    assert "What does this do? → What do I need? → How do I run it? → What do I get?" in template


def test_every_analysis_module_follows_the_standard_page_structure():
    for page in _wiki_pages():
        if page.get("section") != "Analysis Modules":
            continue
        path = REPOSITORY_ROOT / page["source"]
        text = path.read_text(encoding="utf-8")
        actual = [line for line in text.splitlines() if line.startswith("## ")]
        assert [heading for heading in actual if heading in MODULE_HEADINGS] == MODULE_HEADINGS, path
        sections = text.split("## Command examples", 1)[1].split("\n## ", 1)[0]
        assert "```" in sections and "postgwas " in sections, path
        if page["slug"] == "Pathway-Enrichment":
            assert "standalone" in sections.lower(), path
        else:
            assert re.search(r"postgwas pipeline\s+\\?\s*--modules", sections), path
        contents = text.split("## On this page", 1)[1].split("\n## ", 1)[0]
        for heading in MODULE_HEADINGS[1:]:
            title = heading.removeprefix("## ")
            anchor = title.lower().replace(" ", "-")
            assert f"- [{title}](#{anchor})" in contents, (path, title)


def test_harmonisation_guide_shows_standalone_cli_and_separate_run_configuration():
    page = next(page for page in _wiki_pages() if page["slug"] == "Harmonisation")
    guide = (REPOSITORY_ROOT / page["source"]).read_text(encoding="utf-8")
    headings = ["## Input requirements", "## Command examples", "## CLI options", "## Outputs"]
    positions = [guide.index(heading) for heading in headings]
    assert positions == sorted(positions)
    assert "## Direct mode" not in guide
    assert "## Pipeline mode" not in guide
    examples = guide.split("## Command examples", 1)[1].split("## Allele-frequency references", 1)[0]
    assert "postgwas harmonisation" in examples
    assert "--run-config" not in examples
    assert "configuration.md#create-a-run-configuration" in guide

    configuration = HARMONISATION_CONFIGURATION_SOURCE.read_text(encoding="utf-8")
    assert "--scope common" in configuration
    assert "postgwas config validate --config /project/config/harmonisation.yaml" in configuration


def test_imputation_guide_follows_harmonisation_structure_and_links_to_each_section():
    harmonisation = (REPOSITORY_ROOT / "docs/wiki/harmonisation/run-harmonisation.md").read_text(
        encoding="utf-8",
    )
    imputation = (MODULE_DIRECTORY / "imputation.md").read_text(encoding="utf-8")
    headings = re.findall(r"^## (.+)$", imputation, re.MULTILINE)
    expected = re.findall(r"^## (.+)$", harmonisation, re.MULTILINE)
    assert [heading for heading in headings if heading != "Processing steps"] == expected

    contents, body = imputation.split("## On this page\n", 1)[1].split(
        "\n## Input requirements", 1,
    )
    section_headings = re.findall(r"^(#{2,3}) (.+)$", "## Input requirements" + body, re.MULTILINE)
    expected_links = [
        (
            "  " * (len(level) - 2), label,
            re.sub(r"[^\w -]", "", label.lower()).replace(" ", "-"),
        )
        for level, label in section_headings
    ]
    assert re.findall(r"^( *)- \[([^\]]+)\]\(#([\w-]+)\)$", contents, re.MULTILINE) == expected_links
    assert set(re.findall(r"\]\(#([\w-]+)\)", body)) <= {
        anchor for _, _, anchor in expected_links
    }
    examples = imputation.split("## Command examples", 1)[1].split(
        "## Allele-frequency references", 1,
    )[0]
    recipes = re.findall(r"^postgwas [^\n]*(?:\n +--[^\n]*)*", examples, re.MULTILINE)
    pipeline_recipes = [recipe for recipe in recipes if recipe.startswith("postgwas pipeline")]
    assert pipeline_recipes
    assert len(recipes) == len(pipeline_recipes) + 1
    assert all("--modules imputation" in recipe and "--vcf " in recipe for recipe in pipeline_recipes)
    assert any(recipe.startswith("postgwas config export") for recipe in recipes)
    reference = (REPOSITORY_ROOT / "docs/wiki/reference/command-reference.md").read_text(
        encoding="utf-8",
    )
    assert "| Pipeline only | `imputation` | `imputation` |" in reference
    independent = (
        REPOSITORY_ROOT / "docs/wiki/core/running-modules-independently.md"
    ).read_text(encoding="utf-8")
    assert "`imputation`" not in independent
    assert "`postgwas pipeline --modules imputation`" in ROOT_README.read_text(encoding="utf-8")


def test_wiki_sources_validate_without_writing(tmp_path):
    output = tmp_path / "wiki"
    completed = subprocess.run(
        [sys.executable, str(BUILDER), "--check", "--output", str(output)],
        cwd=REPOSITORY_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stderr
    assert f"Wiki validated: {len(_wiki_pages())} pages" in completed.stdout
    assert not output.exists()


def test_harmonisation_wiki_preserves_the_runtime_processing_order():
    text = HARMONISATION_ORDER_SOURCE.read_text(encoding="utf-8")
    dataset_steps = [
        "#### Dataset step 1 — Check configuration, header and build resources",
        "#### Dataset step 2 — Confirm the file header and input readability",
        "#### Dataset step 3 — Read and clean the study",
        "#### Dataset step 4 — Check the parsed values",
        "#### Dataset step 5 — Determine the genome build",
        "#### Dataset step 6 — Determine strand policy and consensus",
        "#### Dataset step 7 — Determine statistic types",
        "#### Dataset step 8 — Split by chromosome",
    ]
    chromosome_steps = [
        "#### Chromosome step 1 — Load the partition",
        "#### Chromosome step 2 — Find the reference files",
        "#### Chromosome step 3 — Put effects on the BETA scale",
        "#### Chromosome step 4 — Orient alleles and obtain EAF",
        "#### Chromosome step 5 — Calculate sample size",
        "#### Chromosome step 6 — Recover BETA or SE from Z when needed",
        "#### Chromosome step 7 — Harmonise P values",
        "#### Chromosome step 8 — Derive a still-missing SE",
        "#### Chromosome step 9 — Produce the final Z score",
        "#### Chromosome step 10 — Check statistical agreement",
        "#### Chromosome step 11 — Obtain INFO",
        "#### Chromosome step 12 — Complete variant identifiers",
        "#### Chromosome step 13 — Check required output fields",
        "#### Chromosome step 14 — Export adapter input",
        "#### Chromosome step 15 — GWAS-to-VCF conversion",
        "#### Chromosome step 16 — Normalize, annotate, and lift over",
    ]
    post_merge_steps = [
        "#### Post-merge step 1 — Merge chromosome VCFs",
        "#### Post-merge step 2 — Compare population frequencies",
        "#### Post-merge step 3 — Combine side files and clean up",
        "#### Post-merge step 4 — QC assessment",
        "#### Post-merge step 5 — Finish the dataset",
    ]

    for sequence in (dataset_steps, chromosome_steps, post_merge_steps):
        positions = [text.index(heading) for heading in sequence]
        assert positions == sorted(positions)
    assert text.index(dataset_steps[3]) < text.index(
        "#### Chromosome-X reconstruction guard"
    ) < text.index(dataset_steps[4])
    assert text.index(dataset_steps[6]) < text.index(
        "#### Exact resource preflight"
    ) < text.index(dataset_steps[7])
    assert "During a harmonisation run, concordance findings are report-only." in text


def test_harmonisation_cross_page_step_and_info_contracts_match_runtime():
    configuration = HARMONISATION_CONFIGURATION_SOURCE.read_text(encoding="utf-8")
    sample_sheet = HARMONISATION_SAMPLE_SHEET_SOURCE.read_text(encoding="utf-8")

    assert "At chromosome step 04, the supplied raw frequency reference" in configuration
    assert "At\nchromosome step 03, an odds ratio is normalized" in configuration
    assert "reciprocates an odds ratio before its\nlater log conversion" not in configuration
    assert "Internal INFO takes priority when both are listed" in sample_sheet
    assert "Exactly one source is required" in sample_sheet


def test_readme_uses_current_repository_and_version_two_interfaces():
    text = ROOT_README.read_text(encoding="utf-8")

    assert "## Full User Guide" in text
    assert "](docs/wiki/home.md)" in text
    assert "JIBINJOHNV/postgwas_v2/wiki" not in text
    assert "JIBINJOHNV/postgwas.git" not in text
    assert "jibinjv/postgwas:1.3" not in text
    assert "sumstat_file" not in text
    assert "--sample-sheet studies.csv" in text


def test_harmonisation_policy_guide_preserves_the_complete_runtime_order():
    section = HARMONISATION_POLICY_SOURCE.read_text(encoding="utf-8")

    stage_headings = [
        "## Stage 1 — preflight before the large input is read",
        "## Stage 2 — eight complete-dataset steps",
        "## Stage 3 — sixteen steps repeated for every chromosome",
        "## Stage 4 — chromosome retry and row reconciliation",
        "## Stage 5 — five post-merge steps",
        "## Stage 6 — optional input-to-VCF concordance",
        "## Stage 7 — multi-dataset summary and final states",
    ]
    positions = [section.index(heading) for heading in stage_headings]
    assert positions == sorted(positions)

    def numbered_rows(first_heading: str, second_heading: str) -> list[int]:
        table = section[
            section.index(first_heading) : section.index(second_heading)
        ]
        return [
            int(value)
            for value in re.findall(r"^\| (\d+) \|", table, flags=re.MULTILINE)
        ]

    assert numbered_rows(stage_headings[1], stage_headings[2]) == list(range(1, 9))
    assert numbered_rows(stage_headings[2], stage_headings[3]) == list(range(1, 17))
    assert numbered_rows(stage_headings[4], stage_headings[5]) == list(range(1, 6))


def test_sample_sheet_guide_lists_every_column_in_schema_order():
    text = HARMONISATION_SAMPLE_SHEET_SOURCE.read_text(encoding="utf-8")
    reference = text.split("## Sample-sheet column requirements", 1)[1].split("## Worked examples", 1)[0]
    fields = re.findall(r"^\| `([a-z_]+)` \|", reference, flags=re.MULTILINE)

    assert fields == list(HarmonisationSampleSheetRow.model_fields)


def test_example_sample_sheets_use_the_current_schema():
    directory = REPOSITORY_ROOT / "examples" / "configs" / "harmonisation"
    for name in ("sample_sheet_case_control.csv", "sample_sheet_quantitative.csv"):
        with (directory / name).open(encoding="utf-8", newline="") as handle:
            fields = next(csv.reader(handle))
        assert fields == list(HarmonisationSampleSheetRow.model_fields), name
        assert "config_version" not in fields, name


def test_harmonisation_policy_guide_preserves_every_sample_sheet_field():
    text = HARMONISATION_POLICY_SOURCE.read_text(encoding="utf-8")
    start = text.index("<summary>Complete sample-sheet field contract</summary>")
    contract = text[start : text.index("</details>", start)]

    for field in HarmonisationSampleSheetRow.model_fields:
        assert f"`{field}`" in contract, field


def test_harmonisation_policy_reference_matches_canonical_yaml():
    completed = subprocess.run(
        [sys.executable, str(POLICY_SYNCHRONIZER), "--check"],
        cwd=REPOSITORY_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "Harmonisation policy reference is synchronized." in completed.stdout


def test_harmonisation_se_tail_documentation_matches_missing_cell_recovery():
    source = (
        REPOSITORY_ROOT / "src" / "postgwas" / "config" / "defaults"
        / "modules" / "harmonisation.yaml"
    )
    policy = yaml.safe_load(source.read_text(encoding="utf-8"))["policies"]["pvalue"]["se_tail"]
    text = " ".join(policy["help"].split())
    assert "chromosome step 08" in text
    assert "unresolved null cells in an existing SE column" in text
    assert "pvalue.derive_partial_missing_se is true" in text
    assert "study-supplied and Z-derived SE values are preserved" in text
    assert "pvalue.zero_missing_se separately" in text
    assert "only when the study supplies no standard-error column" not in text


def test_documentation_home_indexes_every_manifest_page_in_order():
    text = DOCUMENTATION_HOME.read_text(encoding="utf-8")
    documentation = text[text.index("## Complete documentation index") :]
    positions = []
    for page in _wiki_pages():
        source = REPOSITORY_ROOT / page["source"]
        # Home is the full documentation index; paths are relative to that page.
        link = f']({Path(os.path.relpath(source, DOCUMENTATION_HOME.parent)).as_posix()})'
        assert link in documentation, page
        positions.append(documentation.index(link))

    assert positions == sorted(positions)


def test_linked_guides_list_public_commands_and_supported_execution_modes():
    readme = ROOT_README.read_text(encoding="utf-8")
    reference = (REPOSITORY_ROOT / "docs/wiki/reference/command-reference.md").read_text(
        encoding="utf-8"
    )
    assert "](docs/wiki/reference/command-reference.md)" in readme
    for command in REGISTRY.commands():
        assert f"`{command}`" in reference or f"`postgwas {command}" in readme, command

    for command in ("harmonisation", "pathway_enrichment"):
        catalogue_row = next(
            line for line in reference.splitlines()
            if line.startswith(f"| `{command}` |") and "Standalone only" in line
        )
        assert f"| `{command}` | Standalone only |" in catalogue_row
    assert "`qc_summary`" in reference
    assert "allele_orientation" not in reference


def test_readme_prioritises_installation_and_routes_to_detailed_guides():
    text = ROOT_README.read_text(encoding="utf-8")
    headings = ["## Installation", "## Analysis Modules", "## Quick Start", "## Full User Guide"]
    positions = [text.index(heading) for heading in headings]
    assert positions == sorted(positions)
    assert "bash tools/setup/install_postgwas.sh --name postgwas" in text
    assert "](docs/wiki/harmonisation/policies.md)" in text
    assert "](docs/wiki/home.md)" in text
    assert "<!-- BEGIN GENERATED HARMONISATION POLICY REFERENCE -->" not in text
    guide = HARMONISATION_POLICY_SOURCE.read_text(encoding="utf-8")
    assert guide.count("<!-- BEGIN GENERATED HARMONISATION POLICY REFERENCE -->") == 1
    assert guide.count("<!-- END GENERATED HARMONISATION POLICY REFERENCE -->") == 1


def test_readme_connects_preparation_execution_and_result_review():
    text = ROOT_README.read_text(encoding="utf-8")
    steps = (
        "**Prepare the sample sheet.**",
        "**Prepare the harmonisation references.**",
        "**Run harmonisation.**",
        "**Review the harmonisation outputs.**",
        "**Run the downstream analysis.**",
    )
    positions = [text.index(step) for step in steps]
    assert positions == sorted(positions)
    for link in (
        "docs/wiki/harmonisation/sample-sheet.md#sample-sheet-column-requirements",
        "docs/wiki/getting-started/resource-setup.md#harmonisation-resource-tree",
        "docs/wiki/harmonisation/outputs-and-qc.md",
        "docs/wiki/getting-started/migrating-from-v1.md",
    ):
        assert f"]({link})" in text
    assert "](docs/assets/postgwas-workflow-at-a-glance.png)](#analysis-modules)" in text
    assert "## Analysis Modules" in text
    assert "](docs/assets/postgwas-workflow.html)" not in text
    workflow = (REPOSITORY_ROOT / "docs/assets/postgwas-workflow.html").read_text(encoding="utf-8")
    # The figure's Manhattan-plot step is named "Visualization" and links to
    # the module's pipeline-mode docs; the module produces a Manhattan plot
    # only (see docs/wiki/modules/visualization.md's own Limitations section --
    # it explicitly does not also produce a QQ plot), so the figure and this
    # accessible fallback link must not claim otherwise.
    assert 'aria-label="PostGWAS workflow at a glance"' in workflow
    assert 'rel="noopener">Visualization</a>' in workflow
    assert "docs/wiki/modules/visualization.md#pipeline-mode" in workflow


def test_readme_sample_sheet_summary_preserves_source_requirements():
    text = " ".join(ROOT_README.read_text(encoding="utf-8").split())
    assert "postgwas sample_sheet_generator" in text
    assert "--input-directory raw" in text
    assert "--output studies.draft.csv" in text
    assert "studies.draft.csv.mapping_review.tsv" in text
    assert "Check each mapping against the original GWAS file and study documentation" in text
    assert "For quantitative traits, use the total number of participants analysed" in text
    assert "case-control traits, provide the documented numbers of cases and controls" in text


def test_readme_dependency_table_matches_method_aware_planner():
    text = ROOT_README.read_text(encoding="utf-8")
    assert "docs/wiki/core/pipeline-workflow.md#how-the-execution-order-is-decided" in text
    guide = (REPOSITORY_ROOT / "docs/wiki/core/pipeline-workflow.md").read_text(encoding="utf-8")
    section = guide.split("## How the execution order is decided", 1)[1].split(
        "## Optional workflow stages", 1,
    )[0]
    rows = {}
    for line in section.splitlines():
        if line.startswith("| `"):
            label, plan = [cell.strip() for cell in line.strip("|").split("|")]
            rows[label] = plan.strip("`")
    public_targets = {
        name for name in REGISTRY.names()
        if REGISTRY.get(name).pipeline_enabled and REGISTRY.get(name).runner
    }
    documented_targets = {re.findall(r"`([^`]+)`", label)[0] for label in rows}
    assert documented_targets == public_targets
    for label, plan in rows.items():
        assert f"| {label} | `{plan}` |" in guide

    # Select the same methods named in the tables, not the packaged defaults.
    cases = [
        ("`locus_analysis`, `standard` only", "locus_analysis", ("--methods", "standard")),
        ("`locus_analysis`, `region`", "locus_analysis", ("--methods", "region")),
        ("`locus_analysis`, `cojo-slct`", "locus_analysis", ("--methods", "cojo-slct")),
        ("`single_cell`, `magma_celltype` or `scdrs`", "single_cell", ("--tools", "magma_celltype")),
        ("`single_cell`, `magma_celltype` or `scdrs`", "single_cell", ("--tools", "scdrs")),
        ("`single_cell`, `ldsc_celltype` only", "single_cell", ("--tools", "ldsc_celltype")),
    ]
    cases.extend(
        (
            f"`{target}`, standard clumping", target,
            ("--methods", "standard", "--finemap-method", engine),
        )
        for target in ("finemap", "caldera", "flames")
        for engine in ("susie", "finemap")
    )
    method_dependent_targets = {target for _label, target, _arguments in cases}
    cases.extend(
        (f"`{target}`", target, ())
        for target in sorted(public_targets - method_dependent_targets)
    )
    assert {label for label, _target, _arguments in cases} == set(rows)
    configuration = load_configuration()
    for label, target, arguments in cases:
        overrides = resolve_pipeline_dependency_overrides(arguments, configuration)
        if target == "single_cell":
            # The CLI resolves --tools with this shared helper after the factories.
            overrides[target] = single_cell_pipeline_dependencies(arguments[1:])
        plan = build_pipeline_plan([target], dependency_overrides=overrides)
        assert rows[label] == " → ".join(plan.steps)


def test_migration_guide_distinguishes_legacy_examples_from_current_contracts():
    guide = (
        REPOSITORY_ROOT / "docs/wiki/getting-started/migrating-from-v1.md"
    ).read_text(encoding="utf-8")
    text = " ".join(guide.split())
    for required in (
        "https://github.com/JIBINJOHNV/postgwas#readme",
        "`--config` for the harmonisation CSV | `--sample-sheet`",
        "`--defaults` for the harmonisation YAML | `--run-config`",
        "Use the current sample-sheet column names.",
        "`external_eaf_file` and `external_eaf_column`",
        "explicit `{chromosome}` path template",
        "The legacy `jibinjv/postgwas:1.3` image is not the current v2 build",
        "file existence alone is insufficient",
        "do not add headers manually",
        "does not establish numerical equivalence",
    ):
        assert required in text, required


def test_harmonisation_policy_guide_preserves_decisions_and_resource_contracts():
    text = HARMONISATION_POLICY_SOURCE.read_text(encoding="utf-8")
    for heading in (
        "## Required source choices",
        "## Module-level YAML choices outside `policies`",
        "## Complete harmonisation policy registry",
    ):
        assert heading in text
    for decision in (
        "reference_unmatched_retained_reverse_complement",
        "palindromic_ambiguous",
        "Neff = 4 / (1/Ncase + 1/Ncontrol)",
        "pvalue.zero_missing_se",
        "concordance_validation.failure.maximum_vcf_duplicate_records",
        "vcf_processing.liftover_tag_roles",
        "source-row",
    ):
        assert decision in text
    assert "](processing-order.md)" in text
    assert "](sample-sheet.md)" in text
    assert "](../../modules/harmonisation/configuration.md)" in text


def test_installation_docs_include_the_local_docker_build_and_runtime_contract():
    guide = REPOSITORY_ROOT / "docs/wiki/getting-started/installation.md"
    dockerfile = (REPOSITORY_ROOT / "Dockerfile").read_text(encoding="utf-8")
    for source in (ROOT_README, guide):
        text = source.read_text(encoding="utf-8")
        assert "docker build --platform linux/amd64 --load --tag postgwas:local ." in text
        assert "docker run --rm --platform linux/amd64 postgwas:local postgwas --help" in text
        assert "emulation" in text
        # Syntax validation only: never build an image or run an analysis here.
        blocks = re.findall(r"```(?:console|bash|shell)\n(.*?)```", text, re.DOTALL)
        for block in blocks:
            if "docker " in block:
                completed = subprocess.run(
                    ["bash", "-n"], input=block, capture_output=True,
                    text=True, check=False,
                )
                assert completed.returncode == 0, (source, completed.stderr)
    assert 'ENTRYPOINT ["/opt/conda/bin/conda", "run", "--no-capture-output", "-n", "postgwas"]' in dockerfile
    assert 'CMD ["postgwas", "--help"]' in dockerfile
    assert "RUN bash tools/setup/install_postgwas.sh --name postgwas" in dockerfile
    installer = (REPOSITORY_ROOT / "tools/setup/install_postgwas.sh").read_text(encoding="utf-8")
    assert 'bash "$script_directory/verify_mamba_installation.sh"' in installer
    assert "bash /opt/postgwas/tools/setup/verify_mamba_installation.sh" in guide.read_text(encoding="utf-8")
    assert "](docs/wiki/getting-started/installation.md#docker-installation)" in (
        ROOT_README.read_text(encoding="utf-8")
    )


def test_docker_guide_explains_mounts_resources_and_validation_limits():
    guide = (REPOSITORY_ROOT / "docs/wiki/getting-started/installation.md").read_text(
        encoding="utf-8",
    )
    for required in (
        "## Docker installation",
        "dst=/input,readonly",
        "dst=/reference,readonly",
        "dst=/output",
        '--user "$(id -u):$(id -g)"',
        "--workdir /output",
        "not a published image to pull",
        "not Docker builds or full module",
        "`.gitignore` does not",
        "--mixer-backend native",
        "--mixer-backend docker",
        "MAGMA redistribution terms",
    ):
        assert required in guide, required


def test_readme_local_links_exist():
    text = ROOT_README.read_text(encoding="utf-8")
    targets = re.findall(r"\[[^\]]+\]\(([^)]+)\)", text)

    for target in targets:
        if "://" in target or target.startswith("#"):
            continue
        relative_path = target.split("#", 1)[0]
        assert (REPOSITORY_ROOT / relative_path).exists(), target


def test_documentation_workflow_validates_without_wiki_publication():
    workflow = WIKI_WORKFLOW.read_text(encoding="utf-8")

    assert workflow.count('- "README.md"') == 2
    assert "tests/" not in workflow
    assert "name: Validate user documentation" in workflow
    assert "python tools/docs/build_wiki.py --check" in workflow
    assert "python tools/docs/update_harmonisation_policies.py --check" in workflow
    assert "python tools/docs/validate_wiki_cli.py" in workflow
    assert "publish:" not in workflow
    assert ".wiki.git" not in workflow


def test_harmonisation_wiki_visualises_execution_scope_and_variant_outcomes():
    text = HARMONISATION_ORDER_SOURCE.read_text(encoding="utf-8")

    assert "```mermaid" not in text
    assert "(harmonisation-processing-order.svg)" in text
    root = ET.fromstring(
        HARMONISATION_ORDER_ASSET.read_text(encoding="utf-8")
    )
    namespace = {"svg": "http://www.w3.org/2000/svg"}
    assert root.find("svg:title", namespace) is not None
    assert root.find("svg:desc", namespace) is not None
    labels = " ".join(root.itertext())
    assert "Once for the complete study" in labels
    assert "Repeated for every chromosome" in labels
    assert "Swapped or complement-swapped" in labels
    assert "Ambiguous or unmatched" in labels
    assert "Retain eligible rows by default" in labels
    assert "Step 15: GWAS-to-VCF conversion" in labels
    assert "Check source FASTA and record counts" in labels
    assert "(docs/wiki/harmonisation/processing-order.md#chromosome-step-15--gwas-to-vcf-conversion)" in (
        ROOT_README.read_text(encoding="utf-8")
    )
    for step in (14, 15, 16):
        assert root.find(f".//svg:rect[@id='chromosome-step-{step}']", namespace) is not None
    assert "Retry failed chromosome only" in labels
    assert "Default: stop before merging" in labels
    assert "Finalize run summary after selected studies" in labels
    assert "Optional input-to-VCF validation" in labels
    retains = root.find(".//svg:path[@id='retain-unresolved-to-checks']", namespace)
    partial = root.find(".//svg:path[@id='partial-merge-only']", namespace)
    assert retains is not None
    assert partial is not None


def test_published_wiki_uses_supported_command_names_and_config_actions():
    completed = subprocess.run(
        [sys.executable, str(CLI_VALIDATOR), "--commands-only"],
        cwd=REPOSITORY_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode == 0, completed.stdout + completed.stderr
    assert "documented commands (command names)" in completed.stdout


def test_wiki_build_creates_navigation_and_rewrites_source_links(tmp_path):
    output = tmp_path / "wiki"
    subprocess.run(
        [sys.executable, str(BUILDER), "--output", str(output)],
        cwd=REPOSITORY_ROOT,
        check=True,
        capture_output=True,
        text=True,
    )

    expected_pages = {f'{page["slug"]}.md' for page in _wiki_pages()}
    assert {path.name for path in output.iterdir()} == expected_pages | {
        ".postgwas-wiki-files",
        "_Footer.md",
        "_Sidebar.md",
        HARMONISATION_ORDER_ASSET.name,
    }
    assert (output / HARMONISATION_ORDER_ASSET.name).read_bytes() == (
        HARMONISATION_ORDER_ASSET.read_bytes()
    )
    home = (output / "Home.md").read_text(encoding="utf-8")
    assert "Generated from docs/wiki/home.md" in home
    assert "[Configuration](Configuration)" in home
    assert "core/configuration.md" not in home

    sidebar = (output / "_Sidebar.md").read_text(encoding="utf-8")
    assert sidebar.startswith("# PostGWAS User Guide\n")
    assert "- [Home](Home)" in sidebar
    assert "## Core Concepts" in sidebar
    assert "- [Logging and Reproducibility](Logging-and-Reproducibility)" in sidebar

    defaults_source = CONFIGURATION_DEFAULTS_SOURCE.read_text(encoding="utf-8")
    defaults_page = (output / "Configuration-Defaults.md").read_text(encoding="utf-8")
    assert "<!-- GENERATED: PACKAGED CONFIGURATION DEFAULTS -->" in defaults_source
    assert "<!-- GENERATED: PACKAGED CONFIGURATION DEFAULTS -->" not in defaults_page
    assert "maf_min: 0.01" in defaults_page
    assert "modules:\n  allele_orientation:" in defaults_page
    assert "  harmonisation:\n    enabled: false" in defaults_page
    assert "scientific_policy:" not in defaults_page

    imputation = (output / "Imputation.md").read_text(encoding="utf-8")
    options = imputation.split("### Re-harmonisation CLI options", 1)[1].split(
        "### YAML settings and defaults", 1,
    )[0]
    assert "<!-- GENERATED: RE-HARMONISATION CLI OPTIONS -->" not in options
    assert "| Variant scope | `--remove-mhc` | `modules.harmonisation.policies.chromosome.remove_mhc` |" in options
    assert "| Variant scope | `--palindromic-maf-min FLOAT` | `modules.harmonisation.policies.allele.palindromic_maf_min` |" in options
    assert "`--eaf-replacement-file PATH`" not in options


def test_wiki_build_is_deterministic(tmp_path):
    output = tmp_path / "wiki"
    command = [sys.executable, str(BUILDER), "--output", str(output)]
    subprocess.run(command, cwd=REPOSITORY_ROOT, check=True, capture_output=True, text=True)
    first = {
        path.name: path.read_bytes()
        for path in output.iterdir()
    }
    subprocess.run(command, cwd=REPOSITORY_ROOT, check=True, capture_output=True, text=True)
    second = {
        path.name: path.read_bytes()
        for path in output.iterdir()
    }

    assert second == first


def test_wiki_rebuild_preserves_unmanaged_files(tmp_path):
    output = tmp_path / "wiki"
    command = [sys.executable, str(BUILDER), "--output", str(output)]
    subprocess.run(command, cwd=REPOSITORY_ROOT, check=True, capture_output=True, text=True)
    unrelated = output / "user-owned.txt"
    unrelated.write_text("keep\n", encoding="utf-8")

    subprocess.run(command, cwd=REPOSITORY_ROOT, check=True, capture_output=True, text=True)

    assert unrelated.read_text(encoding="utf-8") == "keep\n"


def test_wiki_manifest_rejects_duplicate_slugs(tmp_path):
    manifest = tmp_path / "wiki.yml"
    manifest.write_text(
        """\
wiki:
  title: Invalid Wiki
  footer_source: docs/wiki/footer.md
  pages:
    - title: Home
      slug: Home
      source: docs/wiki/home.md
    - title: Duplicate
      slug: home
      source: docs/architecture.md
""",
        encoding="utf-8",
    )
    completed = subprocess.run(
        [sys.executable, str(BUILDER), "--manifest", str(manifest), "--check"],
        cwd=REPOSITORY_ROOT,
        check=False,
        capture_output=True,
        text=True,
    )

    assert completed.returncode != 0
    assert "Duplicate Wiki slug: home" in completed.stderr
