"""Resolve the pipeline stages for the selected Trait Architecture methods."""

import argparse
from typing import get_args

from postgwas.config.loader import load_configuration
from postgwas.config.models.modules.trait_architecture import TraitArchitectureMethod
from postgwas.core.errors import ConfigurationError
from postgwas.core.ui import cli_option_values, help_with_default

_METHODS = get_args(TraitArchitectureMethod)
_METHOD_STAGES = {method: "heritability" if method == "ldsc" else method for method in _METHODS}


def get_method_parser(configuration=None):
    configuration = configuration or load_configuration()
    parser = argparse.ArgumentParser(add_help=False, allow_abbrev=False)
    group = parser.add_argument_group("Trait Architecture methods")
    group.add_argument(
        "--method",
        dest="trait_architecture_methods",
        nargs="+",
        choices=(*_METHODS, "all"),
        metavar="METHOD",
        default=argparse.SUPPRESS,
        help=help_with_default(
            "Select methods separated by spaces. ldsc estimates SNP heritability. "
            "mixer also estimates polygenicity and discoverability. "
            "hdl runs HDL.h2, sumher runs LDAK SumHer, and sbayess runs GCTB SBayesS. "
            "Examples: --method ldsc, --method mixer, --method ldsc mixer, "
            "or --method all.",
            " ".join(configuration.modules.trait_architecture.methods),
        ),
    )
    return parser


def resolve_methods(arguments, configuration):
    if sum(argument.split("=", 1)[0] == "--method" for argument in arguments) > 1:
        raise ConfigurationError("Provide --method once, followed by the selected methods.")
    methods = cli_option_values(arguments, "--method")
    if methods == ("all",):
        return _METHODS
    invalid = set(methods).difference(_METHODS)
    if invalid:
        raise ConfigurationError(
            "Invalid --method value: %s. Choose %s, or use all on its own."
            % (", ".join(sorted(invalid)), ", ".join(_METHODS))
        )
    return tuple(dict.fromkeys(methods or configuration.modules.trait_architecture.methods))


def method_dependencies(arguments, configuration):
    targets = cli_option_values(arguments, "--modules")
    if arguments and "trait_architecture" not in targets:
        return {}
    methods = resolve_methods(arguments, configuration)
    if "mixer" in targets and "mixer" in methods:
        raise ConfigurationError(
            "MiXeR is already selected by trait_architecture. "
            "Run the separate mixer target in another invocation for GSA-MiXeR."
        )
    return {"trait_architecture": tuple(_METHOD_STAGES[method] for method in methods)}


def get_pipeline_examples(steps):
    from postgwas.modules.ldsc.cli import get_ldsc_pipeline_examples
    from postgwas.modules.mixer.cli import get_mixer_pipeline_examples

    ldsc_examples = get_ldsc_pipeline_examples()
    selected = tuple(method for method, stage in _METHOD_STAGES.items() if stage in steps)
    if selected == ("ldsc",):
        return tuple(
            (label, command, ("--modules trait_architecture", "--method ldsc", *options[1:]))
            for label, command, options in ldsc_examples
        )
    _, command, ldsc_options = ldsc_examples[0]
    common = ("--vcf STUDY.vcf.gz", "--dataset-id STUDY", "--output-directory results")
    references = {
        "ldsc": ldsc_options[2:5],
        "mixer": get_mixer_pipeline_examples()[0][2][3:7],
        "hdl": ("--hdl-ld-directory reference/hdl", "--hdl-reference-n 335265"),
        "sumher": ("--sumher-tagging-file reference/panel.tagging",),
        "sbayess": ("--sbayess-ld-prefix reference/panel.ldm.sparse",),
    }
    return ((
        "Run Trait Architecture with the selected methods:",
        command,
        ("--modules trait_architecture", "--method " + " ".join(selected),
         *common, *(option for method in selected for option in references[method])),
    ),)
