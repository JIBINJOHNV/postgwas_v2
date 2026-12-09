"""Publish matching HTML and CSV views of validated LDSC output evidence."""

from html import escape
from math import erfc, floor, isfinite, log, sqrt
from pathlib import Path
from statistics import NormalDist
import re
from urllib.parse import quote

from postgwas.core.io.reports import (
    WORKFLOW_REPORT_STYLES,
    write_delimited_report,
    write_html_report,
)

# These capture the pinned CBIIT LDSC log format. A missing line is unavailable
# evidence, except the documented absence of a maximum-filter line after a merge.
_MUNGING = {
    "SNPs in merge-alleles list": r"Read (\d+) SNPs for allele merge",
    "Formatter rows read": r"Read (\d+) SNPs from --sumstats file",
    "Munged rows written": r"Writing summary statistics for (\d+) SNPs",
    "Munged SNPs with nonmissing statistics": r"\((\d+) with nonmissing beta\)",
    "Excluded outside merge-alleles list": r"Removed (\d+) SNPs not in --merge-alleles",
    "Excluded for missing values": r"Removed (\d+) SNPs with missing values",
    "Excluded for INFO": r"Removed (\d+) SNPs with INFO",
    "Excluded for MAF": r"Removed (\d+) SNPs with MAF",
    "Excluded for invalid p-values": r"Removed (\d+) SNPs with out-of-bounds",
    "Excluded for variant or strand type": r"Removed (\d+) variants that were not SNPs",
    "Excluded for duplicate rsIDs": r"Removed (\d+) SNPs with duplicated rs numbers",
    "Excluded for low N": r"Removed (\d+) SNPs with N <",
    "Effective munging minimum N": r"Removed \d+ SNPs with N < (\S+)",
    "Excluded for allele mismatch": r"Removed (\d+) SNPs whose alleles did not match",
}
_REGRESSION = {
    "LDSC version": r"^\* Version (\S+)",
    "SNPs in reference LD files": r"Read reference panel LD Scores for (\d+) SNPs",
    "SNPs in regression weight files": r"Read regression weight LD Scores for (\d+) SNPs",
    "SNPs read by regression": r"Read summary statistics for (\d+) SNPs",
    "SNPs matched to reference LD": r"After merging with reference panel LD, (\d+) SNPs",
    "SNPs matched to both LD resources": r"After merging with regression SNP LD, (\d+) SNPs",
    "Two-step intercept cutoff": r"Using two-step estimator with cutoff at ([\d.eE+-]+)",
    "Mean regression chi-square": r"^Mean Chi\^2: (\S+)",
    "Lambda GC": r"^Lambda GC: (\S+)",
}
_MAXIMUM = re.compile(
    r"Removed (\d+) SNPs with chi\^2 > (\S+) \((\d+) SNPs remain\)"
)


def _capture(log, pattern, convert=str):
    match = re.search(pattern, log, re.MULTILINE)
    return convert(match[1]) if match else None


def _estimate(metrics, field):
    value = (metrics or {}).get(field, "").removeprefix("constrained to ")
    match = re.fullmatch(r"([^\s]+)(?:\s+\(([^)]+)\))?", value)
    if not match or value.startswith(("NA", "Ratio < 0")):
        return None, None
    return float(match[1]), float(match[2]) if match[2] is not None else None


def _variant_accounting(observed, auto, cutoff):
    matched = _capture(observed, _REGRESSION["SNPs matched to both LD resources"], int)
    maximum = _MAXIMUM.search(observed)
    mode = "Automatic (PostGWAS)" if auto else "Fixed" if cutoff is not None else "None"
    if auto:
        return mode, auto["cutoff"], "Z² ≤ cutoff", auto["excluded_above_cutoff"], matched
    if maximum:
        mode = mode if cutoff is not None else "Automatic (LDSC)"
        return mode, float(maximum[2]), "Z² < cutoff", int(maximum[1]), int(maximum[3])
    return mode, cutoff, None, 0 if matched is not None and cutoff is None else None, (
        matched if cutoff is None else None
    )


def _precision(scale, estimate, se):
    """Normal-approximation interval from the reported LDSC estimate and SE."""
    available = estimate is not None and se is not None and se > 0
    margin = NormalDist().inv_cdf(0.975) * se if available else None
    return {
        f"{scale} h² Z-score": round(estimate / se, 3) if available else None,
        f"{scale} h² 95% CI lower": round(estimate - margin, 6) if available else None,
        f"{scale} h² 95% CI upper": round(estimate + margin, 6) if available else None,
    }


def _heritability_p(estimate, se):
    """Two-sided normal test of h² = 0 using the printed estimate and SE."""
    if estimate is None or se is None or se <= 0:
        return None
    z = abs(estimate / se)
    p_value = erfc(z / sqrt(2))
    if p_value >= 1e-308:
        return p_value

    # Evaluate very small tails in log space to avoid float underflow.
    from scipy.special import log_ndtr

    log10_p = (log(2) + float(log_ndtr(-z))) / log(10)
    if not isfinite(log10_p):
        return "<1e-323"
    exponent = floor(log10_p)
    mantissa = 10 ** (log10_p - exponent)
    return f"{mantissa:.5g}e{exponent}"


def write_heritability_reports(
    result, prefix, module, *, dataset, prevalence_source, prevalence_comparison,
    formatter, files, include_html=True,
):
    """Write both reports inside the same staging area as the validated logs."""
    layout = module.output_layout
    html_path = Path(str(prefix) + layout.html_report_suffix)
    csv_path = Path(str(prefix) + layout.csv_summary_suffix)
    observed = Path(result["h2_observed"]).read_text(encoding="utf-8", errors="replace")
    munge = Path(result["munge_log"]).read_text(encoding="utf-8", errors="replace")
    auto = result.get("chisq_filter")
    mode, cutoff, rule, excluded, retained = _variant_accounting(
        observed, auto, module.chisq_max,
    )
    audit = result.get("regression_audit", {})
    invalid = audit.get("invalid_regression_snps")
    munging_warnings = " | ".join(re.findall(r"^WARNING[^\n]*", munge, re.MULTILINE))
    regression_warnings = " | ".join(re.findall(r"^WARNING[^\n]*", observed, re.MULTILINE))
    h2, h2_se = _estimate(result["observed_metrics"], "h2")
    liability, liability_se = _estimate(result["liability_metrics"], "h2")
    intercept, intercept_se = _estimate(result["observed_metrics"], "intercept")
    ratio = result["observed_metrics"].get("ratio")
    ratio_value, ratio_se = _estimate(result["observed_metrics"], "ratio")
    p_value = _heritability_p(audit.get("observed_h2", h2), audit.get("observed_h2_se", h2_se))
    sections = {
        "Heritability estimates": {
            "Dataset": dataset,
            "Status": "Completed",
            "Observed-scale h²": h2,
            "Observed-scale SE": h2_se,
            "Observed-scale h² p-value": p_value,
            "Heritability p-value precision": (
                "Unrounded LDSC estimate and SE" if "observed_h2" in audit
                else "Printed LDSC estimate and SE"
            ),
            **_precision("Observed-scale", h2, h2_se),
            "Liability-scale h²": liability,
            "Liability-scale SE": liability_se,
            "Liability-scale h² p-value": p_value if liability is not None else None,
            **_precision("Liability-scale", liability, liability_se),
            "Liability-scale status": "Estimated" if liability is not None else "Not requested",
            "Population prevalence": module.population_prevalence,
            "Sample prevalence": module.sample_prevalence,
            "Sample prevalence source": prevalence_source,
            "Trait type": formatter.get("trait_type"),
            "Sample-size mode": formatter.get("sample_size_mode"),
            "Formatter case fraction": formatter.get("sample_prev"),
            "Formatter case fraction aggregation": formatter.get("sample_prevalence_aggregation"),
            "SNPs contributing to formatter case fraction": formatter.get("sample_prevalence_variants"),
            "Formatter case fraction minimum": formatter.get("sample_prevalence_minimum"),
            "Formatter case fraction maximum": formatter.get("sample_prevalence_maximum"),
            "Case fraction comparison warning": (
                prevalence_comparison["exceeds_warning_threshold"] if prevalence_comparison else None
            ),
        },
        "Regression SNPs and cutoff": {
            "Chi-square cutoff mode": mode,
            "Chi-square cutoff": cutoff,
            "Chi-square retention rule": rule,
            "SNPs eligible before the cutoff": (
                auto["complete_matched_snps"] if auto else
                _capture(observed, _REGRESSION["SNPs matched to both LD resources"], int)
            ),
            "SNPs excluded by the cutoff": excluded,
            "SNPs used in regression": audit.get("regression_snps", retained),
            "Regression SNPs with complete inputs": audit.get("complete_regression_snps"),
            "Regression SNPs with invalid inputs": invalid,
            "Minimum per-SNP N in complete regression rows": audit.get("minimum_n"),
            "Maximum per-SNP N in complete regression rows": audit.get("maximum_n"),
            "Maximum matched N used for automatic cutoff": auto["maximum_n"] if auto else None,
            "SNPs unmatched or incomplete before automatic cutoff": (
                auto["excluded_unmatched_or_incomplete"] if auto else None
            ),
            **{
                name: _capture(observed, pattern, int)
                for name, pattern in _REGRESSION.items() if name.startswith("SNPs")
            },
        },
        "Formatting and munging": {
            "Input GWAS-VCF records": formatter.get("rows_in"),
            "Rows written by formatter": formatter.get("rows_out"),
            "Rows excluded by formatter": formatter.get("rows_excluded"),
            "Formatter reference-list SNPs": formatter.get("reference_variants"),
            "Formatter rows outside the reference list": formatter.get("rows_excluded_not_in_reference"),
            "Formatter rows with reference allele mismatch": formatter.get(
                "rows_excluded_reference_allele_mismatch"
            ),
            **{
                name: _capture(munge, pattern, float if name.startswith("Effective") else int)
                for name, pattern in _MUNGING.items()
            },
            "Configured minimum INFO": module.minimum_info,
            "Configured minimum MAF": module.minimum_maf,
        },
        "Regression diagnostics": {
            "Intercept": intercept,
            "Intercept SE": intercept_se,
            "Attenuation ratio": ratio_value,
            "Attenuation ratio SE": ratio_se,
            "Attenuation ratio as reported": ratio,
            **{
                name: _capture(observed, _REGRESSION[name], float)
                for name in ("Mean regression chi-square", "Lambda GC", "Two-step intercept cutoff")
            },
            "Configured intercept": module.intercept,
            "Requested jackknife blocks": module.n_blocks,
            "Use common-SNP M counts": module.use_m_5_50,
            "LDSC version": _capture(observed, _REGRESSION["LDSC version"]),
            "Reference population": module.population.value if module.population else None,
            "Genome build": module.genome_build.value if module.genome_build else None,
        },
        "Warnings and provenance": {
            "Regression input QC": (
                "Unavailable" if invalid is None else "Review" if invalid else "Pass"
            ),
            "Munging warnings": munging_warnings or None,
            "Regression warnings": regression_warnings or None,
        },
        "Input and output files": {
            name: str(path) if path is not None else None
            for name, path in files.items()
        },
    }
    row = {name: value for fields in sections.values() for name, value in fields.items()}
    write_delimited_report([row], csv_path, fieldnames=list(row), delimiter=",", null_value="")
    output = {"csv_summary": str(csv_path)}
    if include_html:
        write_html_report(render_trait_html(dataset, sections, csv_path.name), html_path)
        output["html_report"] = str(html_path)
    else:
        output["report_sections"] = sections
    return output


def _trait_method_comparison(sections, cell):
    """Show method estimates together without mixing their scales or uncertainty."""
    rows = []
    mixer_note = ""
    ldsc = sections.get("Heritability estimates")
    if ldsc:
        for scale in ("Observed-scale", "Liability-scale"):
            estimate = ldsc.get(f"{scale} h²")
            if estimate is not None:
                low = ldsc.get(f"{scale} h² 95% CI lower")
                high = ldsc.get(f"{scale} h² 95% CI upper")
                interval = f"95% CI {low:g}–{high:g}" if low is not None and high is not None else None
                rows.append(("LDSC", scale, estimate, interval, None, None, None))
    mixer = sections.get("Univariate MiXeR")
    if mixer:
        qc = sections.get("MiXeR variant accounting", {})
        mode = sections.get("MiXeR execution", {}).get("replicate_mode")
        aic = sections.get("MiXeR model fit", {}).get("mixture_vs_infinitesimal_delta_aic")
        interpretation = []
        if mode == "exploratory":
            interpretation.append("This exploratory fit is for workflow validation only.")
        if aic is not None and aic <= 0:
            interpretation.append(
                f"Fit ΔAIC {aic:.4g} does not support the finite-mixture model. "
                "Treat the MiXeR estimates as fit diagnostics."
            )
        if interpretation:
            mixer_note = f'<p class="important-note"><strong>MiXeR interpretation</strong> {escape(" ".join(interpretation))}</p>'
        mixer_note += (
            '<p class="section-note">The 90% count estimates how many variants account for '
            '90% of the model-estimated SNP heritability. Polygenicity is the estimated '
            'percentage of reference variants with non-zero effects. Discoverability is '
            'the variance of effect sizes among those variants.</p>'
        )
        counts = (
            ("Reference-compatible SNPs", "reference_compatible_variants"),
            ("Mean SNPs per fit", "fit_tag_variants_mean"),
            ("Full-data test SNPs", "variants_analysed"),
        )
        markers = " · ".join(
            f"<strong>{label}</strong> {qc[key]:,.0f}"
            for label, key in counts if qc.get(key) is not None
        )
        if markers:
            mixer_note += f'<p class="section-note">{markers}</p>'
        pi = mixer.get("polygenicity_pi")
        count = mixer.get("variants_explaining_90_percent_h2")
        stats = (mixer.get("uncertainty") or {}).get("h2") or {}
        sd = stats.get("std")
        discoverability = mixer.get("discoverability_sig2_beta")
        rows.append((
            "Univariate MiXeR", "Native scale" + (" (exploratory)" if mode == "exploratory" else ""),
            mixer.get("native_snp_heritability"),
            f"Across-fit SD {sd:.6g}" if sd is not None and mode != "exploratory" else None,
            f"{pi:.4%}" if pi is not None else None,
            f"{count:,.0f}" if count is not None else None,
            f"{discoverability:.3e}" if discoverability is not None else None,
        ))
    for method in ("HDL", "SumHer", "SBayesS"):
        values = sections.get(method)
        if not values:
            continue
        estimate = values["SNP h²"]
        se = values.get("SE")
        interval = None
        if se is not None and se > 0:
            margin = NormalDist().inv_cdf(0.975) * se
            interval = f"95% CI {estimate - margin:.6g}–{estimate + margin:.6g}"
        elif values.get("Posterior SD") is not None:
            interval = f"Posterior SD {values['Posterior SD']:.6g}"
        pi = values.get("Polygenicity π")
        rows.append((method, values["Scale"], estimate, interval,
                     f"{pi:.4%}" if pi is not None else None, None, None))
    if not rows:
        return ""
    body = "".join(
        "<tr>" + "".join(
            f"<td>{cell(format(value, '.6g') if isinstance(value, float) else value)}</td>"
            for value in row
        ) + "</tr>"
        for row in rows
    )
    return (
        '<section class="overview" aria-labelledby="method-comparison">'
        '<h2 id="method-comparison">Method comparison</h2>'
        '<div class="table-wrap"><table><thead><tr><th>Method</th><th>Scale</th>'
        '<th>SNP h²</th><th>Uncertainty</th><th>Polygenicity π</th>'
        '<th>Variants explaining 90% of SNP heritability</th><th>Discoverability</th>'
        f'</tr></thead><tbody>{body}</tbody></table></div>{mixer_note}</section>'
    )


def render_trait_html(dataset, sections, csv_name=None, *, title="LDSC heritability report",
                      compare_methods=False, field_labels=None):
    """Render one report with optional LDSC summary panels and shared sections."""
    def cell(value, link=False):
        if value is None:
            return '<span class="muted">—</span>'
        label = escape(str(value))
        if link:
            return '<a href="%s">%s</a>' % (quote(str(value)), label)
        return label

    panels = []
    navigation = []
    for index, (section_title, fields) in enumerate(sections.items(), start=1):
        linked = section_title == "Input and output files"
        rows = "".join(
            f"<tr><td>{escape((field_labels or {}).get(name, name))}</td><td>{cell(value, linked)}</td></tr>"
            for name, value in fields.items()
        )
        navigation.append(f'<li><a href="#section-{index}">{escape(section_title)}</a></li>')
        panels.append(
            f'<section class="report-section" id="section-{index}"><h3>{escape(section_title)}</h3>'
            '<table class="key-value"><thead><tr><th>Field</th><th>Value</th></tr></thead>'
            f"<tbody>{rows}</tbody></table></section>"
        )
    comparison = _trait_method_comparison(sections, cell) if compare_methods else ""
    has_ldsc = "Heritability estimates" in sections
    summary = _at_a_glance(sections, cell) if has_ldsc else ""
    overview = _overview(sections, cell) if has_ldsc else ""
    csv_button = (
        f'<a class="button" href="{quote(csv_name)}">Download LDSC CSV summary</a>'
        if csv_name else ""
    )
    notes = """<div class="provenance-note">
The two scales use the same regression SNPs. The liability estimate rescales
observed h² using sample and population prevalence. The intercept cutoff applies
only to the first step of the two-step estimator. A dash indicates unavailable
or inapplicable evidence. The merge-alleles list is normally HapMap3. SNP counts
in the reference LD files and regression weights describe their full input sets.
</div>""" if has_ldsc else ""
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{escape(dataset)} — {escape(title)}</title>
<style>{WORKFLOW_REPORT_STYLES}</style></head><body>
<header class="page-header"><p class="eyebrow">PostGWAS</p>
<h1>{escape(dataset)}</h1><p class="lede">{escape(title)}</p></header>
<main class="container">
{comparison}
{summary}
{overview}
{notes}<article class="dataset">{csv_button}
<nav class="section-nav" aria-label="Report sections"><ol>{"".join(navigation)}</ol></nav>
{"".join(panels)}</article></main></body></html>
"""


def _at_a_glance(sections, cell):
    estimates = sections["Heritability estimates"]
    snps = sections["Regression SNPs and cutoff"]
    diagnostics = sections["Regression diagnostics"]
    rows = []
    for scale in ("Observed-scale", "Liability-scale"):
        estimate = estimates[f"{scale} h²"]
        if estimate is None:
            continue
        p_value = estimates[f"{scale} h² p-value"]
        display_p = f"{p_value:.3g}" if isinstance(p_value, float) else p_value
        values = (scale, estimate, estimates[f"{scale} SE"], display_p)
        rows.append("<tr>" + "".join(f"<td>{cell(value)}</td>" for value in values) + "</tr>")
    intercept = diagnostics["Intercept"]
    se = diagnostics["Intercept SE"]
    intercept_label = (
        f"{intercept:g} (SE {se:g})" if se is not None else
        f"{intercept:g} (constrained)" if diagnostics["Configured intercept"] is not None
        else intercept
    )
    complete = snps["Regression SNPs with complete inputs"]
    precision = estimates["Heritability p-value precision"].lower()
    return (
        '<section class="overview" aria-labelledby="at-a-glance"><h2 id="at-a-glance">Heritability at a glance</h2>'
        '<div class="table-wrap"><table><thead><tr><th>Scale</th><th>SNP h²</th><th>SE</th>'
        '<th>p-value</th></tr></thead><tbody>' + "".join(rows) + '</tbody></table></div>'
        f'<p><strong>LDSC intercept</strong> {cell(intercept_label)}'
        f' · <strong>Complete regression SNPs</strong> {cell(format(complete, ",") if complete is not None else None)}</p>'
        '<p class="section-note">The p-value tests whether SNP heritability is zero. '
        f'It uses a two-sided normal approximation with Z = h² / SE from the {precision}. '
        'Liability-scale conversion preserves the same test.</p>'
        '</section>'
    )


def _overview(sections, cell):
    estimates = sections["Heritability estimates"]
    snps = sections["Regression SNPs and cutoff"]
    diagnostics = sections["Regression diagnostics"]
    warnings = sections["Warnings and provenance"]

    def formatted(value, spec=","):
        return format(value, spec) if value is not None else None

    def with_se(value, se):
        return f"{value:g} (SE {se:g})" if se is not None else formatted(value, "g")

    def precision(scale):
        low = estimates[f"{scale} h² 95% CI lower"]
        high = estimates[f"{scale} h² 95% CI upper"]
        z = estimates[f"{scale} h² Z-score"]
        return f"Approximate 95% CI {low:.4f} to {high:.4f}. Z = {z:.2f}." if z is not None else None

    def prevalence(value):
        return formatted(value, ".2%")

    cutoff = snps["Chi-square cutoff"]
    invalid = snps["Regression SNPs with invalid inputs"]
    input_status = warnings["Regression input QC"]
    intercept_constrained = diagnostics["Configured intercept"] is not None
    mean_chisq = diagnostics["Mean regression chi-square"]
    rows = (
        ("Observed-scale SNP h²", with_se(estimates["Observed-scale h²"], estimates["Observed-scale SE"]),
         precision("Observed-scale"),
         "Negative estimate. Review precision and GWAS inputs."
         if estimates["Observed-scale h²"] is not None and estimates["Observed-scale h²"] < 0 else None),
        ("Liability-scale SNP h²", with_se(estimates["Liability-scale h²"], estimates["Liability-scale SE"]),
         precision("Liability-scale"), None if estimates["Liability-scale h²"] is not None else "Not requested"),
        ("Regression SNPs with complete inputs", formatted(snps["Regression SNPs with complete inputs"]),
         "Finite χ², LD score and regression weight, with finite positive per-SNP N.",
         input_status),
        ("SNPs used in regression", formatted(snps["SNPs used in regression"]),
         "Final SNP count after LD matching and the regression χ² cutoff.",
         f"{invalid:,} with invalid inputs" if invalid else None),
        ("Regression χ² cutoff", formatted(cutoff, "g") if cutoff is not None else snps["Chi-square cutoff mode"],
         snps["Chi-square retention rule"], None),
        ("SNPs excluded by χ² cutoff", formatted(snps["SNPs excluded by the cutoff"]),
         "Excludes only removals attributed to the regression cutoff.", None),
        ("Mean regression χ²", mean_chisq,
         "Average GWAS association signal. Values near 1 suggest weak signal.",
         "No positive mean χ² inflation" if mean_chisq is not None and mean_chisq <= 1 else None),
        ("LDSC intercept", with_se(diagnostics["Intercept"], diagnostics["Intercept SE"]),
         "Fixed by the analysis settings." if intercept_constrained else
         "Excess above 1 estimates inflation attributed to the intercept under the LDSC model.",
         "Constrained" if intercept_constrained else None),
        ("Attenuation ratio", with_se(diagnostics["Attenuation ratio"], diagnostics["Attenuation ratio SE"]),
         "Unavailable as a confounding diagnostic with a constrained intercept." if intercept_constrained else
         "Fraction of mean χ² inflation attributed to the intercept. The ratio can be unstable when mean χ² is near 1.",
         diagnostics["Attenuation ratio as reported"] if diagnostics["Attenuation ratio"] is None else None),
        ("Lambda GC", diagnostics["Lambda GC"],
         "Median-based inflation measure. Polygenic signal can also increase it.", None),
        ("Per-SNP N range", (
            f'{snps["Minimum per-SNP N in complete regression rows"]:,.3f} to '
            f'{snps["Maximum per-SNP N in complete regression rows"]:,.3f}'
        ) if snps["Minimum per-SNP N in complete regression rows"] is not None else None,
         "Sample-size values among complete regression SNPs.", None),
        ("Population prevalence", prevalence(estimates["Population prevalence"]),
         "Population case fraction assumed for liability-scale conversion.", None),
        ("Sample prevalence", prevalence(estimates["Sample prevalence"]),
         "Case fraction used for liability-scale conversion.",
         "Differs from formatter estimate beyond the configured tolerance"
         if estimates["Case fraction comparison warning"] else None),
        ("LDSC warnings", None, "Warnings emitted by munging or regression.",
         " | ".join(filter(None, (warnings["Munging warnings"], warnings["Regression warnings"])))
         or "None reported"),
    )
    body = "".join("<tr>" + "".join(f"<td>{cell(value)}</td>" for value in row) + "</tr>" for row in rows)
    return (
        '<section class="overview" aria-labelledby="results-overview"><h2 id="results-overview">Results and QC</h2>'
        '<div class="table-wrap"><table><thead><tr><th>Metric</th><th>Value</th>'
        '<th>Interpretation</th><th>QC or warning</th></tr></thead>'
        f'<tbody>{body}</tbody></table></div></section>'
    )
