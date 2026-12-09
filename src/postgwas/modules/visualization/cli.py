"""Command examples for the visualization pipeline target."""


def get_visualization_pipeline_examples():
    command = "postgwas pipeline"
    selection = ("--modules visualization",)
    output_options = ("--dataset-id STUDY", "--output-directory results")
    return (
        (
            "Create separate Manhattan and QQ plots:",
            command,
            (*selection, "--vcf study.vcf.gz", *output_options),
        ),
        (
            "Keep the compressed Manhattan and QQ point tables:",
            command,
            (*selection, "--vcf study.vcf.gz", "--save-plot-data", *output_options),
        ),
        (
            "Create a QQ plot only:",
            command,
            (*selection, "--plot-type qq", "--vcf study.vcf.gz", *output_options),
        ),
        (
            "Create a Manhattan plot only:",
            command,
            (*selection, "--plot-type manhattan", "--vcf study.vcf.gz", *output_options),
        ),
        (
            "Highlight all coding consequences present in the VCF:",
            command,
            (*selection, "--vcf study_bcsq.vcf.gz", "--highlight-terms coding", *output_options),
        ),
        (
            "Highlight multiple consequences using the default INFO tag:",
            command,
            (*selection, "--vcf study_bcsq.vcf.gz",
             "--highlight-terms missense synonymous", *output_options),
        ),
        (
            "Highlight only missense variants from INFO/BCSQ:",
            command,
            (*selection, "--vcf study_bcsq.vcf.gz",
             "--consequence-info-field BCSQ", "--highlight-terms missense", *output_options),
        ),
        (
            "Plot two-count INFO/AS allelic-shift associations:",
            command,
            (*selection, "--plot-type manhattan", "--vcf study_allelic_counts.vcf.gz",
             "--allelic-shift", *output_options),
        ),
    )
