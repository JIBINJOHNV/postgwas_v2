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
            "Highlight consequence annotations:",
            command,
            (*selection, "--vcf study_annotated.vcf.gz", "--png STUDY_csq.png", "--csq", *output_options),
        ),
        (
            "Plot two-count INFO/AS allelic-shift associations:",
            command,
            (*selection, "--plot-type manhattan", "--vcf study_allelic_counts.vcf.gz", "--pdf STUDY_as.pdf",
             "--allelic-shift", *output_options),
        ),
    )
