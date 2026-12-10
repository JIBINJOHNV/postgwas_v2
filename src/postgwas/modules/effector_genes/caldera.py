"""Adapt validated native CALDERA results for the grouped report."""

import pandas as pd


def report_rows(context, module, credible_sets):
    schema = module.result_schema
    path = context["caldera"]["caldera_file"]
    rows = pd.read_csv(path, sep=module.input_schema.table_delimiter, dtype=str, keep_default_na=False)
    rows = rows.rename(columns={
        schema.locus_column: "Method locus",
        schema.gene_id_column: "Ensembl gene ID",
        schema.normalized_probability_column: "CALDERA probability",
    })
    native_labels = {
        locus + module.pipeline_input.locus_separator + file.name: str(file)
        for file, locus in credible_sets.items()
    }
    if len(native_labels) != len(credible_sets):
        raise ValueError("CALDERA credible-set labels are ambiguous in the fine-mapping index.")
    rows["Credible-set file"] = rows["Method locus"].map(native_labels)
    return rows[["Credible-set file", "Ensembl gene ID", "CALDERA probability"]]
