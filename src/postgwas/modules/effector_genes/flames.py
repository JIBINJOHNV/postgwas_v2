"""Adapt validated native FLAMES results for the grouped report."""

from pathlib import Path

import pandas as pd


def report_rows(context, module, credible_sets):
    schema = module.input_schema
    outputs = context["flames"]
    index = pd.read_csv(outputs["flames_index"], sep=schema.table_delimiter, dtype=str)
    annotations = index[schema.index_annotation_column]
    credible_files = index[schema.index_filename_column].map(lambda value: str(Path(value).resolve()))
    if (annotations.duplicated().any() or credible_files.duplicated().any()
            or not set(credible_files).issubset(map(str, credible_sets))):
        raise ValueError("FLAMES annotation index does not identify unique validated credible sets.")
    rows = pd.read_csv(outputs["flames_raw_file"], sep=schema.table_delimiter, dtype=str, keep_default_na=False)
    result = module.result_schema
    rows["Credible-set file"] = rows[result.filename_column].map(dict(zip(annotations, credible_files)))
    rows = rows.rename(columns={
        result.gene_column: "Ensembl gene ID",
        result.scaled_score_column: "FLAMES scaled score",
        result.causal_column: "FLAMES prioritised",
    })
    return rows[["Credible-set file", "Ensembl gene ID", "FLAMES scaled score", "FLAMES prioritised"]]
