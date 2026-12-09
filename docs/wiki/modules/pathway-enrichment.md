# Run Pathway Enrichment

<a id="pathway-enrichment"></a>

<a id="purpose"></a>

The standalone command queries multiple online pathway, drug-gene, and
interaction providers for one list of human gene symbols.

<a id="when-to-use-it"></a>

Use it for exploratory follow-up of a prespecified gene list. Define the list
and background independently of results and acknowledge selection/multiplicity.

## On this page

- [Input requirements](#input-requirements)
- [Command examples](#command-examples)
  - [Command syntax](#command-syntax)
  - [Direct mode](#direct-mode)
    - [Without DSigDB](#without-dsigdb)
    - [With the DSigDB gene-set resource](#with-the-dsigdb-gene-set-resource)
- [CLI options](#cli-options)
- [Outputs](#outputs)
  - [QC and logs](#qc-and-logs)
- [Next steps](#next-steps)
  - [Interpretation](#interpretation)
  - [Common problems](#common-problems)
  - [Limitations](#limitations)
  - [What the analysis does](#what-the-analysis-does)
  - [Processing steps](#processing-steps)
  - [Scientific references](#scientific-references)

## Input requirements

A delimited file with a header and gene symbols in the first column; BioGRID
API key; DAVID-registered email; optional DSigDB GMT; network access; the managed
runtime's Python/R dependencies; dataset ID and output directory.

The [all-tools installer](../getting-started/installation.md) installs this
runtime below the main environment. Activate the main PostGWAS environment and
use the ordinary command; do not manually activate an environment named
`enricher`. The launcher locates
`share/postgwas/environments/enrichment/bin/python` under the active environment,
or uses an explicitly configured `POSTGWAS_ENRICHMENT_PYTHON` override. A missing
or unusable runtime fails before provider requests begin.

## Command examples

<a id="command"></a>

### Command syntax

This is a standalone command, not a selectable pipeline target. It consumes a
gene-symbol list, not a GWAS-VCF or the complete output table of another module.
Select and document the intended genes before exporting the one-column input.

```text
postgwas pathway_enrichment --gene-input-file PATH [options]
```

### Direct mode

#### Without DSigDB

This command can query the other providers, but DSigDB cannot run without its
GMT. Its failure is reported independently; this is not an all-provider example.

```console
postgwas pathway_enrichment \
  --gene-input-file genes.tsv \
  --biogrid-key YOUR_BIOGRID_KEY \
  --david-email you@example.org \
  --dataset-id STUDY \
  --output-directory results
```

#### With the DSigDB gene-set resource

```console
postgwas pathway_enrichment \
  --gene-input-file genes.tsv \
  --biogrid-key YOUR_BIOGRID_KEY \
  --david-email you@example.org \
  --dsigdb-gmt DSigDB_All.gmt \
  --reference-set genome_protein-coding \
  --dataset-id STUDY \
  --output-directory results
```

<a id="pipeline-mode"></a>

Not supported: this is a standalone-only command. `pathway_enrichment` accepts a prespecified gene-symbol list,
not a pipeline-generated GWAS-VCF input. Use the direct command above after
selecting genes and documenting the selection criteria.

## CLI options

Run `postgwas pathway_enrichment --help` to see the options in your installed version.

<a id="parameters"></a>

The API key and DAVID email are required. DSigDB cannot run without a usable
GMT file. The command uses STRING score 400 and FDR 0.05 fallbacks.
The `--reference-set` default comes from canonical
`modules.enrichment.reference_set` YAML and is passed to DSigDB/WebGestaltR.

## Outputs

Provider folders are `omnipath/`, `dsigdb/`, `biogrid/`, `david/`, `dgidb/`,
`enrichr/`, `gprofiler/`, `toppgene/`, and `stringdb/`. Tables use provider
patterns such as `<dataset>_biogrid_interactions.tsv`, `_david_enrichment.tsv`,
`_dgidb_interactions.tsv`, `_enrichr_results.tsv`, `_gprofiler_enrichment.tsv`,
`_toppgene_enrichment.tsv`, and STRING enrichment/interaction/network files.

### QC and logs

Confirm mapped/input genes, provider release, organism, background, correction,
tested terms, API errors, and non-empty outputs separately. A final “completed”
message is not unified success.

## Next steps

### Interpretation

Providers use different databases, backgrounds, mappings, evidence, and
corrections. Their P values are not directly comparable, and provider/term
searches increase multiplicity.

### Common problems

Invalid credentials, missing DSigDB GMT, rate limits, API changes, missing
runtime, unmapped symbols, or one provider failing while others continue.

### Limitations

The provider sequence is fixed and failure-tolerant. The
`modules.enrichment.providers` configuration field does not select providers in
the current dispatcher. Provider exceptions are caught independently, so a
zero process exit or top-level completion does not certify that every provider
succeeded. Inspect each provider's diagnostics and output; distinguish a valid
empty result from a failed request. There is no unified provider-success
manifest. Installation cannot guarantee remote service availability or valid
credentials.

### What the analysis does

It reads unique symbols from the first column, dispatches automatically to the
managed isolated pathway-enrichment runtime, and independently attempts OmniPath,
DSigDB/WebGestaltR, BioGRID, DAVID, DGIdb, Enrichr, g:Profiler, ToppGene, and
STRINGdb.

### Processing steps

Detect delimiter/header, deduplicate and sort symbols, dispatch the environment,
create one provider directory, call each provider inside an exception boundary,
save returned tables/networks, and print provider counts or tracebacks.

### Scientific references

- [g:Profiler](https://doi.org/10.1093/nar/gkad347)
- [DAVID](https://david.ncifcrf.gov/)
- [BioGRID](https://thebiogrid.org/)
- [STRING](https://string-db.org/)
- [DGIdb](https://www.dgidb.org/)
- [OmniPath](https://omnipathdb.org/)
