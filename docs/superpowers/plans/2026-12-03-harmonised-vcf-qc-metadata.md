# Harmonised GWAS-VCF QC metadata implementation plan

**Goal.** Make the final GWAS-VCFs carry a compact, auditable summary of the QC performed on each output.

**Architecture.** Keep merge-time provenance and add a compact QC summary at dataset finalization. Build the summary from the reconciled input and adapter counts, indexed VCF counts, and structured post-merge results. The QC rules and detailed evidence continue to live in the shared QC assessment and reports.

## What PostGWAS writes today

- The merge records the coordinate build, source build, liftover status, input and reference files, strand decision, allele-frequency and imputation-score provenance, effect and SE transformations, P-value representation, effective sample size, and run-manifest path. The header's creation status describes structural validation at merge time.
- The variant records already carry GWAS statistics such as effect, SE, P-value representation, allele frequency, imputation score and effective sample size. They can also carry reference-population AF and local consequence annotations.
- After merging, PostGWAS runs the frequency comparison and virtual QC on the **input-build merged VCF**. The virtual subset uses the union of exclusions across active rules. The resulting JSON, CSV, TSV and HTML reports contain exact counts and rule details. Optional input-to-VCF concordance runs later on the same input-build VCF.

[Current outputs and QC](../../wiki/harmonisation/outputs-and-qc.md) · [Processing order](../../wiki/harmonisation/processing-order.md) · [Existing VCF provenance](../../modules/harmonisation/configuration.md#merged-vcf-scientific-provenance)

## Proposed VCF header

Illustrative input-build VCF. The 83 current header fields and their example values were rendered by the existing PostGWAS code using the repository's two-chromosome test case for external EAF, external INFO, odds ratios and input −log10(P). The `/example` paths are synthetic. The 17 proposed fields show illustrative counts and QC results with the same population comparison panel as the provenance example.

Keep standard VCF metadata first, including the file format, coordinate build, contigs and INFO/FORMAT declarations. Put all configured PostGWAS provenance and the new counts and QC together as the final metadata block immediately before the `#CHROM` line. Preserve the existing configured field names and values. Order the block by dataset and build, resources and scientific provenance, then QC settings and similarity results. Put all variant-count fields last, including input and GWAS-to-VCF row counts, per-build VCF records and SNVs, population coverage, reference mismatches and total QC passes. Keep existing standard metadata and variant records in place.

```vcf
##fileformat=VCFv4.2
##genome_build=GRCh37
##contig=<ID=1,length=1000000>
##INFO=<ID=AF,Number=A,Type=Float,Description="Study alternate allele frequency">
##INFO=<ID=EUR,Number=A,Type=Float,Description="Reference EUR alternate allele frequency">
##FORMAT=<ID=AF,Number=A,Type=Float,Description="Study alternate allele frequency">
##FORMAT=<ID=SI,Number=A,Type=Float,Description="Imputation quality">
##FORMAT=<ID=LP,Number=A,Type=Float,Description="Minus log10 p-value">
##FORMAT=<ID=ES,Number=A,Type=Float,Description="Effect size relative to ALT">
##FORMAT=<ID=SE,Number=A,Type=Float,Description="Standard error">
##FORMAT=<ID=EZ,Number=A,Type=Float,Description="Z-score">
##FORMAT=<ID=NEF,Number=A,Type=Integer,Description="Effective sample size">
##postgwas_version="1.0.0"
##postgwas_dataset_id="study"
##postgwas_input_file="/example/study.tsv.gz"
##postgwas_resource_directory="/example/resources"
##postgwas_output_directory="/example/output"
##postgwas_dataset_output_directory="/example/output/study/harmonisation"
##postgwas_run_manifest="/example/output/study/harmonisation/study_run_manifest.json"
##postgwas_vcf_created_at="2026-12-03T21:32:44-05:00"
##postgwas_vcf_status="created and structurally validated"
##postgwas_input_genome_build="GRCh37"
##postgwas_output_genome_build="GRCh37"
##postgwas_liftover="Not applied"
##postgwas_resolved_resource_files="/example/resources/GRCh37_1000G_freq_chr1.tsv.gz | /example/resources/GRCh37_1000G_freq_chr2.tsv.gz | /example/resources/GRCh37_1000G_chr1.vcf.gz | /example/resources/GRCh37_1000G_chr2.vcf.gz | /example/resources/study_eaf_chr1.tsv.gz | /example/resources/study_eaf_chr2.tsv.gz | /example/resources/study_info_chr1.tsv.gz | /example/resources/study_info_chr2.tsv.gz | /example/resources/dbsnp_chr1.vcf.gz | /example/resources/dbsnp_chr2.vcf.gz | /example/resources/GRCh37.fa | /example/resources/GRCh38.fa | /example/resources/genes_GRCh37.gff3.gz | /example/resources/GRCh37_to_GRCh38.chain.gz"
##postgwas_source_fasta_files="/example/resources/GRCh37.fa"
##postgwas_target_fasta_files="/example/resources/GRCh38.fa"
##postgwas_liftover_chain_files="/example/resources/GRCh37_to_GRCh38.chain.gz"
##postgwas_annotation_files="/example/resources/genes_GRCh37.gff3.gz"
##postgwas_consequence_annotation="local_per_record"
##postgwas_dbsnp_reference_files="/example/resources/dbsnp_chr1.vcf.gz | /example/resources/dbsnp_chr2.vcf.gz"
##postgwas_strand_consensus="forward"
##postgwas_strand_reference_column="EUR"
##postgwas_strand_reference_files="/example/resources/GRCh37_1000G_freq_chr1.tsv.gz | /example/resources/GRCh37_1000G_freq_chr2.tsv.gz"
##postgwas_af_source="external user-provided reference"
##postgwas_af_input_column="EAF"
##postgwas_af_native_input_column="not_provided"
##postgwas_af_initial_source="external user-provided reference proxy; not study-measured AF"
##postgwas_af_initial_reference_files="/example/resources/study_eaf_chr1.tsv.gz | /example/resources/study_eaf_chr2.tsv.gz"
##postgwas_af_input_type="effect_allele_frequency"
##postgwas_af_type_decision="external source declared as effect allele frequency"
##postgwas_af_reference_template="/example/resources/study_eaf_chr{chromosome}.tsv.gz"
##postgwas_af_reference_files="/example/resources/study_eaf_chr1.tsv.gz | /example/resources/study_eaf_chr2.tsv.gz"
##postgwas_af_reference_column="EAF"
##postgwas_af_harmonisation="Reference frequency aligned to the working effect allele"
##postgwas_af_swapped_formula="Reference REF AF = 1 - sum(all distinct ALT AF) at supported complete sites; bundled converter allele swaps retain 1-AF"
##postgwas_af_output_field="FORMAT/AF"
##postgwas_info_source="external user-provided reference"
##postgwas_info_input_column="INFO"
##postgwas_info_reference_template="/example/resources/study_info_chr{chromosome}.tsv.gz"
##postgwas_info_reference_files="/example/resources/study_info_chr1.tsv.gz | /example/resources/study_info_chr2.tsv.gz"
##postgwas_info_fixed_value="not_provided"
##postgwas_info_matching="Matched by chromosome, position and direct or swapped alleles"
##postgwas_info_swapped_action="INFO value retained unchanged for an allele-swapped match"
##postgwas_info_interpretation="External reference proxy; not a study-measured imputation-quality score; MaCH Rsq scale; values through the configured maximum 2 were retained without standard-INFO rescaling; decision automatically resolved from the complete source"
##postgwas_info_output_field="FORMAT/SI"
##postgwas_effect_input_column="OR"
##postgwas_effect_input_type="odds_ratio"
##postgwas_effect_type_decision="automatically detected"
##postgwas_effect_source="study column"
##postgwas_effect_harmonisation="Converted supplied odds ratios to log-odds BETA"
##postgwas_effect_formula="BETA = ln(OR)"
##postgwas_effect_orientation="Relative to the final VCF ALT allele"
##postgwas_effect_output_field="FORMAT/ES"
##postgwas_effect_output_scale="log-odds BETA"
##postgwas_se_input_column="SE"
##postgwas_se_source="study column; null cells configured for recovery from harmonised BETA and raw P-value"
##postgwas_se_input_scale="log-odds"
##postgwas_se_scale_decision="dataset-level Z/P-value cross-check"
##postgwas_se_harmonisation="Supplied SE retained without scale conversion; remaining null cells recovered where BETA and P were usable"
##postgwas_se_formula="No SE-scale conversion; remaining missing |Z| = -ndtri_exp(ln(P)-ln(2)); SE = abs(BETA/Z)"
##postgwas_se_output_field="FORMAT/SE"
##postgwas_z_input_column="not_provided"
##postgwas_z_source="derived from harmonised BETA and SE"
##postgwas_z_harmonisation="Calculated from harmonised BETA and SE"
##postgwas_z_formula="Z = BETA / SE"
##postgwas_z_output_field="FORMAT/EZ"
##postgwas_pvalue_input_column="NEG_LOG10_P"
##postgwas_pvalue_input_scale="-log10(P)"
##postgwas_pvalue_scale_decision="automatically detected"
##postgwas_pvalue_harmonisation="Converted supplied -log10(P) values to raw P where representable; preserved exact text and ln(P) below Float64"
##postgwas_pvalue_harmonisation_formula="P = 10^(-input)"
##postgwas_pvalue_vcf_export="Converted harmonised raw P-values to FORMAT/LP"
##postgwas_pvalue_vcf_formula="LP = -log10(P)"
##postgwas_pvalue_output_field="FORMAT/LP"
##postgwas_trait_type="case_control"
##postgwas_case_count_column="N_CASE"
##postgwas_case_count_value="not_provided"
##postgwas_control_count_column="N_CONTROL"
##postgwas_control_count_value="not_provided"
##postgwas_sample_size_source="case and control counts supplied by column or fixed value"
##postgwas_sample_size_formula="Neff = 4 / (1/Ncase + 1/Ncontrol)"
##postgwas_sample_size_output_field="FORMAT/NEF"
##postgwas_population_af_reference_files="/example/resources/GRCh37_1000G_chr1.vcf.gz | /example/resources/GRCh37_1000G_chr2.vcf.gz"
##postgwas_population_af_fields="INFO/AFR | INFO/EAS | INFO/EUR | INFO/SAS"
##postgwas_qc_reference_panel="1000G"
##postgwas_qc_reference_population="EUR"
##postgwas_qc_closest_population="EUR"
##postgwas_qc_population_af_correlation="EUR=0.971 | SAS=0.884 | EAS=0.812 | AFR=0.703"
##postgwas_qc_population_mean_af_difference_pp="EUR=2.9 | SAS=5.8 | EAS=7.6 | AFR=10.2"
##postgwas_qc_pass_rules="Study allele-frequency range: 0.01 ≤ FORMAT/AF ≤ 0.99; missing values removed | Imputation quality: 0.7 ≤ FORMAT/SI ≤ 1.05; missing values removed | Reference-frequency concordance: |INFO/AF − INFO/EUR| ≤ 0.2; missing values removed | Variant type: SNPs only"
##postgwas_input_variant_rows="8500000"
##postgwas_input_snv_rows="8340000"
##postgwas_gwas2vcf_input_rows="8300000"
##postgwas_gwas2vcf_input_snv_rows="8190000"
##postgwas_vcf_records_grch37="8240000"
##postgwas_vcf_snv_records_grch37="8150000"
##postgwas_vcf_records_grch38="8210000"
##postgwas_vcf_snv_records_grch38="8120000"
##postgwas_qc_population_af_coverage="EUR: 8,120,000 of 8,240,000 (98.54%) | SAS: 8,040,000 of 8,240,000 (97.57%) | EAS: 7,960,000 of 8,240,000 (96.60%) | AFR: 7,890,000 of 8,240,000 (95.75%)"
##postgwas_qc_study_vs_reference_af_mismatches="42,000 of 8,120,000 (0.52%) variants compared with 1000G EUR exceeded an absolute ALT-allele frequency difference of 20 percentage points."
##postgwas_qc_total_passed="7,980,000 of 8,240,000 (96.84%)"
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	study
1	100	.	A	G	.	PASS	AF=0.2;EUR=0.21	AF:SI:LP:NEF	0.2:0.9:8:1000
```

- **SNV counts** are row counts at each stage. Count input SNPs from the original parsed study alleles before input QC, and adapter-input SNPs from the exact rows submitted to GWAS-to-VCF. The existing ready-for-harmonisation count describes a later input subset. For each published VCF, count SNPs from that file's final REF and ALT alleles. Reuse the input-build raw VCF QC SNP count and obtain a separate output-build count with the same classification. Preserve unavailable counts explicitly when the required rows or alleles cannot be established. Use the established single-base allele definition and report counts per file or stage.
- **Genome build** is already recorded as `postgwas_input_genome_build` for the original study and `genome_build` plus `postgwas_output_genome_build` for the VCF coordinates.
- **Population AF coverage** is the percentage of all VCF records with a valid study frequency and a valid reference frequency for that population. Each population has its own count. The correlation and mean absolute difference still use the existing common set across populations so their values are comparable.
- **Study vs reference AF mismatches** counts variants where the absolute ALT-allele frequency difference exceeds the configured cutoff for the selected panel and population. Divide by the existing QC count of records with both frequency values available. Missing values contribute according to the overall QC rules.
- **Total passed** counts variants that would pass all active rules among the records assessed. This is a virtual assessment of the VCF.
- **Closest population** uses the QC service's existing decision and may differ from the configured QC reference population. Use the service outcome when it cannot identify a closest population. The correlation gap is the difference between the two highest correlations and remains in the detailed report.

All fields come from the current run's resolved configuration and measured outcomes. Format counts and percentages with configured names and precision. For an unavailable or zero denominator, omit the percentage and report why it is unavailable. Generate the rules line using the actual active rules and their configured missing-value actions. Write the same dataset-wide per-build output counts in both primary VCF headers after both VCFs have been validated. Each VCF keeps its own coordinate build. Derive build-specific field names from the canonical build mapping. The virtual QC metrics describe the assessed VCF only.

## Implementation steps

- [ ] **Assemble the counts and criteria.** Extend the harmonisation VCF model and canonical YAML under `vcf_processing`. Reuse the renderer and configured header names under [harmonisation VCF provenance](../../../src/postgwas/modules/harmonisation/vcf_provenance.py). Use the original input row count and reconciled adapter input count, the per-file index count, SNP counts for the original input, adapter input and each output VCF, per-population pair coverage, and the raw QC assessment's selected-reference counts and combined pass count. Render conditions from the resolved policy and field names. Add no QC version, scope or assessed-build headers. Add a paired valid-frequency count for each population in the existing population aggregation, using the shared valid-frequency mask on study and that population only. Use total VCF records as the denominator. Preserve the common comparison set for the existing similarity metrics and closest-population decision. Preserve the engine's documented statuses and record missing or skipped results explicitly. Validate that assessed records equal virtually retained plus unique exclusions and that the source-build assessed count equals its index count. Cover GRCh37 and GRCh38 as input builds, zero versus unavailable counts and partial outcomes in focused tests.
- [ ] **Add one finalization step.** In the [harmonisation service](../../../src/postgwas/modules/harmonisation/service.py), finalize after post-merge QC. Optional same-build concordance then reads the published file with the grouped header. Do this before the dataset is marked successful and before the final output fingerprints are recorded. Keep assessment logic in the [harmonisation service](../../../src/postgwas/modules/harmonisation/service.py) and the shared QC module. Publish metadata only for successful final primary outputs, with no success snapshot on failed or partial datasets or on diagnostic VCFs. Record finalization in the manifest, canonical log and shared stage reporting.
- [ ] **Stage and validate each VCF/index pair.** Create the replacement header once, use the configured bcftools executable to reheader staged compressed VCFs, then rebuild and validate their indexes. Move the existing PostGWAS metadata by exact schema-configured key and write it once, beside the new fields immediately before #CHROM. Preserve standard metadata, sample name, record order, alleles, statistics, annotations and FILTER values. Validate both staged outputs before exposing them as complete. Keep previous pairs available for rollback during replacement and make interruption recoverable before checkpoint reuse. The index is rebuilt against the new compressed offsets. This step adds file I/O for publishing and indexing, with no second computation of QC masks. [bcftools reheader](https://samtools.github.io/bcftools/bcftools.html#reheader)
- [ ] **Verify publication and downstream use.** Extend the merge, virtual-QC and checkpoint tests. Cover concordance enabled, disabled, warning and failure, overlapping exclusion rules, threshold equality and missing reference AF, non-default populations and thresholds, mixed SNP and non-SNP records, SNPs lost between stages or in liftover, unavailable input classification, asymmetric missing and invalid study/reference frequencies, closest and selected populations differing, inconclusive similarity, zero comparison denominator, staging/index failures and resume. Confirm indexed regional queries, unchanged records and sample, exactly one copy of each configured PostGWAS key in a contiguous block before #CHROM, with all variant-count fields last, and agreement with the manifest and QC JSON. Test downstream formatting and filtering. Document that inherited summary metadata describes the original VCF. Downstream consumers continue to read the existing provenance contract. Document fields, scope and the header-inspection command in the existing harmonisation outputs guide.
- [ ] **Evaluate optional record-level QC only after the snapshot works.** If users need to select assessed variants directly in bcftools, add an opt-in, namespaced INFO outcome and exclusion-reason tags sourced from the same per-record masks. Match the exact record using build, chromosome, position, REF and ALT with explicit duplicate handling. Preserve overlapping reasons and distinguish unknown evidence from passing. Publish these tags only for the independently assessed artifact. A separately assessed lifted VCF needs build-specific coordinates, comparison resources and a new run of the existing QC rules.

**Feasibility check.** On the repository's two-record VCF fixture, bcftools 1.23 added a custom header, regenerated the index, preserved both decoded records exactly, and returned identical indexed regional queries. This check covers header and index mechanics. The workflow, crash recovery and full-size I/O still need the implementation tests above.
