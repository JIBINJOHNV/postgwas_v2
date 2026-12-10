# Method references

Use this index to find the methods, tools, and references for each PostGWAS
module. The identifiers in backticks match the module registry. Grouped
pipelines reuse the references for their selected methods. Internal stages
are marked in the tables.

## Harmonisation, quality control, and input preparation

| PostGWAS module | Method, tools, and references |
| --- | --- |
| `harmonisation` | Standardises GWAS summary statistics and writes indexed GWAS-VCFs. Cite [Lyon et al., GWAS-VCF][gwas-vcf] and [Danecek et al., SAMtools and BCFtools][bcftools-paper]. For coordinate conversion, cite [Genovese et al., BCFtools/liftover][liftover-paper] and the [plugin source][liftover]. Record the actual FASTA, chain, annotation, and allele-frequency resources used. |
| `allele_orientation` | PostGWAS allele matching and orientation checks against a compatible reference panel. Cite the [harmonisation policies](../harmonisation/policies.md) and the release of the panel used. The [VCF specification][vcf] defines the REF, ALT, and allele-index conventions. |
| `qc_summary` | PostGWAS rule-based summary-statistics QC using [BCFtools][bcftools] to extract VCF fields. Cite the [QC rules and reporting guide](../modules/qc-summary.md) and record any allele-frequency reference used. |
| `sumstat_filter` | Applies PostGWAS variant QC rules using [BCFtools filtering][bcftools] and [tabix][htslib]. Cite the [filtering guide](../modules/filtering.md) for the rule definitions. |
| `post_imputation_filter` (internal) | Applies the same [PostGWAS filtering rules](../modules/filtering.md) after imputation. Report the effective rules used for this stage. |
| `formatter` | Projects the harmonised VCF into each downstream tool's input schema. Cite [GWAS-VCF][gwas-vcf], [BCFtools][bcftools], and the relevant tool's format contract in the [formatter guide](../modules/formatting.md). |
| `imputation` | Uses [PRED-LD][pred-ld] to impute GWAS summary statistics. Cite the [PRED-LD methods paper][pred-ld-paper] and the actual LD panel. If using TOP-LD, cite [Huang et al.][top-ld]. |
| `visualization` | Produces Manhattan and QQ plots from the GWAS-VCF and can display variant annotations through [BCFtools split-vep][split-vep]. The plots use [ggplot2][ggplot2]. See the [plot definitions and interpretation guide](../modules/visualization.md) and [Turner’s GWAS plotting reference][qqman]. Report any filters and annotations shown. |

## LD, loci, and fine-mapping

| PostGWAS module | Method, tools, and references |
| --- | --- |
| `annot_ldblock` | Annotates VCF variants with population-specific LD blocks using [BCFtools annotate][bcftools]. Cite [Berisa and Pickrell][ld-blocks] for the approximately independent blocks and identify the population and build. |
| `locus_analysis` | Region pruning uses [Berisa and Pickrell LD blocks][ld-blocks]. Standard clumping follows [FUMA][fuma] logic, queries indexed pairwise LD with [tabix][htslib], and can use references prepared with [PLINK 1.9][plink]. The COJO method uses [GCTA-COJO][cojo] and applies PostGWAS physical grouping to the selected signals. Cite the [locus guide](../modules/locus-analysis.md) for grouping and index-SNP rules. |
| `gcta_cojo` | Uses GCTA for conditional, joint, or stepwise association analysis. Cite [Yang et al. 2012][cojo] and the [GCTA manual][gcta]. |
| `finemap` | SuSiE uses [SuSiE-RSS][susie-rss] through [susieR][susier], with the original [SuSiE model][susie] as background. FINEMAP uses [Benner et al.][finemap] with [PLINK 2][plink2], [bgenix/BGEN][bgen], and [LDstore][ldstore] for its LD inputs. Report the engine and LD reference used. |

## Heritability and genetic architecture

| PostGWAS module | Method, tools, and references |
| --- | --- |
| `trait_architecture` | Combines selected LDSC, HDL, LDAK SumHer, univariate MiXeR, and GCTB SBayesS results. Cite the applicable method rows and use the [Trait Architecture guide](../modules/trait-architecture.md) for the interpretation of each output scale. |
| `heritability` | Uses [LDSC][ldsc] and its `munge_sumstats.py` preparation tool. Cite [Bulik-Sullivan et al.][ldsc-paper]. See the [LDSC guide](../modules/ldsc.md) for liability-scale and regression options. |
| `hdl` (internal) | Uses [HDL][hdl] for SNP heritability. Cite [Ning et al.][hdl-paper]. |
| `sumher` (internal) | Uses LDAK [SumHer][sumher] with a tagging file for the selected heritability model. Cite [Speed and Balding][sumher-paper]. |
| `sbayess` (internal) | Uses [GCTB SBayesS][gctb] to estimate SNP heritability, polygenicity, and the relationship between allele frequency and effect-size variance. Cite [Zeng et al.][sbayess]. |
| `mixer` | Uses [MiXeR][mixer] for univariate genetic architecture and [GSA-MiXeR][gsa-mixer] for gene-set heritability enrichment. Cite [Holland et al.][univariate-mixer] for the univariate model. [Frei et al.][bivariate-mixer] describes the related bivariate method. |

## Gene, pathway, and cell-type association

| PostGWAS module | Method, tools, and references |
| --- | --- |
| `gene_association` | Tests gene-level association with [MAGMA][magma-paper], [GCTA fastBAT][fastbat], or [GCTA mBAT-combo][mbat]. Record the selected method and gene mapping. |
| `gene_set_association` | Tests pathways using competitive [MAGMA][magma-paper] or [GCTA fastBAT][fastbat] and [mBAT-combo][mbat] on pathway SNP sets. Report which test was used and the gene-set collection release. |
| `magma` | Runs [MAGMA][magma] gene or competitive gene-set analysis. Cite [de Leeuw et al.][magma-paper]. If used, also cite the mapping method, such as [E-MAGMA][emagma], [H-MAGMA][hmagma], [nMAGMA][nmagma], or [chromMAGMA][chrommagma]. |
| `gcta_gene` | Runs [GCTA][gcta] [fastBAT][fastbat] for genes, segments, or supplied SNP sets, or [mBAT-combo][mbat] for gene association. The grouped gene-set pipeline also exposes mBAT-combo for its pathway SNP sets. |
| `gene_property` | The pipeline runs [MAGMA][magma] gene-property regression on a numeric covariate table. Cite [de Leeuw et al. 2015][magma-paper] for MAGMA and [de Leeuw et al. 2018][magma-conditional] for conditional models. Cite the source of the covariates, such as [GTEx v8][gtex]. |
| `single_cell` | Uses [MAGMA cell-type specificity][fuma-cell], [scDRS][scdrs], or [LDSC-SEG][ldsc-seg]. Cite the selected method and expression atlas. The [scDRS implementation review](scdrs-evidence-review.md) documents the PostGWAS integration. |

## Gene scoring and effector-gene prioritisation

| PostGWAS module | Method, tools, and references |
| --- | --- |
| `gene_scoring` | Runs [PoPS][pops-paper], [K-PoPS][kpops-paper], or both. The [Gene Scoring guide](../modules/gene-scoring.md) explains the method-specific scores and comparison output. |
| `pops` | Uses [PoPS software][pops] with gene features and genome-wide association evidence. Cite [Weeks et al.][pops-paper]. |
| `kpops` | Uses the [pinned K-PoPS implementation][kpops] and [K-PoPS publication][kpops-paper]. Record the gene feature resources. |
| `effector_genes` | Runs [CALDERA][caldera-paper], [FLAMES][flames-paper], or both. Cite the selected prioritisation model and the upstream fine-mapping and gene-scoring methods used. |
| `caldera` | Uses the [pinned CALDERA R implementation][caldera] with PoPS and fine-mapped credible sets. Cite the [CALDERA paper][caldera-paper]. |
| `flames` | Uses [FLAMES software][flames] and combines credible sets, MAGMA results, gene-property evidence, and PoPS scores. Cite [Schipper et al.][flames-paper] and the [Ensembl VEP][vep] and [CADD][cadd] resources used for variant annotation. |

## Gene-list enrichment and interactions

| PostGWAS module | Method, tools, and references |
| --- | --- |
| `enrichment` (CLI `pathway_enrichment`) | Cite the providers actually used for gene-set enrichment, drug signatures, or interaction evidence. See the [provider reference below](#enrichment-providers) and the [Pathway Enrichment guide](../modules/pathway-enrichment.md). |

### Enrichment providers

- Gene-set enrichment uses [Enrichr](https://maayanlab.cloud/Enrichr/), [g:Profiler](https://doi.org/10.1093/nar/gkad347), [DAVID](https://david.ncifcrf.gov/), or [ToppGene](https://toppgene.cchmc.org/).
- Drug-signature enrichment uses [WebGestalt](https://www.webgestalt.org/) with the supplied [DSigDB](https://dsigdb.tanlab.org/DSigDBv1.0/) gene-set file.
- Interaction evidence uses [OmniPath](https://omnipathdb.org/), [BioGRID](https://doi.org/10.1002/pro.3978), [DGIdb](https://www.dgidb.org/), and [STRING](https://string-db.org/). STRING also reports enrichment.

## Shared runtime and provenance

Record the PostGWAS version, external tool versions, and resource releases in
addition to the method citations. The [installation guide](../getting-started/installation.md)
documents the supported build recipes. [BCFtools][bcftools-paper], [HTSlib
tabix and bgzip][htslib], [PLINK 1.9][plink], and [PLINK 2][plink2] have
distinct roles in variant processing and LD preparation. [R and
Rscript][r], [Python][python], [Bash][bash], [pigz][pigz], and the configured
[MiXeR container][mixer] are runtime or compression dependencies. For a
statistical result, record the analysis method and data releases separately
from the runtime.

[gwas-vcf]: https://doi.org/10.1186/s13059-020-02248-0
[vcf]: https://samtools.github.io/hts-specs/VCFv4.5.pdf
[bcftools-paper]: https://doi.org/10.1093/gigascience/giab008
[bcftools]: https://samtools.github.io/bcftools/bcftools.html
[liftover-paper]: https://doi.org/10.1093/bioinformatics/btae038
[liftover]: https://github.com/freeseek/score#liftover
[split-vep]: https://samtools.github.io/bcftools/howtos/plugin.split-vep.html
[ggplot2]: https://ggplot2.tidyverse.org/
[qqman]: https://doi.org/10.21105/joss.00731
[htslib]: https://www.htslib.org/doc/
[pred-ld]: https://github.com/pbagos/PRED-LD
[pred-ld-paper]: https://pubmed.ncbi.nlm.nih.gov/40240925/
[top-ld]: https://pubmed.ncbi.nlm.nih.gov/35504290/
[ld-blocks]: https://doi.org/10.1093/bioinformatics/btv546
[fuma]: https://doi.org/10.1038/s41467-017-01261-5
[plink]: https://www.cog-genomics.org/plink/1.9/
[plink2]: https://www.cog-genomics.org/plink/2.0/
[cojo]: https://doi.org/10.1038/ng.2213
[gcta]: https://yanglab.westlake.edu.cn/software/gcta/
[susie-rss]: https://doi.org/10.1371/journal.pgen.1010299
[susier]: https://stephenslab.github.io/susieR/
[susie]: https://doi.org/10.1111/rssb.12388
[finemap]: https://doi.org/10.1093/bioinformatics/btw018
[bgen]: https://enkre.net/cgi-bin/code/bgen/wiki?name=Home
[ldstore]: https://www.christianbenner.com/
[ldsc]: https://github.com/CBIIT/ldsc
[ldsc-paper]: https://doi.org/10.1038/ng.3211
[hdl]: https://github.com/zhenin/HDL
[hdl-paper]: https://pubmed.ncbi.nlm.nih.gov/32601477/
[sumher]: https://dougspeed.com/sumher/
[sumher-paper]: https://doi.org/10.1038/s41588-018-0279-5
[gctb]: https://gctbhub.cloud.edu.au/software/gctb/
[sbayess]: https://doi.org/10.1038/s41467-021-21446-3
[mixer]: https://github.com/precimed/mixer
[gsa-mixer]: https://doi.org/10.1038/s41588-024-01771-1
[univariate-mixer]: https://doi.org/10.1371/journal.pgen.1008612
[bivariate-mixer]: https://doi.org/10.1038/s41467-019-10310-0
[magma]: https://cncr.nl/research/magma/
[magma-paper]: https://doi.org/10.1371/journal.pcbi.1004219
[magma-conditional]: https://doi.org/10.1038/s41467-018-06022-6
[fastbat]: https://doi.org/10.1038/srep32894
[mbat]: https://pmc.ncbi.nlm.nih.gov/articles/PMC9892780/
[emagma]: https://doi.org/10.1093/bioinformatics/btab115
[hmagma]: https://doi.org/10.1038/s41593-020-0603-0
[nmagma]: https://doi.org/10.1093/bib/bbaa298
[chrommagma]: https://doi.org/10.26508/lsa.202201446
[gtex]: https://doi.org/10.1126/science.aaz1776
[fuma-cell]: https://doi.org/10.1038/s41467-019-11181-1
[scdrs]: https://doi.org/10.1038/s41588-022-01167-z
[ldsc-seg]: https://pmc.ncbi.nlm.nih.gov/articles/PMC5896795/
[pops]: https://github.com/FinucaneLab/pops
[pops-paper]: https://doi.org/10.1038/s41588-023-01443-6
[kpops]: https://github.com/JasonTan-code/k-pops/tree/8acd49ed8c96565b17c2997420f514f24b65e096
[kpops-paper]: https://pubmed.ncbi.nlm.nih.gov/42465433/
[caldera]: https://github.com/kheilbron/caldera/tree/81a8a0308741ae986660f711bbf6a7abbd3bca19
[caldera-paper]: https://doi.org/10.1371/journal.pgen.1012079
[flames]: https://github.com/Marijn-Schipper/FLAMES
[flames-paper]: https://doi.org/10.1038/s41588-025-02084-7
[vep]: https://rest.ensembl.org/documentation/info/vep_region_get
[cadd]: https://cadd.gs.washington.edu/
[r]: https://www.r-project.org/
[python]: https://docs.python.org/3/
[bash]: https://www.gnu.org/software/bash/manual/
[pigz]: https://zlib.net/pigz/
