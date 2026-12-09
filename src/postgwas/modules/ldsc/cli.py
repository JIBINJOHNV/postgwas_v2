"""Help examples for the LDSC heritability pipeline target."""


def get_ldsc_pipeline_examples():
    """Return complete LDSC examples for context-sensitive pipeline help."""
    required = (
        "--modules heritability",
        "--vcf study.vcf.gz",
        "--merge-alleles reference/w_hm3.snplist",
        "--ref-ld-chr reference/eur_w_ld_chr",
        "--w-ld-chr reference/eur_w_ld_chr",
        "--dataset-id STUDY",
        "--output-directory results",
    )
    return (
        (
            "Run observed-scale LDSC heritability from a GWAS-VCF:",
            "postgwas pipeline",
            required,
        ),
        (
            "Add liability-scale heritability using the GWAS-VCF case fraction:",
            "postgwas pipeline",
            required + ("--pop-prev 0.01",),
        ),
        (
            "Override the GWAS-VCF case fraction for liability-scale heritability:",
            "postgwas pipeline",
            required + ("--samp-prev 0.2", "--pop-prev 0.01"),
        ),
    )
