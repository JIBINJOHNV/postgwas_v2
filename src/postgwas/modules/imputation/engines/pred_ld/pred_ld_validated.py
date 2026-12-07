"""PostGWAS entry point for allele-specific TOP-LD link validation."""

import builtins
from pathlib import Path
import sys
from tempfile import TemporaryDirectory


def _validate_top_ld_links(links):
    # TOP-LD encodes each end of a pair as Position:REF:ALT.
    valid = True
    for side in (1, 2):
        expected = (
            links[f"pos{side}"].astype("string") + ":"
            + links[f"REF{side}"].astype("string") + ":"
            + links[f"ALT{side}"].astype("string")
        )
        valid = valid & links[f"Uniq_ID_{side}"].eq(expected).fillna(False)
    return links.loc[valid].reset_index(drop=True)


def main():
    import pred_ld

    engine = pred_ld.pred_ld_functions
    lookup = engine.TOP_LD_info

    def validated_lookup(rs_list, chrom, population, maf_threshold, r2_threshold, imp_snp_list):
        output = Path(builtins.OUT_DIR)
        # The native lookup writes its audit before returning the joined rows.
        # Publish only the validated audit and return those same rows to PRED-LD.
        with TemporaryDirectory(dir=output) as temporary:
            builtins.OUT_DIR = temporary
            try:
                joined = lookup(rs_list, chrom, population, maf_threshold, r2_threshold, imp_snp_list)
            finally:
                builtins.OUT_DIR = str(output)
            accepted = _validate_top_ld_links(joined)
            print(
                f"TOP-LD chr{chrom} exact allele links: kept {len(accepted)} of "
                f"{len(joined)}; rejected {len(joined) - len(accepted)}."
            )
            if accepted.empty:
                raise ValueError(f"TOP-LD chr{chrom} has no eligible links with matching allele pairs.")
            (audit,) = Path(temporary).iterdir()
            accepted.rename(columns={"MAF1": "ALT_AF1", "MAF2": "ALT_AF2"}).to_csv(
                audit, sep="\t", index=False,
            )
            audit.replace(output / audit.name)
        return accepted

    engine.TOP_LD_info = validated_lookup
    sys.argv.append("--retain-ld-endpoints")
    pred_ld.main()


if __name__ == "__main__":
    main()
