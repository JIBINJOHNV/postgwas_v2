"""Capture QC evidence at the pinned CBIIT LDSC Hsq call boundary."""

import json
from math import isfinite
from pathlib import Path
import runpy
import shlex
import sys


AUDIT_PREFIX = "PostGWAS regression input audit: "


def audited_command(command):
    """Use the same interpreter as the installed LDSC console script."""
    executable = Path(command[0])
    with executable.open("rb") as stream:
        shebang = stream.readline().decode("utf-8").strip()
    if not shebang.startswith("#!"):
        raise ValueError(f"LDSC executable needs a Python shebang for regression auditing: {executable}")
    interpreter = shlex.split(shebang[2:])
    if not interpreter or "python" not in Path(interpreter[-1]).name.lower() and (
        "python" not in Path(interpreter[0]).name.lower()
    ):
        raise ValueError(f"Expected a Python LDSC console script: {executable}")
    return [*interpreter, str(Path(__file__).resolve()), *command]


def audit_inputs(chi_square, reference_ld, weights, sample_size):
    """Count complete rows using the arrays supplied to the h² estimator."""
    import numpy as np

    n = sample_size.ravel()
    complete = (
        np.isfinite(chi_square).all(axis=1)
        & np.isfinite(reference_ld).all(axis=1)
        & np.isfinite(weights).all(axis=1)
        & np.isfinite(n)
        & (n > 0)
    )
    usable_n = n[complete]
    return {
        "regression_snps": int(n.size),
        "complete_regression_snps": int(complete.sum()),
        "invalid_regression_snps": int((~complete).sum()),
        "minimum_n": float(usable_n.min()) if usable_n.size else None,
        "maximum_n": float(usable_n.max()) if usable_n.size else None,
    }


def main():
    from ldscore import regressions

    hsq = regressions.Hsq
    audited = False

    def capture(y, x, w, N, *args, **kwargs):
        nonlocal audited
        if audited:
            raise RuntimeError("Expected one single-trait LDSC h² regression")
        evidence = audit_inputs(y, x, w, N)
        result = hsq(y, x, w, N, *args, **kwargs)
        for name, value in (("observed_h2", float(result.tot)), ("observed_h2_se", float(result.tot_se))):
            evidence[name] = value if isfinite(value) else None
        print(AUDIT_PREFIX + json.dumps(evidence, allow_nan=False), flush=True)
        audited = True
        return result

    # The pinned CLI calls regressions.Hsq with its final filtered arrays.
    # Forward the same arrays and arguments to the original estimator.
    regressions.Hsq = capture
    try:
        sys.argv = sys.argv[1:]
        executable = Path(sys.argv[0]).resolve()
        sys.path[0] = str(executable.parent)
        runpy.run_path(str(executable), run_name="__main__")
    finally:
        regressions.Hsq = hsq
    if not audited:
        raise RuntimeError("LDSC did not supply regression input evidence")


if __name__ == "__main__":
    main()
