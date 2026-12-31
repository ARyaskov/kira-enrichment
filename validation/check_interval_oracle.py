#!/usr/bin/env python3
"""Cross-check the Python endpoint verifier against R, with negative controls."""

from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from calibrate_gsea_multilevel import check_conditional_bounds


def main():
    if not __debug__:
        raise SystemExit("validation requires Python assertions")
    reference = Path(__file__).with_name("conditional_lognormal.R")
    output = subprocess.check_output(["Rscript", "--vanilla", reference, "--product"], text=True)
    seen = set()
    products = set()
    rejected = 0
    for line in output.splitlines():
        if line.startswith("product "):
            _, size, spread, cuts, flag, lo, hi = line.split()
            n, sd, adjusted = int(size), float(spread), bool(int(flag))
            products.add((n, sd, int(cuts), adjusted))
            row = dict(diagnostic_log_lower=float(lo), diagnostic_log_upper=float(hi),
                       log_p_value=(float(lo) + float(hi)) / 2, levels=int(cuts),
                       edge_strata=0, replicate_log_moments=[-6., sd**2],
                       product_skew_adjusted=adjusted)
            check_conditional_bounds(row, n, -6., sd**2)
            for change in (dict(product_skew_adjusted=not adjusted),
                           dict(diagnostic_log_lower=float(lo) - 1e-6),
                           dict(diagnostic_log_upper=float(hi) + 1e-6)):
                try:
                    check_conditional_bounds({**row, **change}, n, -6., sd**2)
                except AssertionError:
                    rejected += 1
                else:
                    raise AssertionError(f"accepted corrupted product {change}")
            continue
        size, sd, lo, hi = line.split()
        n = int(size)
        sd, lo, hi = map(float, (sd, lo, hi))
        # Exercise the same replicate counts as the CLI calibration runs.
        # Keep the reference endpoints well away from the log(1) cap.
        if n not in (8, 16) or sd > 2:
            continue
        seen.add((n, sd))
        row = dict(diagnostic_log_lower=lo - 50., diagnostic_log_upper=hi - 50.,
                   log_p_value=(lo + hi) / 2 - 50.)
        check_conditional_bounds(row, n, -50., sd**2)
        for column in ("diagnostic_log_lower", "diagnostic_log_upper"):
            try:
                check_conditional_bounds({**row, column: row[column] + 1e-6}, n, -50., sd**2)
            except AssertionError:
                rejected += 1
            else:
                raise AssertionError(f"accepted corrupted {column}")
    assert len(products) == 32 and {r[-1] for r in products} == {False, True}
    assert len(seen) == 12 and rejected == 24 + 3 * len(products)
    print(f"Verified {len(seen)} R intervals and {len(products)} product cases, rejected {rejected} corruptions")


if __name__ == "__main__":
    main()
