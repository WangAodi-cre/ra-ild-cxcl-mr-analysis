#!/usr/bin/env python3
"""AUDIT_region_maf_band.py — recompute the minor-allele-frequency decomposition of the
chr4 CXCL window reported in section 3.3 of the manuscript (RR_RA_ILD).

Input : 04_supplementary/S1_chr4_region_sumstats.tsv
        columns: rsid, chrom, pos, ea, oa, beta, se, af, p, outcome
Output: mean chi-square by minor-allele-frequency band, restricted to the CXCL window
        (chr4:75.5-77.2 Mb) and to the FinnGen ILD outcome.

chi-square is reconstructed from the two-sided p-value as {qnorm(1 - p/2)}^2, which is exact
for a 1-df Wald test. Reproduces: mean chi2 0.943 / 0.986 / 0.709 / 0.976 for MAF bands
<0.01, 0.01-0.05, 0.05-0.2, >0.2; window median MAF 0.011; 61.8% of variants below 0.05.
"""
from __future__ import annotations

import csv
import math
import statistics
from pathlib import Path

WINDOW = (75_500_000, 77_200_000)
OUTCOME = "FG_ILD"
BANDS = ((0.0, 0.01), (0.01, 0.05), (0.05, 0.2), (0.2, 0.5))


def _ppf(p: float) -> float:
    """Inverse standard normal CDF (Acklam's algorithm)."""
    a = (-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00)
    b = (-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01)
    c = (-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00)
    d = (7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00)
    plow = 0.02425
    if p < plow:
        q = math.sqrt(-2 * math.log(p))
        return (((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /                ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)
    if p <= 1 - plow:
        q = p - 0.5
        r = q * q
        return (((((a[0] * r + a[1]) * r + a[2]) * r + a[3]) * r + a[4]) * r + a[5]) * q /                (((((b[0] * r + b[1]) * r + b[2]) * r + b[3]) * r + b[4]) * r + 1)
    q = math.sqrt(-2 * math.log(1 - p))
    return -(((((c[0] * q + c[1]) * q + c[2]) * q + c[3]) * q + c[4]) * q + c[5]) /             ((((d[0] * q + d[1]) * q + d[2]) * q + d[3]) * q + 1)


def load(path: Path):
    rows = []
    with path.open(newline="", encoding="utf-8") as fh:
        for rec in csv.DictReader(fh, delimiter="\t"):
            if rec["outcome"] != OUTCOME:
                continue
            pos = int(rec["pos"])
            if not (WINDOW[0] <= pos <= WINDOW[1]):
                continue
            af = float(rec["af"])
            p = float(rec["p"])
            if not (0.0 < af < 1.0) or not (0.0 < p <= 1.0):
                continue
            rows.append((min(af, 1.0 - af), p))
    return rows


def main() -> None:
    path = Path(__file__).resolve().parents[1] / "04_supplementary" / "S1_chr4_region_sumstats.tsv"
    rows = load(path)
    mafs = sorted(m for m, _ in rows)
    print(f"window variants: {len(rows)}")
    print(f"median MAF: {statistics.median(mafs):.4f}")
    print(f"share below 0.05: {100 * sum(m < 0.05 for m in mafs) / len(mafs):.1f}%")
    for lo, hi in BANDS:
        sel = [p for m, p in rows if lo <= m <= hi]
        if not sel:
            continue
        chi2 = [_ppf(min(1 - 1e-16, 1 - p / 2)) ** 2 for p in sel]
        print(f"MAF {lo}-{hi}: n={len(sel)} mean chi2={statistics.fmean(chi2):.3f}")


if __name__ == "__main__":
    main()
