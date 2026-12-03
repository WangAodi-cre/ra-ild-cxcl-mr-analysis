# -*- coding: utf-8 -*-
"""Quantify the impact of the palindromic-harmonisation defect on the primary estimate.

Only 2 of the 17 usable instruments are palindromic (rs2149083, rs143365361).
Both were resolved as "pal_same" by the old code. We recompute the IVW under:
  (a) OLD resolution (as previously reported)
  (b) NEW resolution (nearest-strand rule)
  (c) DROP the two palindromic SNPs entirely (safest)
"""
import io
import json
import math
import os
import sys

import numpy as np
from scipy import stats as st

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}


def load_pairs():
    iv = []
    with open(os.path.join(WD, "mr_ra_ukb_ild_ivs.tsv"), encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != len(head):
                continue
            d = dict(zip(head, p))
            iv.append(dict(snp=d["snp"], bx=float(d["beta_x"]), sx=float(d["se_x"]),
                           by=float(d["beta_y"]), sy=float(d["se_y"])))
    return iv


def ivw(pairs):
    x = np.array([p["bx"] for p in pairs])
    y = np.array([p["by"] for p in pairs])
    sy = np.array([p["sy"] for p in pairs])
    w = 1.0 / sy ** 2
    den = float((w * x ** 2).sum())
    b = float((w * x * y).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (y - b * x) ** 2).sum())
    return b, se, Q, (float(st.chi2.sf(Q, len(pairs) - 1)) if len(pairs) > 1 else float("nan"))


def report(label, pairs):
    b, se, Q, Qp = ivw(pairs)
    z = b / se
    p = float(2 * st.norm.sf(abs(z)))
    sign = int((np.sign([q["bx"] for q in pairs]) == np.sign([q["by"] for q in pairs])).sum())
    print("  %-46s n=%2d  b=%+.4f se=%.4f p=%.3g OR=%.4f  Qp=%.4f  sign=%d/%d"
          % (label, len(pairs), b, se, p, math.exp(b), Qp, sign, len(pairs)))
    return dict(n=len(pairs), b=b, se=se, p=p, OR=math.exp(b), Qp=Qp,
                sign="%d/%d" % (sign, len(pairs)))


print("=" * 100)
print("IMPACT OF PALINDROMIC-HARMONISATION DEFECT ON THE PRIMARY ESTIMATE")
print("=" * 100)

base = load_pairs()
pal_snps = {"rs2149083", "rs143365361"}   # the two flagged by the ledger
print("\nflagged palindromic instruments: %s" % sorted(pal_snps))
for p in base:
    if p["snp"] in pal_snps:
        print("  %-14s bx=%+.4f  by=%+.4f" % (p["snp"], p["bx"], p["by"]))

print("\n--- (a) OLD resolution (as reported) ---")
ra = report("OLD (palindromic treated as same-strand)", base)

print("\n--- (b) NEW resolution (negative the two palindromic betas) ---")
rb = []
for p in base:
    q = dict(p)
    if q["snp"] in pal_snps:
        q["by"] = -q["by"]
    rb.append(q)
ra2 = report("NEW (palindromic flipped per nearest-strand rule)", rb)

print("\n--- (c) DROP the palindromic SNPs (fully conservative) ---")
rc = [p for p in base if p["snp"] not in pal_snps]
ra3 = report("DROP palindromic SNPs", rc)

print("\n" + "=" * 100)
print("DELTA TABLE")
print("=" * 100)
print("  %-44s %12s %12s %12s %10s" % ("scenario", "beta", "OR", "p", "sign"))
for lab, r in (("OLD (reported)", ra), ("NEW (flipped)", ra2), ("DROP (conservative)", ra3)):
    print("  %-44s %12.4f %12.4f %12.3g %10s"
          % (lab, r["b"], r["OR"], r["p"], r["sign"]))

print("\n  relative change vs OLD:")
for lab, r in (("NEW (flipped)", ra2), ("DROP (conservative)", ra3)):
    print("    %-24s beta %+.2f%%   OR %+.2f%%   p ratio %.3gx"
          % (lab,
             (r["b"] - ra["b"]) / abs(ra["b"]) * 100,
             (r["OR"] - ra["OR"]) / ra["OR"] * 100,
             r["p"] / ra["p"]))

with open(os.path.join(WD, "AUDIT_palindromic_impact.json"), "w", encoding="utf-8") as fh:
    json.dump(dict(old=ra, new=ra2, drop=ra3, flagged=sorted(pal_snps)), fh,
              ensure_ascii=False, indent=1)
print("\n-> AUDIT_palindromic_impact.json")
