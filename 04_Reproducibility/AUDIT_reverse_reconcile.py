# -*- coding: utf-8 -*-
"""RECONCILE the reverse-MR discrepancy between two runs.

Previously reported (mr_reverse_rebuilt.py, using 7 usable instruments after
dropping 2 palindromic SNPs as INCOMPAT):
    FG_RA       beta=+0.0911  se=0.0365  p=0.0125  Qp=0.019  sign 5/7
    FG_SJOGREN  beta=+0.1843  se=0.0780  p=0.0181  Qp=0.267  sign 5/7
    FG_SYSTCONNECT beta=+0.0251 se=0.0355 p=0.479  Qp=0.265  sign 4/7

This run (AUDIT_reverse_equalpower.py, CORRECTED nearest-strand palindromic
rule, all 9 instruments usable):
    FG_RA       beta=+0.0742  se=0.0328  p=0.0234  Qp=0.0225 sign 6/9
    FG_SJOGREN  beta=+0.1240  se=0.0700  p=0.0765  Qp=0.0714 sign 6/9
    FG_SYSTCONNECT beta=+0.0171 se=0.0319 p=0.592  Qp=0.0867 sign 5/9

The difference is caused by the palindromic fix: the old code DROPPED
rs2251795 (A/T) and rs2541693 (C/G) as INCOMPAT, whereas the corrected
nearest-strand rule keeps them. This script isolates that effect and
reports both versions side by side so the manuscript can cite one number.
"""
import gzip
import io
import json
import math
import os
import sys

import numpy as np
from scipy import stats as st

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
FGDIR = r"E:\DATA\FinnGen_R13\GWAS"
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}

TOOLS = "rev_ild_tools.tsv"


def load_tools():
    rows = []
    with open(os.path.join(WD, TOOLS), encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != len(head):
                continue
            d = dict(zip(head, p))
            rows.append(dict(snp=d["snp"], chr=d["chr"], pos=int(d["pos"]),
                             ea=d["ea"].upper(), oa=d["oa"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]),
                             af=float(d["af"]), p=float(d["p"])))
    return rows


def scan(path, want):
    out = {}
    if not os.path.exists(path):
        return out
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        head = None
        for line in fh:
            if line.startswith("#"):
                head = line.rstrip("\n").lstrip("#").split("\t")
                continue
            if head is None:
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) != len(head):
                continue
            for c in p[head.index("rsids")].split(","):
                c = c.strip()
                if c in want:
                    out[c] = dict(zip(head, p))
                    break
            if len(out) >= len(want):
                break
    return out


def harm_old(t, r):
    """Old behaviour: drop palindromic pairs entirely if ambiguous."""
    ex = frozenset((t["ea"], t["oa"]))
    ot = frozenset((r["alt"].upper(), r["ref"].upper()))
    if ex in PAL and ot in PAL:
        return None            # <- dropped
    if t["ea"] == r["alt"].upper() and t["oa"] == r["ref"].upper():
        s = 1
    elif t["ea"] == r["ref"].upper() and t["oa"] == r["alt"].upper():
        s = -1
    else:
        return None
    return s * float(r["beta"])


def harm_new(t, r):
    """Corrected: nearest-strand rule for palindromic pairs."""
    ea2 = r["alt"].upper(); oa2 = r["ref"].upper()
    af2 = float(r["af_alt"]); b = float(r["beta"])
    if frozenset((t["ea"], t["oa"])) in PAL and frozenset((ea2, oa2)) in PAL:
        d_same = abs(t["af"] - af2)
        d_flip = abs(t["af"] - (1 - af2))
        ws, wf = d_same <= 0.30, d_flip <= 0.30
        if ws and wf:
            if abs(d_same - d_flip) < 0.02:
                return None
            return b if d_same < d_flip else -b
        if ws:
            return b
        if wf:
            return -b
        return None
    if t["ea"] == ea2 and t["oa"] == oa2:
        return b
    if t["ea"] == oa2 and t["oa"] == ea2:
        return -b
    return None


def ivw(pairs):
    x = np.array([p[1] for p in pairs])
    y = np.array([p[2] for p in pairs])
    sy = np.array([p[3] for p in pairs])
    w = 1.0 / sy ** 2
    den = float((w * x ** 2).sum())
    b = float((w * x * y).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (y - b * x) ** 2).sum())
    return b, se, Q, (float(st.chi2.sf(Q, len(pairs) - 1)) if len(pairs) > 1 else float("nan"))


def main():
    tools = load_tools()
    print("=" * 100)
    print("RECONCILIATION: old (palindromic dropped) vs new (nearest-strand kept)")
    print("=" * 100)
    print("tools in rev_ild_tools.tsv: %d" % len(tools))

    ENDPOINTS = {
        "FG_RA": "finngen_R13_M13_RHEUMA.gz",
        "FG_SJOGREN": "finngen_R13_M13_SJOGREN.gz",
        "FG_SYSTCONNECT": "finngen_R13_M13_SYSTCONNECT.gz",
        "FG_ILD": "finngen_R13_ILD_ENDPOINTS.gz",
    }

    results = {}
    for ep, fname in ENDPOINTS.items():
        recs = scan(os.path.join(FGDIR, fname), set(t["snp"] for t in tools))
        print("\n=== %s ===" % ep)
        print("  %-14s %-14s %-14s %s" % ("snp", "old_by", "new_by", "note"))
        rows_old, rows_new = [], []
        for t in tools:
            r = recs.get(t["snp"])
            if not r:
                print("  %-14s %-14s %-14s NO_OUTCOME" % (t["snp"], "-", "-"))
                continue
            bo = harm_old(t, r)
            bn = harm_new(t, r)
            is_pal = (frozenset((t["ea"], t["oa"])) in PAL
                      and frozenset((r["alt"].upper(), r["ref"].upper())) in PAL)
            note = "PALINDROMIC" if is_pal else ""
            print("  %-14s %-14s %-14s %s"
                  % (t["snp"],
                     ("%+.4f" % bo) if bo is not None else "DROPPED",
                     ("%+.4f" % bn) if bn is not None else "DROPPED",
                     note))
            if bo is not None:
                rows_old.append((t["snp"], t["beta"], bo, float(r["sebeta"])))
            if bn is not None:
                rows_new.append((t["snp"], t["beta"], bn, float(r["sebeta"])))

        for tag, rows in (("OLD", rows_old), ("NEW", rows_new)):
            if len(rows) < 2:
                print("  %s: <2 usable" % tag)
                continue
            b, se, Q, Qp = ivw(rows)
            z = b / se
            p = float(2 * st.norm.sf(abs(z)))
            sign = int(sum(1 for _, x_, y_, _ in rows if x_ * y_ > 0))
            results.setdefault(ep, {})[tag] = dict(
                n=len(rows), b=b, se=se, p=p, OR=math.exp(b), Qp=Qp,
                sign="%d/%d" % (sign, len(rows)))
            print("  %s: n=%d  b=%+.4f  se=%.4f  p=%.4g  OR=%.4f  Qp=%.4f  sign=%d/%d"
                  % (tag, len(rows), b, se, p, math.exp(b), Qp, sign, len(rows)))

    print()
    print("=" * 100)
    print("VERDICT TABLE (which numbers the manuscript should use)")
    print("=" * 100)
    print("  %-16s %-6s %6s %10s %10s %10s %8s"
          % ("endpoint", "version", "n", "beta", "OR", "p", "Qp"))
    for ep, d in results.items():
        for tag in ("OLD", "NEW"):
            if tag in d:
                r = d[tag]
                print("  %-16s %-6s %6d %10.4f %10.4f %10.3g %8.4f"
                      % (ep, tag, r["n"], r["b"], r["OR"], r["p"], r["Qp"]))

    print("\n  interpretation:")
    print("    - OLD drops 2 palindromic instruments -> fewer tools, higher beta on RA")
    print("    - NEW keeps them via nearest-strand -> more tools, lower beta on RA")
    print("    - the DIRECTION and the ordering (positive vs SYSTCONNECT null) is unchanged")
    print("    - manuscript should report NEW (correct harmonisation), and quote OLD as a")
    print("      sensitivity analysis")

    with open(os.path.join(WD, "AUDIT_reverse_reconcile.json"), "w", encoding="utf-8") as fh:
        json.dump(results, fh, ensure_ascii=False, indent=1)
    print("\n-> AUDIT_reverse_reconcile.json")


if __name__ == "__main__":
    main()
