# -*- coding: utf-8 -*-
"""INDEPENDENT RE-DERIVATION of step-1 (RA -> 91 inflammatory proteins).

Rebuilds from the RAW files only:
  exposure  : mrtools/RHEUMA_gws.tsv (FinnGen R13 RA) + pr_RHEUMA.prune.in
  outcome   : inflam_scan/*__ra.tsv   (per-factor extraction of the 18 RA IVs)

Two weightings computed side by side so the earlier claim
("mr_step1_robust.py was already fixed to 1/sy^2") can be checked against reality.
"""
import glob
import io
import json
import math
import os
import sys

import numpy as np
from scipy import stats as st

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
SCN = os.path.join(WD, "inflam_scan")

META = json.load(open(os.path.join(WD, "inflam91_meta.json"), encoding="utf-8"))
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}


def load_ra():
    keep = {l.strip() for l in open(os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in"),
                                   encoding="utf-8") if l.strip()}
    rows = []
    with open(os.path.join(WD, "mrtools", "RHEUMA_gws.tsv"), encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != len(head):
                continue
            d = dict(zip(head, p))
            if d["snp"] not in keep:
                continue
            rows.append(dict(snp=d["snp"], ref=d["ref"].upper(), alt=d["alt"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]),
                             af=float(d["af"]), p=float(d["p"])))
    return rows


def ivw(x, y, sx, sy, mode):
    w = (1.0 / np.asarray(sy) ** 2) if mode == "sy" else (1.0 / np.asarray(sx) ** 2)
    den = float((w * np.asarray(x) ** 2).sum())
    b = float((w * np.asarray(x) * np.asarray(y)).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (np.asarray(y) - b * np.asarray(x)) ** 2).sum())
    return b, se, Q


def wmedian(x, y, sx, sy):
    r = np.asarray(y) / np.asarray(x)
    w = 1.0 / ((np.asarray(sy) / np.asarray(x)) ** 2
               + (np.asarray(y) * np.asarray(sx) / np.asarray(x) ** 2) ** 2)
    o = np.argsort(r); r, w = r[o], w[o]
    c = np.cumsum(w) / w.sum()
    i = int(np.searchsorted(c, 0.5))
    return float(r[min(i, len(r) - 1)])


def main():
    ra = load_ra()
    print("=" * 100)
    print("INDEPENDENT RE-DERIVATION | STEP 1: RA -> 91 circulating inflammatory proteins")
    print("=" * 100)
    print("RA instruments: %d" % len(ra))

    out = []
    for path in sorted(glob.glob(os.path.join(SCN, "*__ra.tsv"))):
        acc = os.path.basename(path).replace("__ra.tsv", "")
        import csv
        rows = []
        with open(path, encoding="utf-8") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) != len(head):
                    continue
                rows.append(dict(zip(head, p)))
        if not rows:
            continue
        idx = {r["rsid"]: r for r in rows}

        pairs = []
        for e in ra:
            o = idx.get(e["snp"])
            if o is None:
                continue
            ea = o["ea"].upper(); oa = o["oa"].upper(); bo = float(o["beta"])
            if frozenset((ea, oa)) in PAL and frozenset((e["alt"], e["ref"])) in PAL:
                continue
            if e["alt"] == ea and e["ref"] == oa:
                by = bo
            elif e["alt"] == oa and e["ref"] == ea:
                by = -bo
            else:
                continue
            af_o = float(o["eaf"])
            aligned = af_o if by == bo else (1 - af_o)
            if abs(e["af"] - aligned) > 0.30:
                continue
            pairs.append(dict(bx=e["beta"], sx=e["se"], by=by, sy=float(o["se"])))

        if len(pairs) < 2:
            continue
        x = np.array([p["bx"] for p in pairs])
        y = np.array([p["by"] for p in pairs])
        sx = np.array([p["sx"] for p in pairs])
        sy = np.array([p["sy"] for p in pairs])

        rec = dict(acc=acc, n=len(pairs),
                   trait=META.get(acc, {}).get("trait", "NA"))
        for mode in ("sx", "sy"):
            b, se, Q = ivw(x, y, sx, sy, mode)
            rec["b_" + mode] = b
            rec["se_" + mode] = se
            rec["p_" + mode] = float(2 * st.norm.sf(abs(b / se)))
            rec["Qp_" + mode] = float(st.chi2.sf(Q, len(pairs) - 1)) if len(pairs) > 1 else float("nan")
        rec["wmedian"] = wmedian(x, y, sx, sy)
        rec["sign"] = int((np.sign(x) == np.sign(y)).sum())
        out.append(rec)

    import pandas as pd
    df = pd.DataFrame(out).sort_values("p_sy")
    df.to_csv(os.path.join(WD, "AUDIT_step1_rederived.csv"), index=False)

    n_sig_sx = int((df.p_sx < 0.05 / 91).sum())
    n_sig_sy = int((df.p_sy < 0.05 / 91).sum())
    print("\nfactors estimated: %d" % len(df))
    print("Bonferroni (0.05/91 = 5.5e-4) passing:")
    print("   under w=1/sx^2 (what mr_step1_robust.py actually used): %d" % n_sig_sx)
    print("   under w=1/sy^2 (correct)                             : %d" % n_sig_sy)

    print("\n=== top 12 by correct-weighting p ===")
    print("%-8s %-46s %4s %10s %12s %10s %12s"
          % ("acc", "trait", "n", "b_sy", "p_sy", "p_sx", "ratio"))
    for r in df.head(12).itertuples():
        ratio = (r.p_sy / r.p_sx) if r.p_sx > 0 else float("nan")
        print("%-8s %-46s %4d %+10.4f %12.3g %10.3g %10.2fx"
              % (r.acc, r.trait[:44], r.n, r.b_sy, r.p_sy, r.p_sx, ratio))

    print("\n=== previously reported 5 Bonferroni hits: re-check ===")
    prev = {
        "GCST90274784": ("CXCL9", 0.2181, 1.1657662780952425e-07),
        "GCST90274780": ("CXCL10", 0.1872, 5.441040768771797e-06),
        "GCST90274773": ("CD5", 0.1767, 1.7693676976818016e-05),
        "GCST90274781": ("CXCL11", 0.1561, 0.00014968896858626738),
        "GCST90274798": ("IL-12B", 0.1552, 0.0001624302062897782),
    }
    d = df.set_index("acc")
    print("%-12s %-8s %12s %12s %12s %12s"
          % ("acc", "name", "b_prev", "b_sy", "p_prev", "p_sy"))
    for acc, (name, bp, pp) in prev.items():
        if acc not in d.index:
            print("%-12s %-8s  MISSING" % (acc, name))
            continue
        row = d.loc[acc]
        print("%-12s %-8s %12.4f %12.4f %12.3g %12.3g  %s"
              % (acc, name, bp, row.b_sy, pp, row.p_sy,
                 "SAME" if abs(row.b_sy - bp) < 0.02 else "DIFF"))


if __name__ == "__main__":
    main()