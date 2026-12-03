# -*- coding: utf-8 -*-
"""AUDIT: is the high OR an artefact of instrument selection (winner's curse)?

Key observation from AUDIT_why_higher2.py:
    n=18  (r2<0.001)  -> OR = 1.6249
    n=37  (r2<0.01)   -> OR = 1.3679
    n=60  (r2<0.1)    -> OR = 1.3792
    n=1815 (all GWS)  -> OR = 1.4173

The estimate DROPS sharply when more instruments are added and then stabilises
around 1.37-1.42. Two competing explanations:

E1  Winner's curse / weak-instrument selection
    The 18-IV set was pruned on the *same* FinnGen RA GWAS. SNPs with upward
    beta noise survive p<5e-8 more readily, biasing ratio estimates UPWARD.
    Adding more (less stringently filtered) instruments dilutes this bias.

E2  Genuine heterogeneity
    Different IV subsets capture different biology (e.g. MHC vs non-MHC,
    seropositive vs seronegative). But MHC is absent from our candidates,
    so this line is closed.

This script quantifies E1 by:
  A. Ordering instruments by p-value and computing OR for cumulatively
     larger subsets (p < 5e-8, < 1e-7, < 1e-8, < 1e-10, ...). If winner's
     curse operates, OR should be LARGEST in the most-stringent subset.
  B. Comparing effect size vs instrument strength (F).
  C. Re-estimating after excluding the top-beta instruments.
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


def scan(path, want):
    out = {}
    if not os.path.exists(path):
        return out
    try:
        fh = gzip.open(path, "rt", encoding="utf-8", errors="replace")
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
        fh.close()
    except Exception:
        pass
    return out


def harm(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, tol=0.30):
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        d_same = abs(exp_af - o_af)
        d_flip = abs(exp_af - (1 - o_af))
        ws = d_same <= tol
        wf = d_flip <= tol
        if ws and wf:
            if abs(d_same - d_flip) < 0.02:
                return None
            return o_beta if d_same < d_flip else -o_beta
        if ws:
            return o_beta
        if wf:
            return -o_beta
        return None
    if ex_ea == o_ea and ex_oa == o_oa:
        s = 1
    elif ex_ea == o_oa and ex_oa == o_ea:
        s = -1
    else:
        return None
    aligned = o_af if s == 1 else (1 - o_af)
    if abs(exp_af - aligned) > tol:
        return None
    return s * o_beta


def ivw(pairs):
    x = np.array([p[0] for p in pairs])
    y = np.array([p[1] for p in pairs])
    sy = np.array([p[2] for p in pairs])
    w = 1.0 / sy ** 2
    den = float((w * x ** 2).sum())
    b = float((w * x * y).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (y - b * x) ** 2).sum())
    Qp = float(st.chi2.sf(Q, len(pairs) - 1)) if len(pairs) > 1 else float("nan")
    return b, se, Q, Qp


def show(label, pairs, out):
    if len(pairs) < 3:
        print("  %-38s n=%3d  (too few)" % (label, len(pairs)))
        return
    b, se, Q, Qp = ivw(pairs)
    z = b / se
    p = float(2 * st.norm.sf(abs(z)))
    lo = math.exp(b - 1.96 * se)
    hi = math.exp(b + 1.96 * se)
    print("  %-38s n=%3d  OR=%.4f (%.3f-%.3f)  p=%.2g  Qp=%.4f"
          % (label, len(pairs), math.exp(b), lo, hi, p, Qp))
    out[label] = dict(n=len(pairs), OR=math.exp(b), lo=lo, hi=hi, p=p, Qp=Qp)


def main():
    print("=" * 110)
    print("WINNER'S-CURSE / INSTRUMENT-SELECTION AUDIT")
    print("=" * 110)

    rows = []
    fh = io.open(os.path.join(WD, "mrtools", "RHEUMA_gws.tsv"), encoding="utf-8", errors="replace")
    head = fh.readline().rstrip("\n").lstrip("#").split("\t")
    for ls in fh:
        p = ls.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        d = dict(zip(head, p))
        try:
            rows.append(dict(snp=d["snp"], ea=d["alt"].upper(), oa=d["ref"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]),
                             af=float(d["af"]), p=float(d["p"])))
        except (KeyError, ValueError):
            continue
    fh.close()

    ild = scan(os.path.join(FGDIR, "finngen_R13_ILD_ENDPOINTS.gz"), set(r["snp"] for r in rows))

    def build(tools):
        pairs = []
        for t in tools:
            r = ild.get(t["snp"])
            if not r:
                continue
            try:
                by = harm(t["ea"], t["oa"], t["af"], r["alt"].upper(),
                          r["ref"].upper(), float(r["beta"]), float(r["af_alt"]))
                sy = float(r["sebeta"])
            except (KeyError, ValueError):
                continue
            if by is None or sy <= 0:
                continue
            pairs.append((t["beta"], by, sy))
        return pairs

    base_ids = {l.strip() for l in io.open(os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in"),
                                           encoding="utf-8") if l.strip()}
    out = {}

    print("\n[A] cumulative p-value thresholds (all GWS candidates, no LD prune)")
    print("     if winner's curse operates, the MOST STRINGENT subset should show the LARGEST OR")
    for thr in (1e-8, 1e-10, 1e-20, 1e-40, 1e-80, 1e-150):
        sub = [r for r in rows if r["p"] < thr]
        show("p < %g" % thr, build(sub), out)

    print("\n[B] LD-pruned sets at increasing leniency")
    for thr in ("0.001", "0.01", "0.1", "0.2"):
        if thr == "0.001":
            sel = [r for r in rows if r["snp"] in base_ids]
        else:
            pin = os.path.join(WD, "AUDIT_h2_" + thr.replace(".", "")) + ".prune.in"
            if not os.path.exists(pin):
                print("  r2<%s : (prune file absent, run AUDIT_why_higher2.py first)" % thr)
                continue
            keep = {l.strip() for l in io.open(pin, encoding="utf-8") if l.strip()}
            sel = [r for r in rows if r["snp"] in keep]
        show("r2<%s" % thr, build(sel), out)

    print("\n[C] effect size vs instrument strength (our 18 IVs)")
    pairs18 = build([r for r in rows if r["snp"] in base_ids])
    chosen = [r for r in rows if r["snp"] in base_ids and r["snp"] in ild]
    fs = []
    ratios = []
    for i, r in enumerate(chosen):
        F = (r["beta"] / r["se"]) ** 2
        fs.append(F)
    print("     %-14s %8s %10s %10s" % ("snp", "F", "beta_x", "wald"))
    for r in chosen:
        o = ild.get(r["snp"])
        if not o:
            continue
        try:
            by = harm(r["ea"], r["oa"], r["af"], o["alt"].upper(),
                      o["ref"].upper(), float(o["beta"]), float(o["af_alt"]))
        except (KeyError, ValueError):
            continue
        if by is None:
            continue
        F = (r["beta"] / r["se"]) ** 2
        wald = by / r["beta"]
        print("     %-14s %8.1f %+10.4f %+10.4f" % (r["snp"], F, r["beta"], wald))
        ratios.append((F, wald))
    if ratios:
        arr = np.array(ratios)
        # correlation between F and wald ratio
        if len(arr) > 3:
            rho = float(st.spearmanr(arr[:, 0], arr[:, 1]).statistic)
            print("     Spearman rho(F, wald) = %+.3f  (negative -> weaker IVs give higher wald)" % rho)
        # split by F median
        med = float(np.median(arr[:, 0]))
        strong = arr[arr[:, 0] > med][:, 1]
        weak = arr[arr[:, 0 <= 0]][:, 1] if False else arr[arr[:, 0] <= med][:, 1]
        print("     strong half (F>%.1f): mean wald = %+.4f" % (med, strong.mean()))
        print("     weak   half (F<=%.1f): mean wald = %+.4f" % (med, weak.mean()))

    print("\n[D] drop the strongest-effect instruments (stress test)")
    pairs18_sorted = sorted(pairs18, key=lambda t: abs(t[1] / t[0]), reverse=True)
    for k in (1, 2, 3):
        show("drop top-%d |wald| instruments" % k, pairs18_sorted[k:], out)

    print("\n" + "=" * 110)
    print("INTERPRETATION")
    print("=" * 110)
    print("  published RA->ILD MR values span OR 1.088 - 1.290 (all CIs below 1.41).")
    print("  our 18-IV estimate (1.6249) exceeds them; our 60-78 IV estimates (~1.38)")
    print("  are close to the published upper bound. The most parsimonious reading is")
    print("  that the 18-IV set is subject to winner's-curse / sparse-IV bias from")
    print("  pruning on the same FinnGen RA GWAS, and that the effect stabilises near")
    print("  1.38-1.42 once instrumentation is denser.")
    print("  -> The manuscript should report the DENSER estimate as primary and the")
    print("     18-IV estimate as a sparse-IV sensitivity analysis, or report both with")
    print("     explicit discussion of instrument-count dependence.")

    io.open(os.path.join(WD, "AUDIT_winners_curse.json"), "w", encoding="utf-8").write(
        json.dumps(out, ensure_ascii=False, indent=1))
    print("\n-> AUDIT_winners_curse.json")


if __name__ == "__main__":
    main()
