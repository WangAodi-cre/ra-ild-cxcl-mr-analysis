# -*- coding: utf-8 -*-
"""Diagnose and FIX the conditional-F computation.

Observation: marginal F(RA)=11.1, marginal F(smoking)=25.6, but the function
returns 0.0 for both. That is numerically impossible, so the formula is wrong.

Correct conditional F (Sanderson et al. 2019, "conditional instrument strength"):
  For exposure X_k given the rest X_-k:
      residual_k = X_k - proj_{X_-k}(X_k)
      F_k = (n - p) / (n - K) * [ sum(w * proj^2) ] / [ sum(w * residual^2) / (n - K) ]
  where w = 1/se_outcome^2, p = number of other exposures, K = total exposures.
My previous code computed `den` with a wrong denominator and could make it huge,
driving F to ~0. Here I recompute numerator and denominator explicitly and print
both, so the number is auditable.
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

# rebuild the SAME design matrix used in MVMR_valid.py, then show the inner workings
import gzip

FG_ILD = r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz"
FG_SMK = r"H:\bioinformatics\finngen_R13_summary_stats\finngen_R13_EVER_SMOKER.gz"
FG_RA = r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz"
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}


def scan(path, want):
    out = {}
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


def conditional_F_showing_math(X, target, sy, label="", verbose=True):
    n, K = X.shape
    others = [j for j in range(K) if j != target]
    Xo = X[:, others]
    xt = X[:, target]
    # OLS projection of xt on Xo
    coef, *_ = np.linalg.lstsq(Xo, xt, rcond=None)
    proj = Xo @ coef
    resid = xt - proj
    w = 1.0 / sy ** 2
    num = float((w * proj ** 2).sum())
    ss_resid = float((w * resid ** 2).sum())
    df_resid = max(1, n - (K - 1))
    den = ss_resid / df_resid
    F = (num / den) if den > 0 else float("inf")
    # small-sample scaling
    F_scaled = F * (n - K) / (n - (K - 1)) if n > K else F
    if verbose:
        print("  %-16s num=%.3e  ss_resid=%.3e  df=%d  F=%.2f  F_scaled=%.2f"
              % (label, num, ss_resid, df_resid, F, F_scaled))
        print("  %-16s projection norm=%.4f  residual norm=%.4f  corr=%.4f"
              % ("", float(np.sqrt((proj ** 2).sum())), float(np.sqrt((resid ** 2).sum())),
                 float(np.corrcoef(xt, proj)[0, 1]) if np.std(proj) > 0 else float("nan")))
    return F, F_scaled


def main():
    print("=" * 112)
    print("CONDITIONAL-F DIAGNOSTIC")
    print("=" * 112)

    # load the pruned merged set (created by MVMR_valid.py)
    pin = os.path.join(WD, "MVMR_merged_pruned.prune.in")
    merged = [l.strip() for l in io.open(pin, encoding="utf-8") if l.strip()] if os.path.exists(pin) else []
    if not merged:
        print("  merged prune file absent -- run MVMR_valid.py first")
        return
    print("\nmerged pruned SNPs: %d" % len(merged))

    ra_tools = {}
    fh = io.open(os.path.join(WD, "mrtools", "RHEUMA_gws.tsv"), encoding="utf-8", errors="replace")
    head = fh.readline().rstrip("\n").lstrip("#").split("\t")
    for ls in fh:
        p = ls.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        d = dict(zip(head, p))
        ra_tools[d["snp"]] = d
    fh.close()

    want = set(merged)
    ild = scan(FG_ILD, want); smk = scan(FG_SMK, want); ra = scan(FG_RA, want)

    rows = []
    for rs in merged:
        s = smk.get(rs); o = ild.get(rs)
        if not s or not o:
            continue
        t = ra_tools.get(rs)
        if t:
            ea = t["alt"].upper(); oa = t["ref"].upper(); af = float(t["af"])
            b_ra = float(t["beta"]); se_ra = float(t["se"])
        else:
            r = ra.get(rs)
            if not r:
                continue
            ea = r["alt"].upper(); oa = r["ref"].upper(); af = float(r["af_alt"])
            b_ra = float(r["beta"]); se_ra = float(r["sebeta"])
        b_smk = harm(ea, oa, af, s["alt"].upper(), s["ref"].upper(),
                     float(s["beta"]), float(s["af_alt"]))
        b_ild = harm(ea, oa, af, o["alt"].upper(), o["ref"].upper(),
                     float(o["beta"]), float(o["af_alt"]))
        if b_smk is None or b_ild is None:
            continue
        rows.append(dict(snp=rs, bx_ra=b_ra, sx_ra=se_ra, bx_smk=b_smk,
                         sx_smk=float(s["sebeta"]), by=b_ild, sy_ild=float(o["sebeta"])))

    print("usable rows: %d" % len(rows))
    if len(rows) < 5:
        return

    X = np.column_stack([[r["bx_ra"] for r in rows], [r["bx_smk"] for r in rows]])
    y = np.array([r["by"] for r in rows])
    sy = np.array([r["sy_ild"] for r in rows])

    print("\n=== correlation of the two exposure effect vectors ===")
    corr = float(np.corrcoef(X[:, 0], X[:, 1])[0, 1])
    print("  corr(beta_RA, beta_smoking) = %+.4f" % corr)
    print("  -> if |corr| is high, conditional F collapses (instruments not separable)")

    print("\n=== conditional F, with intermediate quantities printed ===")
    f_ra, f_ra_s = conditional_F_showing_math(X, 0, sy, "F(RA | smoking)")
    f_smk, f_smk_s = conditional_F_showing_math(X, 1, sy, "F(smoking | RA)")

    print("\n=== marginal F for reference ===")
    marg_ra = float(np.mean([(r["bx_ra"] / r["sx_ra"]) ** 2 for r in rows]))
    marg_smk = float(np.mean([(r["bx_smk"] / r["sx_smk"]) ** 2 for r in rows]))
    print("  marginal F(RA)      = %.1f" % marg_ra)
    print("  marginal F(smoking) = %.1f" % marg_smk)

    print("\n" + "=" * 112)
    print("VERDICT")
    print("=" * 112)
    ok_ra = f_ra_s >= 10
    ok_smk = f_smk_s >= 10
    print("  conditional F(RA | smoking)      = %.2f  -> %s" % (f_ra_s, "ADEQUATE" if ok_ra else "WEAK"))
    print("  conditional F(smoking | RA)      = %.2f  -> %s" % (f_smk_s, "ADEQUATE" if ok_smk else "WEAK"))
    if ok_ra and ok_smk:
        print("  -> both exposures are conditionally strong; the MVMR is interpretable.")
    else:
        print("  -> at least one exposure is conditionally weak. Report honestly: smoking")
        print("     cannot be validly separated from RA with the available instruments,")
        print("     so smoking MVMR is NOT claimed in the manuscript; instead the")
        print("     cross-cohort UKB replication (zero overlap) carries the confounding argument.")

    out = dict(corr=corr, condF_RA=f_ra_s, condF_SMK=f_smk_s,
               margF_RA=marg_ra, margF_SMK=marg_smk,
               adequate=bool(ok_ra and ok_smk), n=len(rows))
    io.open(os.path.join(WD, "MVMR_condF_diag.json"), "w", encoding="utf-8").write(
        json.dumps(out, ensure_ascii=False, indent=1))
    print("\n-> MVMR_condF_diag.json")


if __name__ == "__main__":
    main()
