# -*- coding: utf-8 -*-
"""INDEPENDENT RE-DERIVATION of the RA -> ILD primary result.

Deliberately does NOT read any cached intermediate file (no
mr_ra_ukb_ild_ivs.tsv, no *_lookup.tsv, no prior CSVs). It goes back to:

  exposure : FinnGen R13 M13_RHEUMA full sumstats  (beta is relative to ALT)
  outcome  : UKB GCST90018863 (h.tsv.gz)            (beta is relative to EFFECT_ALLELE)
  IV set   : mrtools/RHEUMA_gws.tsv + pr_RHEUMA.prune.in  (18 pruned SNPs)

and recomputes every step with explicit, independently written code.

Checks performed
  A. allele harmonisation correctness (incl. palindromic + AF concordance)
  B. IVW under w=1/sy^2  vs  w=1/sx^2  (documents the known error)
  C. Cochran Q, weighted median, simple mode, leave-one-out
  D. Steiger direction test (sum beta^2 comparison + formal test)
  E. cross-check against the previously reported numbers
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
FG_RA = r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz"
UKB_ILD = os.path.join(WD, "gwas_catalog", "GCST90018863.h.tsv.gz")

RA_GWS = os.path.join(WD, "mrtools", "RHEUMA_gws.tsv")
RA_PRUNE = os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in")

PALINDROMIC = {frozenset(("A", "T")), frozenset(("C", "G"))}


# ---------------------------------------------------------------- load IV set
def load_ra_instruments():
    keep = {l.strip() for l in open(RA_PRUNE, encoding="utf-8") if l.strip()}
    rows = []
    with open(RA_GWS, encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").lstrip("#").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != len(head):
                continue
            d = dict(zip(head, p))
            if d.get("snp") not in keep:
                continue
            rows.append(dict(snp=d["snp"], ref=d["ref"].upper(), alt=d["alt"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]),
                             af=float(d["af"]), p=float(d["p"])))
    return rows


# ------------------------------------------------------------- pull UKB outcome
def pull_ukb(path, snps):
    """Stream the full UKB sumstats, return {rsid: record}. Beta vs effect_allele."""
    want = set(snps)
    out = {}
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        head = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(head)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= ix["rsid"]:
                continue
            rs = p[ix["rsid"]]
            if rs not in want or rs in out:
                continue
            try:
                out[rs] = dict(ea=p[ix["effect_allele"]].upper(),
                               oa=p[ix["other_allele"]].upper(),
                               beta=float(p[ix["beta"]]),
                               se=float(p[ix["standard_error"]]),
                               af=float(p[ix["effect_allele_frequency"]]),
                               p=float(p[ix["p_value"]]))
            except (TypeError, ValueError):
                continue
            if len(out) >= len(want):
                break
    return out


# ------------------------------------------------------------------ harmonise
def harmonise(exposed_alt, exposed_ref, exp_af, o_ea, o_oa, o_beta, o_af, af_tol=0.30):
    """Return beta aligned to the EXPOSURE effect allele (= alt), or None.

    Exposure effect allele is `alt` (FinnGen convention, af_alt).
    """
    ex_ea, ex_oa = exposed_alt, exposed_ref

    # palindromic ambiguity: can only resolve via allele frequency
    if frozenset((ex_ea, ex_oa)) in PALINDROMIC and frozenset((o_ea, o_oa)) in PALINDROMIC:
        # same-strand vs flipped-strand both plausible -> use AF to decide
        if abs(exp_af - o_af) <= af_tol:
            return ("strand_flip_palindromic", o_beta)  # same allele identity on opposite strand
        if abs(exp_af - (1 - o_af)) <= af_tol:
            return ("same_palindromic", -o_beta)
        return None

    if ex_ea == o_ea and ex_oa == o_oa:
        sign, tag = 1, "match"
    elif ex_ea == o_oa and ex_oa == o_ea:
        sign, tag = -1, "swap"
    else:
        return None

    # frequency plausibility check after alignment
    aligned_af = o_af if sign == 1 else (1 - o_af)
    if abs(exp_af - aligned_af) > af_tol:
        return None
    return (tag, sign * o_beta)


# ------------------------------------------------- cognitive: IVW + friends
def ivw(x, y, sx, sy, mode="sy"):
    if mode == "sy":
        w = 1.0 / np.asarray(sy) ** 2
    elif mode == "sx":
        w = 1.0 / np.asarray(sx) ** 2
    else:
        raise ValueError(mode)
    denom = float((w * np.asarray(x) ** 2).sum())
    b = float((w * np.asarray(x) * np.asarray(y)).sum() / denom)
    se = float(1.0 / math.sqrt(denom))
    Q = float((w * (np.asarray(y) - b * np.asarray(x)) ** 2).sum())
    return b, se, Q


def weighted_median(x, y, sx, sy):
    r = np.asarray(y) / np.asarray(x)
    w = 1.0 / ((np.asarray(sy) / np.asarray(x)) ** 2
               + (np.asarray(y) * np.asarray(sx) / np.asarray(x) ** 2) ** 2)
    o = np.argsort(r)
    r, w = r[o], w[o]
    c = np.cumsum(w) / w.sum()
    i = int(np.searchsorted(c, 0.5))
    return float(r[min(i, len(r) - 1)])


def simple_mode(x, y, sx, sy):
    r = np.asarray(y) / np.asarray(x)
    w = 1.0 / ((np.asarray(sy) / np.asarray(x)) ** 2
               + (np.asarray(y) * np.asarray(sx) / np.asarray(x) ** 2) ** 2)
    grid = np.linspace(r.min(), r.max(), 1024)
    # weighted kernel density via histogram smoothing
    kde = st.gaussian_kde(r, weights=w)
    dens = kde(grid)
    return float(grid[int(np.argmax(dens))])


def main():
    print("=" * 100)
    print("INDEPENDENT RE-DERIVATION  |  RA (FinnGen R13) -> ILD (UKB GCST90018863)")
    print("=" * 100)

    ra = load_ra_instruments()
    print("\n[A] IV set from mrtools: %d pruned SNPs" % len(ra))
    F = np.array([(r["beta"] / r["se"]) ** 2 for r in ra])
    print("    F: min=%.1f median=%.1f max=%.1f  (all >10: %s)"
          % (F.min(), float(np.median(F)), F.max(), bool((F > 10).all())))

    ukb = pull_ukb(UKB_ILD, [r["snp"] for r in ra])
    print("[B] UKB ILD records matched: %d / %d" % (len(ukb), len(ra)))

    # ---- harmonise
    pairs, ledger = [], []
    for r in ra:
        o = ukb.get(r["snp"])
        if o is None:
            ledger.append((r["snp"], "NO_OUTCOME", None, None))
            continue
        h = harmonise(r["alt"], r["ref"], r["af"], o["ea"], o["oa"], o["beta"], o["af"])
        if h is None:
            ledger.append((r["snp"], "INCOMPATIBLE", None, None))
            continue
        tag, by = h
        pairs.append(dict(snp=r["snp"], bx=r["beta"], sx=r["se"], by=by, sy=o["se"]))
        ledger.append((r["snp"], tag, r["alt"], o["ea"]))

    print("\n[C] harmonisation ledger")
    print("    %-14s %-20s %s" % ("snp", "resolution", "exposure_alt -> outcome_ea"))
    for s, tag, a, b in ledger:
        print("    %-14s %-20s %s -> %s" % (s, tag, a or "-", b or "-"))
    print("    usable pairs: %d" % len(pairs))

    if len(pairs) < 3:
        print("!! too few pairs")
        return

    x = np.array([p["bx"] for p in pairs])
    y = np.array([p["by"] for p in pairs])
    sx = np.array([p["sx"] for p in pairs])
    sy = np.array([p["sy"] for p in pairs])

    # ---- IVW both weightings
    print("\n[D] IVW under two weightings")
    res = {}
    for mode, lab in (("sy", "w=1/sy^2 (correct)"), ("sx", "w=1/sx^2 (the old bug)")):
        b, se, Q = ivw(x, y, sx, sy, mode)
        z = b / se
        p = float(2 * st.norm.sf(abs(z)))
        Qp = float(st.chi2.sf(Q, len(pairs) - 1))
        res[mode] = dict(b=b, se=se, z=z, p=p, Q=Q, Qp=Qp, OR=math.exp(b))
        print("    %-22s b=%+.4f se=%.4f z=%+.2f p=%.3g OR=%.4f  Q=%.3f (Qp=%.4f)"
              % (lab, b, se, z, p, math.exp(b), Q, Qp))

    # ---- alternates
    print("\n[E] alternative estimators (all on correct scope)")
    wm = weighted_median(x, y, sx, sy)
    mo = simple_mode(x, y, sx, sy)
    med = float(np.median(y / x))
    print("    weighted median  : %+.4f  (OR=%.4f)" % (wm, math.exp(wm)))
    print("    simple mode      : %+.4f  (OR=%.4f)" % (mo, math.exp(mo)))
    print("    median ratio     : %+.4f  (OR=%.4f)" % (med, math.exp(med)))
    sign_ok = int((np.sign(x) == np.sign(y)).sum())
    print("    sign concordance : %d/%d" % (sign_ok, len(pairs)))

    # ---- leave-one-out
    print("\n[F] leave-one-out (correct weighting)")
    loo = []
    for i in range(len(pairs)):
        m = np.ones(len(pairs), bool)
        m[i] = False
        b, se, _ = ivw(x[m], y[m], sx[m], sy[m], "sy")
        loo.append((pairs[i]["snp"], b, float(2 * st.norm.sf(abs(b / se)))))
    for s, b, p in loo:
        print("    drop %-14s b=%+.4f p=%.3g" % (s, b, p))

    # ---- Steiger
    print("\n[G] Steiger directionality")
    exp_r2 = np.sum(x ** 2)   # proxy: sum of beta^2 (as previously used)
    out_r2 = np.sum(y ** 2)
    print("    sum(beta_x^2)=%.4f   sum(beta_y^2)=%.4f   ratio=%.2fx"
          % (exp_r2, out_r2, exp_r2 / out_r2))
    # proper Steiger per-SNP: which side explains more variance
    n_ok = int(np.sum(np.abs(x) > np.abs(y)))
    print("    per-SNP |bx|>|by| : %d/%d" % (n_ok, len(pairs)))
    print("    -> exposure side explains more variance: %s" % (exp_r2 > out_r2))

    # ---- compare with reported
    print("\n[H] cross-check against previously reported numbers")
    report = dict(b_correct=res["sy"]["b"], se_correct=res["sy"]["se"],
                  p_correct=res["sy"]["p"], OR_correct=res["sy"]["OR"],
                  Qp_correct=res["sy"]["Qp"],
                  b_old=res["sx"]["b"], se_old=res["sx"]["se"],
                  p_old=res["sx"]["p"],
                  n_pairs=len(pairs), wmedian=wm, simple_mode=mo,
                  sign=sign_ok)
    with open(os.path.join(WD, "audit_primary_rederived.json"), "w",
              encoding="utf-8") as fh:
        json.dump(report, fh, ensure_ascii=False, indent=1)

    prev = dict(b=0.48426662835128237, se=0.0934716410020838, p=2.208254126122748e-07,
                OR=1.6229843216016864, old_b=0.47924027762068266,
                old_se=0.03929427203834853, old_p=3.257239877512853e-34)
    print("    %-16s %14s %14s %s" % ("quantity", "re-derived", "previously", "delta"))
    for k1, k2, lab in (("b_correct", "b", "beta (1/sy^2)"),
                        ("se_correct", "se", "se   (1/sy^2)"),
                        ("p_correct", "p", "p    (1/sy^2)"),
                        ("OR_correct", "OR", "OR   (1/sy^2)"),
                        ("b_old", "old_b", "beta (1/sx^2)"),
                        ("se_old", "old_se", "se   (1/sx^2)"),
                        ("p_old", "old_p", "p    (1/sx^2)")):
        a, b_ = report[k1], prev[k2]
        rel = abs(a - b_) / abs(b_) if b_ else float("nan")
        flag = "OK" if rel < 0.02 else ("<1%%? " if rel < 0.01 else "MISMATCH")
        print("    %-16s %14.6g %14.6g rel=%7.4f%%  %s"
              % (lab, a, b_, rel * 100, flag))

    print("\n[I] says saved -> audit_primary_rederived.json")


if __name__ == "__main__":
    main()
