# -*- coding: utf-8 -*-
"""INDEPENDENT RE-DERIVATION of (1) the reverse MR and (2) the equal-power control.

Rebuilds everything from raw FinnGen full sumstats, with no dependence on the
cached rev_ild_tools.tsv beyond cross-checking the SNP list.
"""
import gzip
import io
import json
import math
import os
import subprocess
import sys

import numpy as np
from scipy import stats as st

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
PLINK = r"H:\bioinformatics\ldref_1000g\plink.exe"
BIGREF = r"H:\bioinformatics\SMR\SMR\30.SMR\1000G.EUR.hg38\1000G_EUR_Phase3_hg38_nodup"
FGDIR = r"E:\DATA\FinnGen_R13\GWAS"
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}

FINNGEN = {
    "FG_ILD": "finngen_R13_ILD_ENDPOINTS.gz",
    "FG_RA": "finngen_R13_M13_RHEUMA.gz",
    "FG_SJOGREN": "finngen_R13_M13_SJOGREN.gz",
    "FG_SYSTCONNECT": "finngen_R13_M13_SYSTCONNECT.gz",
    "FG_SYSTSLCE": "finngen_R13_M13_SYSTSLCE.gz",
    "FG_LUPUS": "finngen_R13_L12_LUPUS.gz",
    "FG_MYOSITIS": "finngen_R13_M13_MYOSITIS.gz",
    "FG_PSORIASIS": "finngen_R13_L12_PSORIASIS.gz",
    "FG_CHD": "finngen_R13_I9_CHD.gz",
}


def scan(path, want):
    """Stream a FinnGen full sumstats file, returning {rsid: rec} for `want`."""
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
            hit = None
            for c in p[head.index("rsids")].split(","):
                c = c.strip()
                if c in want:
                    hit = c
                    break
            if hit is None:
                continue
            rec = dict(zip(head, p))
            rec["_rsid"] = hit
            out[hit] = rec
            if len(out) >= len(want):
                break
    return out


def harm(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, tol=0.30):
    """Corrected nearest-strand rule for palindromic pairs."""
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        d_same = abs(exp_af - o_af)
        d_flip = abs(exp_af - (1 - o_af))
        ws, wf = d_same <= tol, d_flip <= tol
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
        sign = 1
    elif ex_ea == o_oa and ex_oa == o_ea:
        sign = -1
    else:
        return None
    aligned = o_af if sign == 1 else (1 - o_af)
    if abs(exp_af - aligned) > tol:
        return None
    return sign * o_beta


def ivw(pairs):
    x = np.array([p[0] for p in pairs])
    y = np.array([p[1] for p in pairs])
    sy = np.array([p[2] for p in pairs])
    w = 1.0 / sy ** 2
    den = float((w * x ** 2).sum())
    b = float((w * x * y).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (y - b * x) ** 2).sum())
    return b, se, Q, (float(st.chi2.sf(Q, len(pairs) - 1)) if len(pairs) > 1 else float("nan"))


# ===================================================== 1. reverse MR rebuild
print("=" * 100)
print("REVERSE MR: independent rebuild from FinnGen ILD full sumstats")
print("=" * 100)

# step 1: extract GWS from the full ILD file
gws_ids = set()
path = os.path.join(FGDIR, FINNGEN["FG_ILD"])
n_rows = 0
with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
    head = None
    for line in fh:
        if line.startswith("#"):
            head = line.rstrip("\n").lstrip("#").split("\t")
            continue
        if head is None:
            continue
        n_rows += 1
        p = line.rstrip("\n").split("\t")
        try:
            pv = float(p[head.index("pval")])
        except (IndexError, ValueError):
            continue
        if pv < 5e-8:
            for c in p[head.index("rsids")].split(","):
                c = c.strip()
                if c.startswith("rs"):
                    gws_ids.add(c)
                    break
print("  rows scanned           : %d" % n_rows)
print("  GWS rsIDs (p<5e-8)     : %d" % len(gws_ids))

idf = os.path.join(WD, "AUDIT_rev_gws.ids")
with open(idf, "w", encoding="utf-8") as fh:
    fh.write("\n".join(sorted(gws_ids)) + "\n")

pre = os.path.join(WD, "AUDIT_rev_prune")
subprocess.run([PLINK, "--bfile", BIGREF, "--extract", idf,
                "--indep-pairwise", "1000", "50", "0.001", "--out", pre],
               capture_output=True, text=True)
pin = pre + ".prune.in"
keep = [l.strip() for l in open(pin, encoding="utf-8") if l.strip()] if os.path.exists(pin) else []
print("  after LD prune (r2<0.001): %d independent instruments" % len(keep))
print("  -> %s" % ", ".join(keep))

ild = scan(path, set(keep))
tools = []
for rs in keep:
    r = ild.get(rs)
    if not r:
        continue
    tools.append(dict(snp=rs, chr=r["chrom"], pos=int(r["pos"]),
                      ea=r["alt"].upper(), oa=r["ref"].upper(),
                      beta=float(r["beta"]), se=float(r["sebeta"]),
                      af=float(r["af_alt"]), p=float(r["pval"])))

print("\n  instruments with full data: %d" % len(tools))
print("  %-14s %-4s %-11s %-8s %10s %10s" % ("snp", "chr", "pos", "ea/oa", "beta", "p"))
for t in tools:
    print("  %-14s %-4s %-11d %-8s %10.4f %10.3g"
          % (t["snp"], t["chr"], t["pos"], t["ea"] + "/" + t["oa"], t["beta"], t["p"]))
F = [(t["beta"] / t["se"]) ** 2 for t in tools]
if F:
    print("  F: min=%.1f median=%.1f max=%.1f" % (min(F), float(np.median(F)), max(F)))

# step 2: reverse estimate for each endpoint
print("\n  reverse estimates (ILD instruments -> endpoint):")
print("  %-16s %3s %8s %8s %9s %8s %8s %6s"
      % ("endpoint", "n", "beta", "se", "p", "OR", "Qp", "sign"))
rev = {}
for ep, fname in FINNGEN.items():
    recs = scan(os.path.join(FGDIR, fname), set(t["snp"] for t in tools))
    pairs, used = [], []
    for t in tools:
        r = recs.get(t["snp"])
        if not r:
            continue
        try:
            by = harm(t["ea"], t["oa"], t["af"], r["alt"].upper(), r["ref"].upper(),
                      float(r["beta"]), float(r["af_alt"]))
        except (KeyError, ValueError):
            continue
        if by is None:
            continue
        pairs.append((t["beta"], by, float(r["sebeta"])))
        used.append(t["snp"])
    if len(pairs) < 2:
        print("  %-16s  <2 usable instruments" % ep)
        continue
    b, se, Q, Qp = ivw(pairs)
    z = b / se
    p = float(2 * st.norm.sf(abs(z)))
    sign = int(sum(1 for x_, y_, _ in pairs if x_ * y_ > 0))
    rev[ep] = dict(n=len(pairs), b=b, se=se, p=p, OR=math.exp(b), Qp=Qp,
                   sign="%d/%d" % (sign, len(pairs)), snps=used)
    print("  %-16s %3d %+8.4f %8.4f %9.3g %8.4f %8.4f %6s"
          % (ep, len(pairs), b, se, p, math.exp(b), Qp, "%d/%d" % (sign, len(pairs))))

# ================================================= 2. equal-power RA->endpoint
print()
print("=" * 100)
print("EQUAL-POWER CONTROL: same RA instruments -> each endpoint")
print("=" * 100)

RA_GWS = os.path.join(WD, "mrtools", "RHEUMA_gws.tsv")
RA_PRUNE = os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in")
keep_ra = {l.strip() for l in open(RA_PRUNE, encoding="utf-8") if l.strip()}
ra_tools = []
with open(RA_GWS, encoding="utf-8") as fh:
    head = fh.readline().rstrip("\n").lstrip("#").split("\t")
    for line in fh:
        p = line.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        d = dict(zip(head, p))
        if d["snp"] not in keep_ra:
            continue
        ra_tools.append(dict(snp=d["snp"], ea=d["alt"].upper(), oa=d["ref"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]), af=float(d["af"])))
print("  RA instruments: %d" % len(ra_tools))

NEFF = {"FG_RA": 15911, "FG_SYSTCONNECT": 16307, "FG_ILD": 6275,
        "FG_SJOGREN": 3379, "FG_SYSTSLCE": 881, "FG_LUPUS": 875,
        "FG_MYOSITIS": 974}

print("\n  %-16s %3s %6s %10s %10s %12s %12s"
      % ("endpoint", "n", "p<.05", "mean chi2", "max chi2", "N_eff", "chi2/N_eff*1e4"))
eq = {}
for ep in ["FG_RA", "FG_SYSTCONNECT", "FG_ILD", "FG_SJOGREN", "FG_SYSTSLCE",
           "FG_LUPUS", "FG_MYOSITIS", "FG_PSORIASIS", "FG_CHD"]:
    fname = FINNGEN.get(ep)
    if not fname:
        continue
    recs = scan(os.path.join(FGDIR, fname), set(t["snp"] for t in ra_tools))
    chi2 = []
    for t in ra_tools:
        r = recs.get(t["snp"])
        if not r:
            continue
        try:
            by = harm(t["ea"], t["oa"], t["af"], r["alt"].upper(), r["ref"].upper(),
                      float(r["beta"]), float(r["af_alt"]))
            sy = float(r["sebeta"])
        except (KeyError, ValueError):
            continue
        if by is None or sy <= 0:
            continue
        chi2.append((by / sy) ** 2)
    if not chi2:
        continue
    a = np.array(chi2)
    neff = NEFF.get(ep)
    m = float(a.mean())
    ratio = (m / neff * 1e4) if neff else float("nan")
    eq[ep] = dict(n=len(a), mean_chi2=m, max_chi2=float(a.max()),
                  n_p05=int((a > 3.8415).sum()), n_eff=neff,
                  chi2_per_neff=ratio)
    print("  %-16s %3d %6d %10.2f %10.2f %12s %12s"
          % (ep, len(a), int((a > 3.8415).sum()), m, float(a.max()),
             neff if neff else "-",
             ("%.2f" % ratio) if neff else "-"))

if "FG_RA" in eq and "FG_SYSTCONNECT" in eq:
    r1_, r2_ = eq["FG_RA"], eq["FG_SYSTCONNECT"]
    print("\n  KEY PAIR  FG_RA (N_eff=%d, chi2=%.2f)  vs  FG_SYSTCONNECT (N_eff=%d, chi2=%.2f)"
          % (r1_["n_eff"], r1_["mean_chi2"], r2_["n_eff"], r2_["mean_chi2"]))
    print("    N_eff ratio  = %.3f" % (r2_["n_eff"] / r1_["n_eff"]))
    print("    chi2 ratio   = %.3f  (FG_RA / FG_SYSTCONNECT)" % (r1_["mean_chi2"] / r2_["mean_chi2"]))
    print("    -> gradient cannot be explained by power: %s"
          % (abs(r2_["n_eff"] / r1_["n_eff"] - 1) < 0.10 and
             (r1_["mean_chi2"] / r2_["mean_chi2"]) > 1.5))

out = dict(reverse=rev, equal_power=eq,
           n_rows_scanned=n_rows, n_gws=len(gws_ids), n_tools=len(tools))
with open(os.path.join(WD, "AUDIT_reverse_equalpower.json"), "w", encoding="utf-8") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=1)
print("\n-> AUDIT_reverse_equalpower.json")
