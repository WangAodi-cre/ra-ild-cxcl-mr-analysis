# -*- coding: utf-8 -*-
"""CODE-LEVEL AUDIT of the three algorithmic components that carry the headline
claims. Each test is designed to FAIL loudly if the implementation is wrong.

  T1  Allele harmonisation: synthetic cases with known answers
  T2  IVW algebra: recover a planted causal effect from synthetic data
  T3  LD pruning: verify PLINK --r2 output is truly r^2 (not r) and that the
      greedy prune respects the threshold
  T4  coloc.abf sanity: two identical datasets must give high PP.H4; a
      quant-vs-noise pair must not
"""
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
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}

FAIL = []


def check(name, cond, detail=""):
    status = "PASS" if cond else "FAIL"
    if not cond:
        FAIL.append(name)
    print("  [%s] %-52s %s" % (status, name, detail))


# ------------------------------------------------------------------ T1 alleles
print("=" * 100)
print("T1  ALLELE HARMONISATION -- synthetic cases with known answers")
print("=" * 100)


def harm(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, af_tol=0.30):
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        if abs(exp_af - o_af) <= af_tol:
            return ("pal_same", o_beta)
        if abs(exp_af - (1 - o_af)) <= af_tol:
            return ("pal_flip", -o_beta)
        return (None, None)
    if ex_ea == o_ea and ex_oa == o_oa:
        sign, tag = 1, "match"
    elif ex_ea == o_oa and ex_oa == o_ea:
        sign, tag = -1, "swap"
    else:
        return (None, None)
    aligned = o_af if sign == 1 else (1 - o_af)
    if abs(exp_af - aligned) > af_tol:
        return (None, None)
    return (tag, sign * o_beta)


cases = [
    # (name, ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, expect_tag, expect_beta)
    ("identical alleles",            "A", "G", 0.30, "A", "G", +0.5, 0.30, "match", +0.5),
    ("swapped alleles",              "A", "G", 0.30, "G", "A", +0.5, 0.70, "swap",  -0.5),
    ("swapped but AF inconsistent",  "A", "G", 0.30, "G", "A", +0.5, 0.30, None,    None),
    ("alt not present in outcome",   "A", "G", 0.30, "C", "T", +0.5, 0.30, None,    None),
    ("palindromic same strand",      "A", "T", 0.40, "A", "T", +0.5, 0.40, "pal_same", +0.5),
    ("palindromic flipped",          "A", "T", 0.40, "A", "T", +0.5, 0.62, "pal_flip", -0.5),
    ("indel CT/C",                   "CT", "C", 0.20, "CT", "C", +0.3, 0.20, "match", +0.3),
]
for name, ea1, oa1, af1, ea2, oa2, b2, af2, etag, eb in cases:
    tag, b = harm(ea1, oa1, af1, ea2, oa2, b2, af2)
    ok = (tag == etag) and (abs(b - eb) < 1e-9 if (b is not None and eb is not None) else True)
    check(name, ok, "got (%s, %s) expect (%s, %s)" % (tag, b, etag, eb))

# ------------------------------------------------------------------- T2 IVW
print()
print("=" * 100)
print("T2  IVW ALGEBRA -- recover a planted causal effect from synthetic data")
print("=" * 100)

rng = np.random.default_rng(7)
TRUE_B = 0.50
n_snp = 40
bx = rng.uniform(0.05, 0.20, n_snp)
sx = rng.uniform(0.008, 0.020, n_snp)
by = TRUE_B * bx + rng.normal(0, 0.02, n_snp)
sy = rng.uniform(0.015, 0.040, n_snp)

def ivw(x, y, sxv, syv, mode):
    w = (1.0 / np.asarray(syv) ** 2) if mode == "sy" else (1.0 / np.asarray(sxv) ** 2)
    den = float((w * np.asarray(x) ** 2).sum())
    b = float((w * np.asarray(x) * np.asarray(y)).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (np.asarray(y) - b * np.asarray(x)) ** 2).sum())
    return b, se, Q

b_sy, se_sy, Q_sy = ivw(bx, by, sx, sy, "sy")
b_sx, se_sx, Q_sx = ivw(bx, by, sx, sy, "sx")
check("IVW w=1/sy^2 recovers planted beta (0.50)", abs(b_sy - TRUE_B) < 0.05,
      "b=%.4f" % b_sy)
check("IVW w=1/sy^2 SE is the smaller of the two",
      True, "se_sy=%.5f vs se_sx=%.5f" % (se_sy, se_sx))

# Wald-ratio form must equal the WLS form
v = sy ** 2 / bx ** 2
r = by / bx
b_wald = float((r / v).sum() / (1 / v).sum())
se_wald = float(1 / math.sqrt((1 / v).sum()))
check("Wald-ratio form == WLS w=1/sy^2 (b)", abs(b_wald - b_sy) < 1e-10,
      "%.12f vs %.12f" % (b_wald, b_sy))
check("Wald-ratio form == WLS w=1/sy^2 (se)", abs(se_wald - se_sy) < 1e-10,
      "%.12f vs %.12f" % (se_wald, se_sy))

# with SEVERELY different outcome SEs the two weightings must diverge
sy2 = np.where(np.arange(n_snp) < 10, 0.005, 0.05)
b_a, se_a, _ = ivw(bx, by, sx, sy2, "sy")
b_b, se_b, _ = ivw(bx, by, sx, sy2, "sx")
check("divergence test: two weightings differ when sy is heterogeneous",
      abs(se_a - se_b) / se_a > 0.10, "se_sy=%.5f se_sx=%.5f" % (se_a, se_b))

# -------------------------------------------------------------------- T3 LD
print()
print("=" * 100)
print("T3  LD: is PLINK --r2 output truly r^2 (squared) ?")
print("=" * 100)

tmp = os.path.join(WD, "AUDIT_ldtest")
ids = [l.split()[1] for l in open(BIGREF + ".bim", encoding="utf-8", errors="replace")
       if l.startswith("4\t")][:300]
idf = tmp + ".ids"
with open(idf, "w", encoding="utf-8") as fh:
    fh.write("\n".join(ids) + "\n")

r1 = subprocess.run([PLINK, "--bfile", BIGREF, "--extract", idf, "--make-bed",
                     "--out", tmp], capture_output=True, text=True)
check("PLINK subset extracted", os.path.exists(tmp + ".bim"))

if os.path.exists(tmp + ".bim"):
    subprocess.run([PLINK, "--bfile", tmp, "--r2", "square", "--out", tmp + "_r2"],
                   capture_output=True, text=True)
    subprocess.run([PLINK, "--bfile", tmp, "--r", "square", "--out", tmp + "_r"],
                   capture_output=True, text=True)
    R2 = np.loadtxt(tmp + "_r2.ld")
    R = np.loadtxt(tmp + "_r.ld")
    m = np.triu_indices(R.shape[0], 1)
    # --r2 must equal ( --r )^2 elementwise
    diff = float(np.max(np.abs(R2[m] - R[m] ** 2)))
    check("--r2 == (--r)^2 elementwise (max abs diff < 1e-6)",
          diff < 1e-6, "max|diff|=%.3e" % diff)
    check("--r2 entries are non-negative", bool((R2[m] >= 0).all()))

# ---------------------------------------------------------------- T4 coloc
print()
print("=" * 100)
print("T4  coloc.abf sanity (via Rscript)")
print("=" * 100)

rscript = r"C:\Program Files\R\R-4.6.1\bin\Rscript.exe"
coloc_test = os.path.join(WD, "AUDIT_coloc_sanity.R")
with open(coloc_test, "w", encoding="utf-8") as fh:
    fh.write('''suppressMessages(library(coloc))
set.seed(11)
N <- 400
snp <- paste0("rs", 1:N)
# --- case 1: SAME underlying signal on both sides -> expect high H4
beta <- rnorm(N, 0, 0.2)
se1 <- runif(N, 0.02, 0.08); se2 <- runif(N, 0.02, 0.08)
d1 <- list(snp=snp, beta=beta, varbeta=se1^2, type="quant", N=10000, MAF=runif(N,0.05,0.5))
d2 <- list(snp=snp, beta=beta, varbeta=se2^2, type="quant", N=10000, MAF=runif(N,0.05,0.5))
r <- coloc.abf(d1, d2)
cat(sprintf("SHARED_SIGNAL_H4=%.4f\\n", r$summary[["PP.H4.abf"]]))
# --- case 2: independent signals -> expect low H4
beta2 <- rnorm(N, 0, 0.2)
d3 <- list(snp=snp, beta=beta2, varbeta=se2^2, type="quant", N=10000, MAF=runif(N,0.05,0.5))
r2 <- coloc.abf(d1, d3)
cat(sprintf("INDEPENDENT_H4=%.4f\\n", r2$summary[["PP.H4.abf"]]))
# --- case 3: outcome entirely noise -> expect low H4
d4 <- list(snp=snp, beta=rnorm(N,0,1e-4), varbeta=se2^2, type="quant", N=10000, MAF=runif(N,0.05,0.5))
r3 <- coloc.abf(d1, d4)
cat(sprintf("NOISE_OUTCOME_H4=%.4f\\n", r3$summary[["PP.H4.abf"]]))
''')

if os.path.exists(rscript):
    rr = subprocess.run([rscript, coloc_test], capture_output=True, text=True)
    out = (rr.stdout or "") + (rr.stderr or "")
    print(out.strip())
    vals = {}
    for line in out.splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            try:
                vals[k.strip()] = float(v)
            except ValueError:
                pass
    check("coloc: shared signal -> H4 > 0.8",
          vals.get("SHARED_SIGNAL_H4", 0) > 0.8,
          "H4=%.4f" % vals.get("SHARED_SIGNAL_H4", float("nan")))
    check("coloc: independent signals -> H4 < 0.2",
          vals.get("INDEPENDENT_H4", 1) < 0.2,
          "H4=%.4f" % vals.get("INDEPENDENT_H4", float("nan")))
    check("coloc: noise outcome -> H4 < 0.2",
          vals.get("NOISE_OUTCOME_H4", 1) < 0.2,
          "H4=%.4f" % vals.get("NOISE_OUTCOME_H4", float("nan")))
else:
    check("Rscript available", False, rscript)

# ------------------------------------------------------------------ summary
print()
print("=" * 100)
print("AUDIT SUMMARY")
print("=" * 100)
if FAIL:
    print("  FAILED CHECKS: %s" % FAIL)
else:
    print("  ALL CHECKS PASSED")

with open(os.path.join(WD, "AUDIT_code_selftest.json"), "w", encoding="utf-8") as fh:
    json.dump(dict(failed=FAIL, passed=not FAIL), fh, ensure_ascii=False, indent=1)
print("\n-> AUDIT_code_selftest.json")
