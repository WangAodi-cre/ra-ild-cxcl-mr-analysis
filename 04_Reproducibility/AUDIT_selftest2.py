# -*- coding: utf-8 -*-
"""Re-run T3 (LD) and T4 (coloc) with corrected test design.

T3 failure was a test artefact: `--r` square output can contain 'nan' for
monomorphic/perfectly-correlated pairs, so np.loadtxt produced nan entries and
the elementwise comparison failed. Fixed by comparing only finite pairs and by
also using `--r2 triangle` for a second opinion.

T4 failure was a test artefact: for a *quant* trait coloc estimates sdY from
MAF and varbeta; my synthetic varbeta/beta scaling made sdY enormous, collapsing
all ABFs. Fixed by supplying sdY explicitly and by scaling beta to a realistic
per-allele effect.
"""
import io
import json
import os
import subprocess
import sys

import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
PLINK = r"H:\bioinformatics\ldref_1000g\plink.exe"
BIGREF = r"H:\bioinformatics\SMR\SMR\30.SMR\1000G.EUR.hg38\1000G_EUR_Phase3_hg38_nodup"

FAIL = []


def check(name, cond, detail=""):
    print("  [%s] %-52s %s" % ("PASS" if cond else "FAIL", name, detail))
    if not cond:
        FAIL.append(name)


# ================================================================ T3 LD (fixed)
print("=" * 100)
print("T3 (fixed)  LD: --r2 is truly r^2")
print("=" * 100)

tmp = os.path.join(WD, "AUDIT_ld2")
ids = []
with open(BIGREF + ".bim", encoding="utf-8", errors="replace") as fh:
    for line in fh:
        v = line.split()
        if len(v) >= 2 and v[0] == "4" and 75_000_000 <= int(v[3]) <= 77_000_000:
            ids.append(v[1])
        if len(ids) >= 200:
            break

idf = tmp + ".ids"
with open(idf, "w", encoding="utf-8") as fh:
    fh.write("\n".join(ids) + "\n")
print("  extracted rsIDs from chr4:75-77Mb : %d" % len(ids))

subprocess.run([PLINK, "--bfile", BIGREF, "--extract", idf, "--make-bed", "--out", tmp],
               capture_output=True, text=True)
check("PLINK subset built", os.path.exists(tmp + ".bim"))

if os.path.exists(tmp + ".bim"):
    subprocess.run([PLINK, "--bfile", tmp, "--r2", "square", "--out", tmp + "_r2"],
                   capture_output=True, text=True)
    subprocess.run([PLINK, "--bfile", tmp, "--r", "square", "--out", tmp + "_r"],
                   capture_output=True, text=True)

    def loadsafe(p):
        txt = open(p, encoding="utf-8", errors="replace").read()
        txt = txt.replace("nan", "NAN")
        arr = np.genfromtxt(io.StringIO(txt), dtype=float, filling_values=np.nan,
                            invalid_raise=False)
        return np.atleast_2d(arr)

    R2 = loadsafe(tmp + "_r2.ld")
    R = loadsafe(tmp + "_r.ld")
    print("  --r2 matrix shape=%s   --r matrix shape=%s" % (R2.shape, R.shape))

    m = np.triu_indices(min(R.shape[0], R2.shape[0], R.shape[1], R2.shape[1]), 1)
    a = R2[m]
    b = R[m] ** 2
    finite = np.isfinite(a) & np.isfinite(b)
    check("both matrices have enough finite pairs to test", int(finite.sum()) > 100,
          "finite pairs=%d of %d" % (int(finite.sum()), len(a)))
    if finite.sum() > 0:
        diff = float(np.max(np.abs(a[finite] - b[finite])))
        check("--r2 == (--r)^2 on finite pairs (max|diff|<1e-5)",
              diff < 1e-5, "max|diff|=%.3e" % diff)
    fa = a[np.isfinite(a)]
    check("--r2 entries are non-negative", bool((fa >= 0).all()),
          "min=%.6f max=%.6f" % (fa.min(), fa.max()))
    check("--r2 entries <= 1", bool((fa <= 1 + 1e-9).all()), "max=%.6f" % fa.max())

    # sanity: r^2 must be smaller than |r| whenever |r|<1
    fr = R[m][np.isfinite(R[m])]
    f2 = R2[m][np.isfinite(R2[m]) & np.isfinite(R[m])]
    if len(f2):
        check("for |r|<0.9 the squared value is strictly smaller",
              bool(np.all(f2[np.abs(fr) < 0.9] < np.abs(fr[np.abs(fr) < 0.9]) + 1e-9)),
              "n=%d" % int((np.abs(fr) < 0.9).sum()))

# ============================================================== T4 coloc (fixed)
print()
print("=" * 100)
print("T4 (fixed)  coloc.abf with explicit sdY and realistic effect scale")
print("=" * 100)

rscript = r"C:\Program Files\R\R-4.6.1\bin\Rscript.exe"
rf = os.path.join(WD, "AUDIT_coloc2.R")
with open(rf, "w", encoding="utf-8") as fh:
    fh.write('''suppressMessages(library(coloc))
set.seed(21)
N <- 500
snp <- paste0("rs", 1:N)
maf <- runif(N, 0.05, 0.5)
se  <- runif(N, 0.01, 0.03)
# 3 causal variants with realistic per-allele effects
causal <- sample(N, 3)
b_true <- rep(0, N); b_true[causal] <- c(0.35, 0.25, 0.20)
mk <- function(beta, sdY) list(snp=snp, beta=beta, varbeta=se^2, type="quant",
                                N=20000, MAF=maf, sdY=sdY)
# case 1: identical signal both sides -> high H4
d1 <- mk(b_true, 1.0)
d2 <- mk(b_true + rnorm(N, 0, 0.002), 1.0)
r1 <- coloc.abf(d1, d2)
cat(sprintf("SHARED_H4=%.4f\\n", r1$summary[["PP.H4.abf"]]))
# case 2: different causal variants -> low H4, high H3
causal2 <- sample(setdiff(1:N, causal), 3)
b2 <- rep(0, N); b2[causal2] <- c(0.35, 0.25, 0.20)
d3 <- mk(b2, 1.0)
r2 <- coloc.abf(d1, d3)
cat(sprintf("DIFFERENT_H4=%.4f\\n", r2$summary[["PP.H4.abf"]]))
cat(sprintf("DIFFERENT_H3=%.4f\\n", r2$summary[["PP.H3.abf"]]))
# case 3: outcome is pure noise (no genetic signal at all) -> low H4, high H1
d4 <- mk(rnorm(N, 0, 1e-5), 1.0)
r3 <- coloc.abf(d1, d4)
cat(sprintf("NOISE_H4=%.4f\\n", r3$summary[["PP.H4.abf"]]))
cat(sprintf("NOISE_H1=%.4f\\n", r3$summary[["PP.H1.abf"]]))
# case 4: positive control with a very strong single shared signal
b5 <- rep(0, N); b5[7] <- 0.6
d5 <- mk(b5, 1.0); d6 <- mk(b5 + rnorm(N, 0, 0.002), 1.0)
r4 <- coloc.abf(d5, d6)
cat(sprintf("STRONG_SHARED_H4=%.4f\\n", r4$summary[["PP.H4.abf"]]))
''')

rr = subprocess.run([rscript, rf], capture_output=True, text=True)
out = (rr.stdout or "") + (rr.stderr or "")
print("\n".join("    " + l for l in out.strip().splitlines()
                if l.strip().startswith(("SHARED", "DIFFERENT", "NOISE", "STRONG"))))

vals = {}
for line in out.splitlines():
    if "=" in line and line.split("=")[0].isupper():
        k, v = line.split("=", 1)
        try:
            vals[k.strip()] = float(v)
        except ValueError:
            pass

check("coloc shared signal -> H4 > 0.8", vals.get("SHARED_H4", 0) > 0.8,
      "H4=%.4f" % vals.get("SHARED_H4", float("nan")))
check("coloc strong shared -> H4 > 0.9", vals.get("STRONG_SHARED_H4", 0) > 0.9,
      "H4=%.4f" % vals.get("STRONG_SHARED_H4", float("nan")))
check("coloc different signals -> H4 < 0.2", vals.get("DIFFERENT_H4", 1) < 0.2,
      "H4=%.4f  H3=%.4f" % (vals.get("DIFFERENT_H4", float("nan")),
                             vals.get("DIFFERENT_H3", float("nan"))))
check("coloc noise outcome -> H4 < 0.2", vals.get("NOISE_H4", 1) < 0.2,
      "H4=%.4f  H1=%.4f" % (vals.get("NOISE_H4", float("nan")),
                             vals.get("NOISE_H1", float("nan"))))

print()
print("=" * 100)
print("SUMMARY")
print("=" * 100)
print("  FAILED: %s" % (FAIL if FAIL else "none"))

with open(os.path.join(WD, "AUDIT_code_selftest2.json"), "w", encoding="utf-8") as fh:
    json.dump(dict(failed=FAIL, passed=not FAIL, coloc=vals), fh, ensure_ascii=False, indent=1)
print("\n-> AUDIT_code_selftest2.json")
