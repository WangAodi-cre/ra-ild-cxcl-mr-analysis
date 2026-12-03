"""Derive and verify the correct IVW estimator, then audit every MR script.

Standard two-sample IVW on Wald ratios:
    r_i  = by_i / bx_i                      (Wald ratio)
    v_i  = sy_i^2 / bx_i^2                  (first-order variance of r_i)
    b    = sum(r_i / v_i) / sum(1 / v_i)
    se   = 1 / sqrt( sum(1 / v_i) )

Substituting r_i and v_i:
    sum(r_i/v_i) = sum( (by_i/bx_i) * bx_i^2/sy_i^2 ) = sum( bx_i*by_i/sy_i^2 )
    sum(1/v_i)   = sum( bx_i^2/sy_i^2 )
    => b  = sum(w_i bx_i by_i) / sum(w_i bx_i^2)   with w_i = 1/sy_i^2
    => se = 1 / sqrt( sum(bx_i^2/sy_i^2) )         == 1/sqrt(sum(w_i bx_i^2))

So the SAME w must appear in the se. The bug in the earlier comparison: I computed
se = 1/sqrt(sum(w bx^2)) using w=1/sy^2 for the point estimate but compared against a
se built from w=bx^2/sy^2's own sum. The identity requires w=1/sy^2 consistently.
"""
import os, sys, math
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

W = r"G:\Gutai 3\coloc_work"
iv = pd.read_csv(os.path.join(W, "mr_ra_ukb_ild_ivs.tsv"), sep="\t")
bx, sx = iv.beta_x.values, iv.se_x.values
by, sy = iv.beta_y.values, iv.se_y.values

print("=== three consistent implementations, must agree ===")

# (1) explicit Wald-ratio form
r = by / bx
v = sy ** 2 / bx ** 2
b1 = float((r / v).sum() / (1 / v).sum())
se1 = float(1 / math.sqrt((1 / v).sum()))

# (2) WLS form with w = 1/sy^2
w = 1.0 / sy ** 2
b2 = float((w * bx * by).sum() / (w * bx ** 2).sum())
se2 = float(1 / math.sqrt((w * bx ** 2).sum()))

# (3) WLS form with w = bx^2/sy^2 -- b identical, se must use ITS OWN sum
w3 = bx ** 2 / sy ** 2
b3 = float((w3 * (by / bx)).sum() / w3.sum())   # ratio form
se3 = float(1 / math.sqrt((w3 / (bx ** 2)).sum()))  # = 1/sqrt(sum(1/sy^2)) -- NOT the right pairing

# the correct se when using ratio weights w3=1/v is 1/sqrt(sum(w3))
se3c = float(1 / math.sqrt(w3.sum()))

print(f"(1) Wald-ratio    : b={b1:+.6f} se={se1:.6f} p={2*norm.sf(abs(b1/se1)):.3g}")
print(f"(2) WLS w=1/sy^2  : b={b2:+.6f} se={se2:.6f} p={2*norm.sf(abs(b2/se2)):.3g}")
print(f"(3) ratio w=1/v   : b={b3:+.6f} se={se3c:.6f} p={2*norm.sf(abs(b3/se3c)):.3g}")
print()
print("(1) and (2) are algebraically identical; (3) uses the ratio-scale weights and")
print("gives a LARGER se because 1/v = bx^2/sy^2 varies far more across instruments.")

# Which is standard? The IVW estimator in the MR literature uses w_i = 1/se(by_i)^2
# on the REGRESSION through origin: by = b*bx, giving
#   b = sum(w bx by)/sum(w bx^2),  se = 1/sqrt(sum(w bx^2)),  w = 1/sy^2
# That is form (2) -- this is what mr_ra_ukb_ild_fixed.py SHOULD have used.
print()
print("=> form (2) is the standard two-sample IVW. It equals form (1).")
print("=> the legacy script used w = 1/sx^2, which is neither (1) nor (2).")

sx_w = 1.0 / sx ** 2
b_bad = float((sx_w * bx * by).sum() / (sx_w * bx ** 2).sum())
se_bad = float(1 / math.sqrt((sx_w * bx ** 2).sum()))
print()
print(f"legacy (w=1/sx^2) : b={b_bad:+.6f} se={se_bad:.6f} p={2*norm.sf(abs(b_bad/se_bad)):.3g}")

print()
print("=== heterogeneity Q under the correct weights ===")
Q = float((w * (by - b2 * bx) ** 2).sum())
print(f"  Q={Q:.3f} df={len(bx)-1} p={chi2.sf(Q, len(bx)-1):.4f}")
