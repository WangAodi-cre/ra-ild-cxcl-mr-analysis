"""Recompute the GTEx tissue eQTL MR under the CORRECT IVW weighting.

The original mr_egtl_final.py used w = 1/sx^2 (exposure SE). This recomputes
every pair with w = 1/sy^2 using the SAME harmonised records and pruned IV sets,
so the only change is the weight. Compare side by side and flag any pair whose
significance materially degrades.
"""
import os, sys, json, math
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

W = r"G:\Gutai 3\coloc_work"
LD = os.path.join(W, "ivsets2")
recs = json.load(open(os.path.join(W, "egtl_harmonised.json")))
by = {}
for r in recs:
    by.setdefault((r["gene"], r["tissue"]), []).append(r)

def rows_for(rs, oc):
    o = []
    for r in rs:
        y = r.get(oc)
        if not y:
            continue
        F = (r["slope"] / r["se_e"]) ** 2
        if F < 10:
            continue
        o.append(dict(rsid=r["rsid"], bx=r["slope"], sx=r["se_e"],
                      by=y["beta"], sy=y["se"], F=F))
    return o

def est(rr, mode):
    bx = np.array([r["bx"] for r in rr]); by_ = np.array([r["by"] for r in rr])
    sx = np.array([r["sx"] for r in rr]); sy = np.array([r["sy"] for r in rr])
    if len(rr) >= 2:
        w = (1.0 / sy ** 2) if mode == "sy" else (1.0 / sx ** 2)
        b = float((w * bx * by_).sum() / (w * bx ** 2).sum())
        se = float(1.0 / math.sqrt((w * bx ** 2).sum()))
        Q = float((w * (by_ - b * bx) ** 2).sum())
        Qp = float(chi2.sf(Q, len(rr) - 1))
        m = "IVW"
    else:
        b = float(by_[0] / bx[0])
        se = float(math.sqrt(sy[0] ** 2 / bx[0] ** 2
                             + (by_[0] ** 2 * sx[0] ** 2) / bx[0] ** 4))
        Q = float("nan"); Qp = float("nan"); m = "Wald"
    z = b / se
    return dict(b=b, se=se, z=z, p=float(2 * norm.sf(abs(z))), Q=Q, Qp=Qp,
                n=len(rr), method=m,
                sign=int((np.sign(bx) == np.sign(by_)).sum()),
                ivs=";".join(r["rsid"] for r in rr),
                Fmin=float(min(r["F"] for r in rr)))

out = []
for (g, t), rs in sorted(by.items()):
    pf = os.path.join(LD, "%s__%s.pruned" % (g, t))
    if not os.path.exists(pf):
        continue
    plist = set(json.load(open(pf)))
    sub = [r for r in rs if r["rsid"] in plist]
    for oc in ["FG_ILD", "FG_RA", "UKB_ILD", "UKB_PF"]:
        rr = rows_for(sub, oc)
        if not rr:
            continue
        a = est(rr, "sx"); b = est(rr, "sy")
        out.append(dict(gene=g, tissue=t, outcome=oc, n=len(rr), method=a["method"],
                        b_sx=a["b"], se_sx=a["se"], p_sx=a["p"],
                        b_sy=b["b"], se_sy=b["se"], p_sy=b["p"], Qp_sy=b["Qp"],
                        sign=b["sign"], Fmin=b["Fmin"], ivs=b["ivs"]))

d = pd.DataFrame(out)
d.to_csv(os.path.join(W, "mr_egtl_reweighted.csv"), index=False)

print("=== pairs whose p<0.05 under the OLD weight ===")
sig = d[d.p_sx < 0.05].copy()
sig["p_ratio"] = sig.p_sy / sig.p_sx
sig["se_ratio"] = sig.se_sy / sig.se_sx
print(sig[["gene", "tissue", "outcome", "n", "b_sx", "p_sx", "b_sy", "p_sy",
           "se_ratio", "p_ratio"]].to_string(index=False))
print()
print("=== how many survive p<0.05 after correction ===")
print("  old weight: %d" % int((d.p_sx < 0.05).sum()))
print("  new weight: %d" % int((d.p_sy < 0.05).sum()))
for thr in (0.01, 0.001, 1e-5, 1e-8):
    print("  p<%g : old %d -> new %d" % (thr, int((d.p_sx < thr).sum()), int((d.p_sy < thr).sum())))
print()
print("=== the DSP and MUC5B rows (headline claims) ===")
key = d[d.gene.isin(["DSP", "MUC5B"])]
print(key[["gene", "tissue", "outcome", "n", "b_sx", "se_sx", "p_sx",
           "b_sy", "se_sy", "p_sy"]].to_string(index=False))
