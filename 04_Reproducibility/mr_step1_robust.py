"""Robustness for step 1: weighted median, MR-Egger intercept, leave-one-out, Cochran Q,
plus all-allele-orientation sensitivity. Reuses inflam_scan/*__ra.tsv and RA instruments.
"""
import os, sys, json, math, glob
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

W   = r"G:\Gutai 3\coloc_work"
SCN = os.path.join(W, "inflam_scan")
meta = json.load(open(os.path.join(W, "inflam91_meta.json"), encoding="utf-8"))

ra = pd.read_csv(os.path.join(W, "mrtools", "RHEUMA_gws.tsv"), sep="\t")
tools = [l.strip() for l in open(os.path.join(W, "mrtools", "pr_RHEUMA.prune.in")) if l.strip()]
exp = ra[ra.snp.isin(tools)].copy()
exp["ea"] = exp.alt.str.upper(); exp["oa"] = exp.ref.str.upper()
exp["bx"] = exp.beta; exp["sx"] = exp.se; exp["afx"] = exp.af
exp["F"] = (exp.bx / exp.sx) ** 2
AMB = {frozenset("AT"), frozenset("CG")}

def harm(ea, oa, ea2, oa2, b):
    if frozenset([ea2, oa2]) in AMB and frozenset([ea, oa]) in AMB: return None
    if ea == ea2 and oa == oa2: return b
    if ea == oa2 and oa == ea2: return -b
    return None

def build(raf):
    out = pd.read_csv(raf, sep="\t")
    if not len(out): return []
    out["ea"] = out.ea.astype(str).str.upper(); out["oa"] = out.oa.astype(str).str.upper()
    rows = []
    for r in exp.itertuples():
        o = out[out.rsid == r.snp]
        if not len(o): continue
        o = o.iloc[0]; b = harm(r.ea, r.oa, o.ea, o.oa, float(o.beta))
        if b is None: continue
        af_o = float(o.eaf)
        aligned = (1 - af_o) if b == -float(o.beta) else af_o
        if abs(r.afx - aligned) > 0.30: continue
        rows.append(dict(rsid=r.snp, bx=float(r.bx), sx=float(r.sx), by=float(b), sy=float(o.se), F=float(r.F)))
    return rows

def ivw(rows):
    bx = np.array([r["bx"] for r in rows]); by = np.array([r["by"] for r in rows])
    w = 1.0 / np.array([r["sy"] for r in rows]) ** 2
    b = (w * bx * by).sum() / (w * bx ** 2).sum(); se = 1 / math.sqrt((w * bx ** 2).sum())
    Q = float((w * (by - b * bx) ** 2).sum()); df = len(rows) - 1
    return b, se, Q, (float(chi2.sf(Q, df)) if df > 0 else float("nan"))

def wmedian(rows):
    r = np.array([x["by"] / x["bx"] for x in rows])
    w = np.array([1.0 / ((x["sy"] / x["bx"]) ** 2 + (x["by"] * x["sx"] / x["bx"] ** 2) ** 2) for x in rows])
    o = np.argsort(r); r = r[o]; w = w[o]; c = np.cumsum(w) / w.sum()
    i = int(np.searchsorted(c, 0.5)); return float(r[min(i, len(r) - 1)])

def loo(rows):
    zs = []
    for k in range(len(rows)):
        sub = rows[:k] + rows[k + 1:]
        if len(sub) == 1:
            x = sub[0]; b = x["by"] / x["bx"]
            se = math.sqrt(x["sy"] ** 2 / x["bx"] ** 2 + (x["by"] ** 2 * x["sx"] ** 2) / x["bx"] ** 4)
        elif len(sub) >= 2:
            b, se, _, _ = ivw(sub)
        else:
            continue
        zs.append(b / se)
    return (min(zs), max(zs), int(sum(1 for z in zs if z < 0))) if zs else (float("nan"),) * 2 + (0,)

def egger(rows):
    if len(rows) < 3: return None, None
    bx = np.array([r["bx"] for r in rows]); by = np.array([r["by"] for r in rows])
    sx = np.array([r["sx"] for r in rows]); sy = np.array([r["sy"] for r in rows])
    X = np.column_stack([np.ones(len(rows)), bx])
    W = np.diag(1.0 / sx ** 2)
    XtWX = X.T @ W @ X
    try: coef = np.linalg.solve(XtWX, X.T @ W @ by)
    except Exception: return None, None
    resid = by - X @ coef; df = len(rows) - 2
    if df <= 0: return float(coef[0]), None
    s2 = float(((1.0 / sx ** 2) * resid ** 2).sum() / df)
    cov = s2 * np.linalg.inv(XtWX)
    return float(coef[0]), float(2 * norm.sf(abs(coef[0] / math.sqrt(cov[0, 0]))))

res = []
for raf in sorted(glob.glob(os.path.join(SCN, "*__ra.tsv"))):
    acc = os.path.basename(raf).replace("__ra.tsv", "")
    rows = build(raf)
    if len(rows) < 3: continue
    b, se, Q, Qp = ivw(rows)
    ei, eip = egger(rows)
    lo = loo(rows)
    r = dict(acc=acc, trait=meta.get(acc, {}).get("trait", "NA"), n=len(rows),
             b=b, se=se, p=float(2 * norm.sf(abs(b / se))),
             Q=Q, Qp=Qp, wmedian=wmedian(rows),
             egger_int=ei, egger_int_p=eip,
             loo_lo=lo[0], loo_hi=lo[1], loo_flip=lo[2],
             sign=int((np.sign([x["bx"] for x in rows]) == np.sign([x["by"] for x in rows])).sum()),
             Fmin=float(min(x["F"] for x in rows)))
    res.append(r)

df = pd.DataFrame(res).sort_values("p")
df.to_csv(os.path.join(W, "mr_step1_robust.csv"), index=False)
pd.set_option("display.width", 260)
print(f"robustness rows: {len(df)}")
print(df[["acc", "trait", "n", "b", "se", "p", "Qp", "wmedian", "egger_int", "egger_int_p", "loo_lo", "loo_hi", "loo_flip", "sign"]].head(20).to_string(index=False))
print("\nsaved mr_step1_robust.csv")
