"""Step 2 of the mediation MR: inflammatory factor (its own pruned GWS IVs) -> ILD / PF / RA.

Two instrument strategies per factor:
  ALL   : every independent (r2<0.001) GWS IV in the 1000G panel  -> IVW (+ weighted median, Egger)
  LEAD  : single strongest IV only                                -> Wald ratio (most likely cis)

Outcomes: FG_ILD, FG_RA (FinnGen R13, GRCh38), UKB_ILD, UKB_PF (Sakaue 2021, GRCh38 harmonised).
"""
import os, sys, json, math, glob
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

W   = r"G:\Gutai 3\coloc_work"
SCN = os.path.join(W, "inflam_scan")
IVD = os.path.join(W, "inflam_ivsets")
meta = json.load(open(os.path.join(W, "inflam91_meta.json"), encoding="utf-8"))
lk  = pd.read_csv(os.path.join(W, "inflam_outcome_lookup.tsv"), sep="\t", dtype={"rsid": str})
lk["rsid"] = lk.rsid.astype(str)
lk["ea"] = lk.ea.astype(str).str.upper(); lk["oa"] = lk.oa.astype(str).str.upper()

AMB = {frozenset("AT"), frozenset("CG")}

def harm(ea, oa, ea2, oa2, b):
    if frozenset([ea2, oa2]) in AMB and frozenset([ea, oa]) in AMB: return None
    if ea == ea2 and oa == oa2: return b
    if ea == oa2 and oa == ea2: return -b
    return None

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

def egger(rows):
    if len(rows) < 3: return None, None
    bx = np.array([r["bx"] for r in rows]); by = np.array([r["by"] for r in rows])
    sx = np.array([r["sx"] for r in rows])
    X = np.column_stack([np.ones(len(rows)), bx]); Wm = np.diag(1.0 / sx ** 2)
    try: coef = np.linalg.solve(X.T @ Wm @ X, X.T @ Wm @ by)
    except Exception: return None, None
    resid = by - X @ coef; df = len(rows) - 2
    if df <= 0: return float(coef[0]), None
    s2 = float(((1.0 / sx ** 2) * resid ** 2).sum() / df)
    cov = s2 * np.linalg.inv(X.T @ Wm @ X)
    return float(coef[0]), float(2 * norm.sf(abs(coef[0] / math.sqrt(cov[0, 0]))))

res = []
for gws in sorted(glob.glob(os.path.join(SCN, "*__gws.tsv"))):
    acc = os.path.basename(gws).replace("__gws.tsv", "")
    prf = os.path.join(IVD, acc + ".pruned")
    if not os.path.exists(prf): continue
    sel = json.load(open(prf))
    if not sel: continue
    ex = pd.read_csv(gws, sep="\t", dtype={"rsid": str})
    ex["ea"] = ex.ea.astype(str).str.upper(); ex["oa"] = ex.oa.astype(str).str.upper()
    ex = ex[ex.rsid.isin(sel)]
    ex["F"] = (ex.beta / ex.se) ** 2
    ex = ex[ex.F >= 10]
    if not len(ex): continue
    ex = ex.sort_values("p")
    for oc in ["FG_ILD", "FG_RA", "UKB_ILD", "UKB_PF"]:
        oo = lk[lk.outcome == oc]
        rows = []
        for r in ex.itertuples():
            m = oo[oo.rsid == r.rsid]
            if not len(m): continue
            m = m.iloc[0]
            b = harm(r.ea, r.oa, m.ea, m.oa, float(m.beta))
            if b is None: continue
            af_o = float(m.af)
            aligned = (1 - af_o) if b == -float(m.beta) else af_o
            if abs(float(r.eaf) - aligned) > 0.30: continue
            rows.append(dict(rsid=r.rsid, bx=float(r.beta), sx=float(r.se),
                             by=float(b), sy=float(m.se), F=float(r.F), p_e=float(r.p)))
        if not rows: continue
        # ALL
        if len(rows) >= 3:
            b, se, Q, Qp = ivw(rows); mth = "IVW"; wm = wmedian(rows); ei, eip = egger(rows)
        elif len(rows) == 2:
            b, se, Q, Qp = ivw(rows); mth = "IVW2"; wm = wmedian(rows); ei, eip = (None, None)
        else:
            wm = None; ei, eip = (None, None)
            x = rows[0]; b = x["by"] / x["bx"]
            se = math.sqrt(x["sy"] ** 2 / x["bx"] ** 2 + (x["by"] ** 2 * x["sx"] ** 2) / x["bx"] ** 4)
            Q = Qp = float("nan"); mth = "Wald"
        res.append(dict(acc=acc, trait=meta.get(acc, {}).get("trait", "NA"), outcome=oc,
                        strategy="ALL", n=len(rows), method=mth, b=float(b), se=float(se),
                        z=float(b / se), p=float(2 * norm.sf(abs(b / se))),
                        Q=Q, Qp=Qp, wmedian=wm, egger_int=ei, egger_int_p=eip,
                        sign=int((np.sign([x["bx"] for x in rows]) == np.sign([x["by"] for x in rows])).sum()),
                        Fmin=float(min(x["F"] for x in rows)),
                        ivs=";".join(x["rsid"] for x in rows)))
        # LEAD only
        x = rows[0]
        bl = x["by"] / x["bx"]
        sel_ = math.sqrt(x["sy"] ** 2 / x["bx"] ** 2 + (x["by"] ** 2 * x["sx"] ** 2) / x["bx"] ** 4)
        res.append(dict(acc=acc, trait=meta.get(acc, {}).get("trait", "NA"), outcome=oc,
                        strategy="LEAD", n=1, method="Wald", b=float(bl), se=float(sel_),
                        z=float(bl / sel_), p=float(2 * norm.sf(abs(bl / sel_))),
                        Q=float("nan"), Qp=float("nan"), wmedian=float(bl),
                        egger_int=None, egger_int_p=None, sign=1,
                        Fmin=x["F"], ivs=x["rsid"]))

df = pd.DataFrame(res)
df.to_csv(os.path.join(W, "mr_step2_inflam.csv"), index=False)
pd.set_option("display.width", 240)
print(f"step-2 result rows: {len(df)}  factors: {df.acc.nunique()}")
sig = df[(df.p < 0.05) & (df.outcome.isin(["FG_ILD", "UKB_ILD"]))]
print("\n--- factor -> ILD nominal p<0.05 ---")
print(sig.sort_values("p")[["acc", "trait", "outcome", "strategy", "n", "b", "se", "p", "Qp", "sign"]].head(30).to_string(index=False))
print("\nsaved mr_step2_inflam.csv")
