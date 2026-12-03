"""Mediation MR with UKB-PPP cis-pQTL instruments for step 2 (replacing the SCALLOP panel).

Step 1 remains RA (FinnGen R13, 18 MHC-excluded IVs) -> circulating protein level.
Step 2 becomes protein (UKB-PPP true cis-pQTL, n~33.8k, F up to 5,621) -> ILD / PF / RA.

Rationale: the SCALLOP step-2 arms carried only 2-4 IVs each and were often trans-acting,
producing weak-instrument bias and the contradictory CXCL9/11 directions.
"""
import os, sys, json, math, subprocess, glob
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

W     = r"G:\Gutai 3\coloc_work"
ID    = os.path.join(W, "ukbppp_cis_ivs")
PLINK = r"H:\bioinformatics\ldref_1000g\plink.exe"
BIG   = os.path.join(W, "inflam_ivsets", "_panel_big")
lk    = pd.read_csv(os.path.join(W, "ukbppp_outcome_lookup.tsv"), sep="\t", dtype={"rsid": str})
lk["rsid"] = lk.rsid.astype(str)
lk["ea"] = lk.ea.astype(str).str.upper(); lk["oa"] = lk.oa.astype(str).str.upper()
ra_tools = [l.strip() for l in open(os.path.join(W, "mrtools", "pr_RHEUMA.prune.in")) if l.strip()]
s1 = pd.read_csv(os.path.join(W, "mr_step1_robust.csv"), dtype={"acc": str})

# step 1 map: protein name -> (acc, b, se, p)
PROT2ACC = {"CXCL9": "GCST90274784", "CXCL10": "GCST90274780", "CXCL11": "GCST90274781",
            "CXCL1": "GCST90274779", "CXCL5": "GCST90274782"}
TOTAL = dict(FG_ILD=0.5123, UKB_ILD=0.4792, UKB_PF=0.4792)
AMB = {frozenset("AT"), frozenset("CG")}
LD_TOL = 0.01

def harm(ea, oa, ea2, oa2, b):
    if frozenset([ea2, oa2]) in AMB and frozenset([ea, oa]) in AMB: return None
    if ea == ea2 and oa == oa2: return b
    if ea == oa2 and oa == ea2: return -b
    return None

def ivw(r):
    bx = np.array([x["bx"] for x in r]); by = np.array([x["by"] for x in r])
    w = 1.0 / np.array([x["sy"] for x in r]) ** 2
    b = (w * bx * by).sum() / (w * bx ** 2).sum(); se = 1 / math.sqrt((w * bx ** 2).sum())
    Q = float((w * (by - b * bx) ** 2).sum()); df = len(r) - 1
    return b, se, Q, (float(chi2.sf(Q, df)) if df > 0 else float("nan"))

def wmed(r):
    x = np.array([y["by"] / y["bx"] for y in r])
    w = np.array([1.0 / ((y["sy"] / y["bx"]) ** 2 + (y["by"] * y["sx"] / y["bx"] ** 2) ** 2) for y in r])
    o = np.argsort(x); x = x[o]; w = w[o]; c = np.cumsum(w) / w.sum()
    i = int(np.searchsorted(c, 0.5)); return float(x[min(i, len(x) - 1)])

def egger(r):
    if len(r) < 3: return None, None
    bx = np.array([y["bx"] for y in r]); by = np.array([y["by"] for y in r])
    sx = np.array([y["sx"] for y in r])
    X = np.column_stack([np.ones(len(r)), bx]); Wm = np.diag(1.0 / sx ** 2)
    try: coef = np.linalg.solve(X.T @ Wm @ X, X.T @ Wm @ by)
    except Exception: return None, None
    resid = by - X @ coef; df = len(r) - 2
    if df <= 0: return float(coef[0]), None
    s2 = float(((1.0 / sx ** 2) * resid ** 2).sum() / df)
    cov = s2 * np.linalg.inv(X.T @ Wm @ X)
    return float(coef[0]), float(2 * norm.sf(abs(coef[0] / math.sqrt(cov[0, 0]))))

# ---- cross-arm LD filtering for each protein's cis IV set ----
clean = {}
for prf in sorted(glob.glob(os.path.join(ID, "*.pruned"))):
    prot = os.path.basename(prf).replace(".pruned", "")
    ivs = json.load(open(prf))
    if not ivs: clean[prot] = []; continue
    allids = os.path.join(ID, prot + "_withra.ids")
    open(allids, "w").write("\n".join(sorted(set(ivs) | set(ra_tools))) + "\n")
    pre = os.path.join(ID, "ra_" + prot)
    subprocess.run([PLINK, "--bfile", BIG, "--extract", allids, "--make-bed", "--out", pre],
                   capture_output=True, text=True)
    subprocess.run([PLINK, "--bfile", pre, "--r2", "square", "--out", pre], capture_output=True, text=True)
    keep, mx, dropped = [], 0.0, 0
    ldf = pre + ".ld"
    if os.path.exists(ldf) and os.path.exists(pre + ".bim"):
        R2 = np.loadtxt(ldf)
        bim = pd.read_csv(pre + ".bim", sep="\t", header=None, usecols=[1], names=["id"])
        bim["id"] = bim.id.astype(str)
        if R2.ndim == 2:
            idx = {v: i for i, v in enumerate(bim.id)}
            jj = [idx[x] for x in ra_tools if x in idx]
            for s in ivs:
                if s not in idx or not jj: keep.append(s); continue
                m = float(np.max(np.abs(R2[idx[s], jj])))
                mx = max(mx, m)
                if m >= LD_TOL: dropped += 1
                else: keep.append(s)
        else: keep = ivs[:]
    else:
        keep = ivs[:]
    clean[prot] = keep
    print(f"  {prot}: ivs={len(ivs)} kept={len(keep)} dropped={dropped} max_r2={mx:.4f}")

# ---- step 2 ----
rows = []
for prot, acc in PROT2ACC.items():
    a1 = s1[s1.acc == acc]
    if not len(a1): continue
    a1 = a1.iloc[0]
    ivs = clean.get(prot, [])
    if not ivs: continue
    ex = pd.read_csv(os.path.join(ID, prot + ".tsv"), sep="\t")
    ex["rsid"] = ex.rsid.astype(str)
    ex = ex[ex.rsid.isin(ivs)].copy()
    ex = ex.sort_values("pval")
    for oc in ["FG_ILD", "UKB_ILD", "UKB_PF", "FG_RA"]:
        oo = lk[lk.outcome == oc]
        r = []
        for x in ex.itertuples():
            m = oo[oo.rsid == x.rsid]
            if not len(m): continue
            m = m.iloc[0]
            f = getattr(x, "F")
            if f < 10: continue
            b = harm(x.ea, x.oa, m.ea, m.oa, float(m.beta))
            if b is None: continue
            af_o = float(m.af); aligned = (1 - af_o) if b == -float(m.beta) else af_o
            if abs(float(x.A1FREQ) - aligned) > 0.30: continue
            r.append(dict(rsid=x.rsid, bx=float(x.BETA), sx=float(x.SE),
                          by=float(b), sy=float(m.se), F=float(f)))
        if not r: continue
        if len(r) >= 2:
            b2, se2, Q, Qp = ivw(r); wm = wmed(r); ei, eip = egger(r)
            mth = "IVW" if len(r) >= 3 else "IVW2"
        else:
            x = r[0]; b2 = x["by"] / x["bx"]
            se2 = math.sqrt(x["sy"] ** 2 / x["bx"] ** 2 + (x["by"] ** 2 * x["sx"] ** 2) / x["bx"] ** 4)
            Q = Qp = float("nan"); wm = b2; ei, eip = (None, None); mth = "Wald"
        b1, se1 = float(a1.b), float(a1.se)
        ind = b1 * b2
        se_ind = math.sqrt(b2 ** 2 * se1 ** 2 + b1 ** 2 * se2 ** 2)
        rng = np.random.default_rng(20261108)
        prod = rng.normal(b1, se1, 20000) * rng.normal(b2, se2, 20000)
        lo, hi = np.percentile(prod, [2.5, 97.5])
        rows.append(dict(protein=prot, acc=acc, trait=a1.trait, outcome=oc,
                         n1=int(a1.n), b1=b1, se1=se1, p1=float(a1.p),
                         n2=len(r), method=mth, b2=b2, se2=se2,
                         p2=float(2 * norm.sf(abs(b2 / se2))), Qp=Qp,
                         wm=wm, egger_int=ei, egger_int_p=eip,
                         sign=int((np.sign([x["bx"] for x in r]) == np.sign([x["by"] for x in r])).sum()),
                         Fmin=float(min(x["F"] for x in r)),
                         ind=ind, se_ind=se_ind, p_ind=float(2 * norm.sf(abs(ind / se_ind))),
                         ind_lo=float(lo), ind_hi=float(hi),
                         prop_med=ind / TOTAL.get(oc, 1.0),
                         same_dir=bool(np.sign(b1) == np.sign(b2)),
                         ivs2=";".join(x["rsid"] for x in r)))

df = pd.DataFrame(rows).sort_values("p_ind")
df.to_csv(os.path.join(W, "mr_mediation_ukbppp.csv"), index=False)
pd.set_option("display.width", 320)
print(f"\nrows: {len(df)}")
print(df[["protein", "outcome", "n1", "b1", "p1", "n2", "b2", "p2", "Qp", "wm", "egger_int_p", "sign", "Fmin", "ind", "p_ind", "prop_med", "same_dir"]].to_string(index=False))
print("\nsaved mr_mediation_ukbppp.csv")
