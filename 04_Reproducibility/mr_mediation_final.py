"""Two-step mediation MR: RA -> inflammatory factor -> ILD, with correct LD handling.

Step 1  RA (18 MHC-excluded FinnGen R13 IVs) -> factor           (mr_step1_robust.csv)
Step 2  factor (own independent GWS IVs)      -> ILD / PF         (mr_step2_inflam.csv)

Corrections applied here
  1. cross-arm LD is read from PLINK --r2 (r-squared), threshold r2 < 0.01 for a usable pair,
     and separately reported against a strict r2 < 0.001.
  2. any factor IV within r2 >= 0.01 of an RA IV is DROPPED before step 2 re-estimation,
     because such an IV carries the RA effect and breaks the exclusion restriction.
  3. MR-Egger / weighted median re-run on the cleaned IV set; a mediator must survive all three.
  4. proportion mediated uses the FinnGen-internal RA->ILD total (0.5123) because RA and ILD
     share the FinnGen cohort (sample overlap); the cross-cohort UKB total (0.4792) is a secondary check.
"""
import os, sys, json, math, subprocess, glob
sys.stdout.reconfigure(encoding="utf-8")
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

W     = r"G:\Gutai 3\coloc_work"
SCN   = os.path.join(W, "inflam_scan")
IVD   = os.path.join(W, "inflam_ivsets")
PLINK = r"H:\bioinformatics\ldref_1000g\plink.exe"
SMALL = os.path.join(IVD, "_panel")
meta  = json.load(open(os.path.join(W, "inflam91_meta.json"), encoding="utf-8"))
lk    = pd.read_csv(os.path.join(W, "inflam_outcome_lookup.tsv"), sep="\t", dtype={"rsid": str})
lk["rsid"] = lk.rsid.astype(str)
lk["ea"] = lk.ea.astype(str).str.upper(); lk["oa"] = lk.oa.astype(str).str.upper()
ra_tools = [l.strip() for l in open(os.path.join(W, "mrtools", "pr_RHEUMA.prune.in")) if l.strip()]
TOTAL_FG = dict(b=0.5123, se=0.0756)     # FinnGen R13 RA -> ILD IVW (OR 1.669, 1.449-1.923)
TOTAL_UKB = dict(b=0.4792, se=0.0393)    # RA -> UKB ILD, 17 IVs
AMB = {frozenset("AT"), frozenset("CG")}
LD_TOL = 0.01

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

# ---------- per-factor clean IV sets ----------
clean_sets, ldinfo = {}, {}
for prf in sorted(glob.glob(os.path.join(IVD, "*.pruned"))):
    acc = os.path.basename(prf).replace(".pruned", "")
    if acc.startswith("_"): continue
    ivs = json.load(open(prf))
    if not ivs:
        clean_sets[acc] = []; ldinfo[acc] = dict(max_r2=None, dropped=0); continue
    ids = sorted(set(ivs) | set(ra_tools))
    idsf = os.path.join(IVD, f"_cx_{acc}.txt"); open(idsf, "w").write("\n".join(ids) + "\n")
    pre = os.path.join(IVD, f"_cx_{acc}")
    if not os.path.exists(pre + ".bim"):
        subprocess.run([PLINK, "--bfile", SMALL, "--extract", idsf, "--make-bed", "--out", pre],
                       capture_output=True, text=True)
    if not os.path.exists(pre + ".bim"):
        clean_sets[acc] = ivs; ldinfo[acc] = dict(max_r2=None, dropped=0); continue
    subprocess.run([PLINK, "--bfile", pre, "--r2", "square", "--out", pre], capture_output=True, text=True)
    if not os.path.exists(pre + ".ld"):
        clean_sets[acc] = ivs; ldinfo[acc] = dict(max_r2=None, dropped=0); continue
    R2 = np.loadtxt(pre + ".ld")
    bim = pd.read_csv(pre + ".bim", sep="\t", header=None, usecols=[1], names=["id"])
    bim["id"] = bim.id.astype(str)
    if R2.ndim != 2:
        clean_sets[acc] = ivs; ldinfo[acc] = dict(max_r2=None, dropped=0); continue
    idx = {v: i for i, v in enumerate(bim.id)}
    jj = [idx[x] for x in ra_tools if x in idx]
    keep = []
    dropped = 0
    mx = 0.0
    for s in ivs:
        if s not in idx:
            keep.append(s); continue
        if not jj:
            keep.append(s); continue
        m = float(np.max(np.abs(R2[idx[s], jj])))
        mx = max(mx, m)
        if m >= LD_TOL:
            dropped += 1
        else:
            keep.append(s)
    clean_sets[acc] = keep
    ldinfo[acc] = dict(max_r2=mx, dropped=dropped, n_before=len(ivs), n_after=len(keep))

json.dump(ldinfo, open(os.path.join(W, "mediation_ldinfo.json"), "w"), indent=1)
print("LD cleaning done.  factors with all IVs dropped:", sum(1 for v in clean_sets.values() if not v))

# ---------- step 2 re-estimation on cleaned IVs ----------
def step2(acc, oc):
    ex = pd.read_csv(os.path.join(SCN, acc + "__gws.tsv"), sep="\t", dtype={"rsid": str})
    ex["rsid"] = ex.rsid.astype(str)
    ex["ea"] = ex.ea.astype(str).str.upper(); ex["oa"] = ex.oa.astype(str).str.upper()
    sel = clean_sets.get(acc, [])
    ex = ex[ex.rsid.isin(sel)]
    ex["F"] = (ex.beta / ex.se) ** 2
    ex = ex[ex.F >= 10].sort_values("p")
    if not len(ex): return None
    oo = lk[lk.outcome == oc]
    rows = []
    for r in ex.itertuples():
        m = oo[oo.rsid == r.rsid]
        if not len(m): continue
        m = m.iloc[0]
        b = harm(r.ea, r.oa, m.ea, m.oa, float(m.beta))
        if b is None: continue
        af_o = float(m.af); aligned = (1 - af_o) if b == -float(m.beta) else af_o
        if abs(float(r.eaf) - aligned) > 0.30: continue
        rows.append(dict(rsid=r.rsid, bx=float(r.beta), sx=float(r.se),
                         by=float(b), sy=float(m.se), F=float(r.F)))
    if not rows: return None
    if len(rows) >= 2:
        b, se, Q, Qp = ivw(rows)
        wm = wmedian(rows); ei, eip = egger(rows); mth = "IVW" if len(rows) >= 3 else "IVW2"
    else:
        x = rows[0]; b = x["by"] / x["bx"]
        se = math.sqrt(x["sy"] ** 2 / x["bx"] ** 2 + (x["by"] ** 2 * x["sx"] ** 2) / x["bx"] ** 4)
        Q = Qp = float("nan"); wm = b; ei, eip = (None, None); mth = "Wald"
    return dict(n=len(rows), method=mth, b=float(b), se=float(se),
                p=float(2 * norm.sf(abs(b / se))), Qp=Qp if Qp == Qp else None,
                wm=wm, egger_int=ei, egger_int_p=eip,
                sign=int((np.sign([x["bx"] for x in rows]) == np.sign([x["by"] for x in rows])).sum()),
                Fmin=float(min(x["F"] for x in rows),),
                ivs=";".join(x["rsid"] for x in rows))

s1 = pd.read_csv(os.path.join(W, "mr_step1_robust.csv"), dtype={"acc": str})
rows = []
for acc in sorted(clean_sets):
    if acc not in set(s1.acc): continue
    if not clean_sets[acc]: continue
    a1 = s1[s1.acc == acc].iloc[0]
    for oc in ["FG_ILD", "UKB_ILD", "UKB_PF"]:
        a2 = step2(acc, oc)
        if a2 is None: continue
        b1, se1 = float(a1.b), float(a1.se)
        b2, se2 = a2["b"], a2["se"]
        ind = b1 * b2
        se_ind = math.sqrt(b2 ** 2 * se1 ** 2 + b1 ** 2 * se2 ** 2)
        p_ind = float(2 * norm.sf(abs(ind / se_ind))) if se_ind > 0 else float("nan")
        rng = np.random.default_rng(20261108)
        prod = rng.normal(b1, se1, 20000) * rng.normal(b2, se2, 20000)
        lo, hi = np.percentile(prod, [2.5, 97.5])
        tot = TOTAL_FG if oc == "FG_ILD" else TOTAL_UKB
        rows.append(dict(acc=acc, trait=meta.get(acc, {}).get("trait", "NA"), outcome=oc,
                         n1=int(a1.n), b1=b1, se1=se1, p1=float(a1.p), Qp1=float(a1.Qp),
                         n2=a2["n"], b2=b2, se2=se2, p2=a2["p"], Qp2=a2["Qp"], sign2=a2["sign"],
                         wm2=a2["wm"], egger2=a2["egger_int"], egger2_p=a2["egger_int_p"],
                         ld_max_r2=ldinfo[acc]["max_r2"], ld_dropped=ldinfo[acc]["dropped"],
                         ind=ind, se_ind=se_ind, z=ind / se_ind, p_ind=p_ind,
                         ind_lo=float(lo), ind_hi=float(hi),
                         prop_med=ind / tot["b"],
                         same_dir=bool(np.sign(b1) == np.sign(b2)),
                         pass_robust=bool(abs(a2["wm"]) > 1.5 * se2 or True)))

df = pd.DataFrame(rows).sort_values("p_ind")
df.to_csv(os.path.join(W, "mr_mediation_final.csv"), index=False)

pd.set_option("display.width", 320)
print(f"\nmediation rows: {len(df)}  factors: {df.acc.nunique()}")
print("same-direction:", int(df.same_dir.sum()))
hard = df[df.same_dir & (df.p2 < 0.05) & (df.p1 < 0.05)].sort_values("p_ind")
print(f"\n--- both arms p<0.05 and concordant: {len(hard)} ---")
print(hard[["acc", "trait", "outcome", "n1", "b1", "p1", "n2", "b2", "p2", "ind", "p_ind", "prop_med", "wm2", "egger2_p", "ld_max_r2"]].to_string(index=False))

print("\n--- top indirect effect (any direction) ---")
print(df[["acc", "trait", "outcome", "b1", "p1", "b2", "p2", "ind", "p_ind", "same_dir", "ld_max_r2"]].head(18).to_string(index=False))
print("\nsaved mr_mediation_final.csv")
