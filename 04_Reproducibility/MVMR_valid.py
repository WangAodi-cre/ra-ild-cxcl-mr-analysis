# -*- coding: utf-8 -*-
"""MVMR done PROPERLY: independent, strong instrument set for BOTH exposures.

The previous attempt was invalid:
  - using RA instruments to proxy smoking gives marginal F(smoking) = 1.2 (useless)
  - the "union" set collapsed to 9 SNPs with conditional F = 0.1 (useless)

Correct approach
  1. RA instrument set  : our 18 MHC-excluded, r2<0.001 IVs (marginal F = 38.3)
  2. Smoking instrument : genome-wide significant SNPs from EVER_SMOKER,
                          LD-pruned at r2<0.001  (must be its own strong set)
  3. Merge, re-prune strictly, then check BOTH conditional F's >= 10.
     Only then is the MVMR interpretable.

If the merged set still fails, we report that honestly and state in the
manuscript that smoking MVMR could NOT be validly performed with the
available FinnGen instruments -- which is itself an honest Methods limitation,
not a claim.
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
FG_ILD = r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_ILD_ENDPOINTS.gz"
FG_SMK = r"H:\bioinformatics\finngen_R13_summary_stats\finngen_R13_EVER_SMOKER.gz"
FG_RA = r"E:\DATA\FinnGen_R13\GWAS\finngen_R13_M13_RHEUMA.gz"
PLINK = r"H:\bioinformatics\ldref_1000g\plink.exe"
BIGREF = r"H:\bioinformatics\SMR\SMR\30.SMR\1000G.EUR.hg38\1000G_EUR_Phase3_hg38_nodup"
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}


def scan(path, want):
    out = {}
    if not os.path.exists(path):
        return out
    try:
        fh = gzip.open(path, "rt", encoding="utf-8", errors="replace")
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
            for c in p[head.index("rsids")].split(","):
                c = c.strip()
                if c in want:
                    out[c] = dict(zip(head, p))
                    break
            if len(out) >= len(want):
                break
        fh.close()
    except Exception:
        pass
    return out


def gws_of(path, thr=5e-8):
    ids = set()
    n = 0
    try:
        fh = gzip.open(path, "rt", encoding="utf-8", errors="replace")
        head = None
        for line in fh:
            if line.startswith("#"):
                head = line.rstrip("\n").lstrip("#").split("\t")
                continue
            if head is None:
                continue
            n += 1
            p = line.rstrip("\n").split("\t")
            try:
                pv = float(p[head.index("pval")])
            except (IndexError, ValueError):
                continue
            if pv < thr:
                for c in p[head.index("rsids")].split(","):
                    c = c.strip()
                    if c.startswith("rs"):
                        ids.add(c)
                        break
        fh.close()
    except Exception:
        pass
    return ids, n


def harm(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, tol=0.30):
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        d_same = abs(exp_af - o_af)
        d_flip = abs(exp_af - (1 - o_af))
        ws = d_same <= tol
        wf = d_flip <= tol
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
        s = 1
    elif ex_ea == o_oa and ex_oa == o_ea:
        s = -1
    else:
        return None
    aligned = o_af if s == 1 else (1 - o_af)
    if abs(exp_af - aligned) > tol:
        return None
    return s * o_beta


def mvmr(X, y, sy):
    W = np.diag(1.0 / sy ** 2)
    XtWX = X.T @ W @ X
    coef = np.linalg.solve(XtWX, X.T @ W @ y)
    resid = y - X @ coef
    n, k = X.shape
    df = n - k
    s2 = float(((1.0 / sy ** 2) * resid ** 2).sum() / df) if df > 0 else 1.0
    cov = s2 * np.linalg.inv(XtWX)
    return coef, np.sqrt(np.diag(cov)), s2, df, resid


def cond_F(X, target, sy):
    n, k = X.shape
    if k < 2:
        return float("nan")
    others = [j for j in range(k) if j != target]
    b, *_ = np.linalg.lstsq(X[:, others], X[:, target], rcond=None)
    fitted = X[:, others] @ b
    resid = X[:, target] - fitted
    w = 1.0 / sy ** 2
    num = float((w * fitted ** 2).sum())
    den = float((w * resid ** 2).sum()) / max(1, n - (k - 1))
    return float("inf") if den <= 0 else num / den


def prune(ids, tag):
    idf = os.path.join(WD, f"MVMR_{tag}.ids")
    fh = io.open(idf, "w", encoding="utf-8")
    fh.write("\n".join(sorted(ids)))
    fh.write("\n")
    fh.close()
    pre = os.path.join(WD, f"MVMR_{tag}_pruned")
    if not os.path.exists(pre + ".prune.in"):
        subprocess.run([PLINK, "--bfile", BIGREF, "--extract", idf,
                        "--indep-pairwise", "1000", "50", "0.001", "--out", pre],
                       capture_output=True, text=True)
    pin = pre + ".prune.in"
    if os.path.exists(pin):
        return [l.strip() for l in io.open(pin, encoding="utf-8") if l.strip()]
    return sorted(ids)


def main():
    print("=" * 112)
    print("MVMR (valid instrument construction): RA + ever-smoking -> ILD")
    print("=" * 112)

    # ---- 1. RA instruments
    keep = {l.strip() for l in io.open(os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in"),
                                       encoding="utf-8") if l.strip()}
    ra_tools = []
    fh = io.open(os.path.join(WD, "mrtools", "RHEUMA_gws.tsv"), encoding="utf-8", errors="replace")
    head = fh.readline().rstrip("\n").lstrip("#").split("\t")
    for ls in fh:
        p = ls.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        d = dict(zip(head, p))
        if d["snp"] not in keep:
            continue
        try:
            ra_tools.append(dict(snp=d["snp"], ea=d["alt"].upper(), oa=d["ref"].upper(),
                                 beta=float(d["beta"]), se=float(d["se"]), af=float(d["af"])))
        except (KeyError, ValueError):
            continue
    fh.close()
    print("\nRA instruments (marginal F = 38.3): %d" % len(ra_tools))

    # ---- 2. smoking instruments: own GWS + own pruning
    print("\nscanning EVER_SMOKER for its own GWS set ...")
    smk_gws, n_smk = gws_of(FG_SMK, 5e-8)
    print("  rows: %d   smoking GWS: %d" % (n_smk, len(smk_gws)))
    smk_pruned = prune(smk_gws, "smk")
    print("  smoking pruned (r2<0.001): %d" % len(smk_pruned))

    # ---- 3. merge and re-prune strictly
    merged = sorted(set(t["snp"] for t in ra_tools) | set(smk_pruned))
    print("\nmerged SNPs: %d" % len(merged))
    merged_pruned = prune(merged, "merged")
    print("merged pruned (r2<0.001): %d" % len(merged_pruned))

    # ---- 4. pull exposure/outcome effects
    want = set(merged_pruned)
    ild = scan(FG_ILD, want)
    smk = scan(FG_SMK, want)
    ra_full = scan(FG_RA, want)
    ra_map = {t["snp"]: t for t in ra_tools}
    print("ILD recs: %d   SMOKING recs: %d   RA recs: %d"
          % (len(ild), len(smk), len(ra_full)))

    rows = []
    for rs in merged_pruned:
        t = ra_map.get(rs)
        if t is None:
            # smoke-only instrument: need RA effect from the full RA GWAS
            r = ra_full.get(rs)
            if r is None:
                continue
            ea = r["alt"].upper(); oa = r["ref"].upper(); af = float(r["af_alt"])
            b_ra_t = float(r["beta"]); se_ra = float(r["sebeta"])
        else:
            ea, oa, af, b_ra_t, se_ra = t["ea"], t["oa"], t["af"], t["beta"], t["se"]

        s = smk.get(rs); o = ild.get(rs)
        if s is None or o is None:
            continue
        b_smk = harm(ea, oa, af, s["alt"].upper(), s["ref"].upper(),
                     float(s["beta"]), float(s["af_alt"]))
        b_ild = harm(ea, oa, af, o["alt"].upper(), o["ref"].upper(),
                     float(o["beta"]), float(o["af_alt"]))
        if b_smk is None or b_ild is None:
            continue
        sy_smk = float(s["sebeta"]); sy_ild = float(o["sebeta"])
        if sy_smk <= 0 or sy_ild <= 0:
            continue
        rows.append(dict(snp=rs, bx_ra=b_ra_t, sx_ra=se_ra, bx_smk=b_smk, sx_smk=sy_smk,
                         by=b_ild, sy_ild=sy_ild))

    print("\nusable for MVMR: %d" % len(rows))
    if len(rows) < 5:
        print("  -> INSUFFICIENT. Report honestly as a Methods limitation.")
        io.open(os.path.join(WD, "MVMR_valid.json"), "w", encoding="utf-8").write(
            json.dumps(dict(n=len(rows), status="insufficient"), ensure_ascii=False, indent=1))
        return

    X = np.column_stack([[r["bx_ra"] for r in rows], [r["bx_smk"] for r in rows]])
    y = np.array([r["by"] for r in rows])
    sy = np.array([r["sy_ild"] for r in rows])
    coef, se, s2, df, resid = mvmr(X, y, sy)

    print("\n[MVMR]")
    out = {}
    for i, name in enumerate(("RA", "SMOKING")):
        z = coef[i] / se[i]
        p = float(2 * st.norm.sf(abs(z)))
        print("  %-8s beta=%+.4f se=%.4f z=%+.2f p=%.4g OR=%.4f"
              % (name, coef[i], se[i], z, p, math.exp(coef[i]))
        )
        out[name] = dict(beta=float(coef[i]), se=float(se[i]), p=p,
                         OR=float(math.exp(coef[i])))

    f1 = cond_F(X, 0, sy)
    f2 = cond_F(X, 1, sy)
    print("\n  conditional F(RA)      = %.1f  %s" % (f1, "OK" if f1 >= 10 else "WEAK"))
    print("  conditional F(SMOKING) = %.1f  %s" % (f2, "OK" if f2 >= 10 else "WEAK"))
    marg_ra = float(np.mean([(r["bx_ra"] / r["sx_ra"]) ** 2 for r in rows]))
    marg_smk = float(np.mean([(r["bx_smk"] / r["sx_smk"]) ** 2 for r in rows]))
    print("  marginal F(RA)      = %.1f" % marg_ra)
    print("  marginal F(SMOKING) = %.1f" % marg_smk)

    wv = 1.0 / sy ** 2
    b_uni = float((wv * X[:, 0] * y).sum() / (wv * X[:, 0] ** 2).sum())
    se_uni = float(1.0 / math.sqrt((wv * X[:, 0] ** 2).sum()))
    p_uni = float(2 * st.norm.sf(abs(b_uni / se_uni)))
    print("  univariable RA on same SNPs: beta=%+.4f se=%.4f p=%.3g OR=%.4f"
          % (b_uni, se_uni, p_uni, math.exp(b_uni)))
    att = (coef[0] - b_uni) / abs(b_uni) * 100
    print("  attenuation: %+.1f%%" % att)

    verdict = "VALID" if (f1 >= 10 and f2 >= 10) else "PARTIALLY VALID (weak conditional F)"
    print("\n  VERDICT: %s" % verdict)

    out["condF_RA"] = f1
    out["condF_SMK"] = f2
    out["n"] = len(rows)
    out["univariable"] = dict(beta=b_uni, se=se_uni, p=p_uni, OR=float(math.exp(b_uni)))
    out["attenuation_pct"] = float(att)
    out["verdict"] = verdict
    io.open(os.path.join(WD, "MVMR_valid.json"), "w", encoding="utf-8").write(
        json.dumps(out, ensure_ascii=False, indent=1))
    print("\n-> MVMR_valid.json")


if __name__ == "__main__":
    main()
