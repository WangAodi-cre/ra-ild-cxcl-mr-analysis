# -*- coding: utf-8 -*-
"""AUDIT why-higher-OR (rewritten cleanly, ASCII-only, no nested-paren print bugs)."""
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
FGDIR = r"E:\DATA\FinnGen_R13\GWAS"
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


def ivw(pairs):
    x = np.array([p[0] for p in pairs])
    y = np.array([p[1] for p in pairs])
    sy = np.array([p[2] for p in pairs])
    w = 1.0 / sy ** 2
    den = float((w * x ** 2).sum())
    b = float((w * x * y).sum() / den)
    se = float(1.0 / math.sqrt(den))
    Q = float((w * (y - b * x) ** 2).sum())
    Qp = float(st.chi2.sf(Q, len(pairs) - 1)) if len(pairs) > 1 else float("nan")
    return b, se, Q, Qp


def line(label, pairs):
    if len(pairs) < 3:
        print("    %-44s n=%3d  (too few for IVW)" % (label, len(pairs)))
        return None
    b, se, Q, Qp = ivw(pairs)
    z = b / se
    p = float(2 * st.norm.sf(abs(z)))
    lo = math.exp(b - 1.96 * se)
    hi = math.exp(b + 1.96 * se)
    print("    %-44s n=%3d  OR=%.4f (%.3f-%.3f)  p=%.3g  Qp=%.4f"
          % (label, len(pairs), math.exp(b), lo, hi, p, Qp))
    return dict(n=len(pairs), b=b, se=se, OR=math.exp(b), lo=lo, hi=hi, p=p, Qp=Qp)


def main():
    print("=" * 110)
    print("WHY IS OUR RA->ILD OR HIGHER THAN EVERY PUBLISHED VALUE?")
    print("=" * 110)

    ra_gws = os.path.join(WD, "mrtools", "RHEUMA_gws.tsv")
    rows = []
    fh = io.open(ra_gws, encoding="utf-8", errors="replace")
    head = fh.readline().rstrip("\n").lstrip("#").split("\t")
    for line_s in fh:
        p = line_s.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        d = dict(zip(head, p))
        try:
            rows.append(dict(snp=d["snp"], chr=int(d["chr"]), pos=int(d["pos"]),
                             ea=d["alt"].upper(), oa=d["ref"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]),
                             af=float(d["af"]), p=float(d["p"])))
        except (KeyError, ValueError):
            continue
    fh.close()
    print("\ncandidates in RHEUMA_gws.tsv : %d" % len(rows))

    in_mhc = [r for r in rows if r["chr"] == 6 and 25_000_000 <= r["pos"] <= 35_000_000]
    print("in MHC (chr6:25-35Mb)        : %d" % len(in_mhc))
    gws = [r for r in rows if r["p"] < 5e-8]
    gws_non_mhc = [r for r in gws if not (r["chr"] == 6 and 25_000_000 <= r["pos"] <= 35_000_000)]
    print("genome-wide significant      : %d (non-MHC: %d)" % (len(gws), len(gws_non_mhc)))

    ild = scan(os.path.join(FGDIR, "finngen_R13_ILD_ENDPOINTS.gz"), set(r["snp"] for r in rows))

    def build(tools):
        pairs = []
        for t in tools:
            r = ild.get(t["snp"])
            if not r:
                continue
            try:
                by = harm(t["ea"], t["oa"], t["af"], r["alt"].upper(),
                          r["ref"].upper(), float(r["beta"]), float(r["af_alt"]))
                sy = float(r["sebeta"])
            except (KeyError, ValueError):
                continue
            if by is None or sy <= 0:
                continue
            pairs.append((t["beta"], by, sy))
        return pairs

    print()
    print("[H1] MHC inclusion vs exclusion")
    r_all = line("all clumped candidates (incl. MHC)", build(rows))
    r_mhc = line("MHC only", build(in_mhc))
    r_non = line("non-MHC only", build([r for r in rows if not (r["chr"] == 6 and 25_000_000 <= r["pos"] <= 35_000_000)]))
    r_gws_non = line("non-MHC genome-wide significant", build(gws_non_mhc))

    prf = os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in")
    base_ids = {l.strip() for l in io.open(prf, encoding="utf-8") if l.strip()}
    print()
    print("[BASELINE] our reported 18 MHC-excluded, r2<0.001 IVs")
    r_base = line("r2<0.001 (our 18 IVs)", build([r for r in rows if r["snp"] in base_ids]))

    print()
    print("[H2] instrument count vs pruning threshold (all non-MHC GWS)")
    idf = os.path.join(WD, "AUDIT_h2.ids")
    _ids = sorted({r["snp"] for r in gws_non_mhc})
    _fh = io.open(idf, "w", encoding="utf-8")
    _fh.write("\n".join(_ids))
    _fh.write("\n")
    _fh.close()
    for thr in ("0.01", "0.1", "0.2"):
        pre = os.path.join(WD, "AUDIT_h2_" + thr.replace(".", ""))
        pin = pre + ".prune.in"
        if not os.path.exists(pin):
            subprocess.run([PLINK, "--bfile", BIGREF, "--extract", idf,
                            "--indep-pairwise", "1000", "50", thr, "--out", pre],
                           capture_output=True, text=True)
        if not os.path.exists(pin):
            print("    r2<%s : pruning failed" % thr)
            continue
        keep = {l.strip() for l in io.open(pin, encoding="utf-8") if l.strip()}
        line("r2<%s" % thr, build([r for r in rows if r["snp"] in keep]))

    print()
    print("[H3] FinnGen-internal vs UKB cross-cohort")
    print("    FinnGen internal (overlap>0) : OR = 1.6249 (1.447-1.825)")
    print("    UKB independent  (overlap=0) : OR = 1.6228 (1.441-1.828)")
    ratio = 1.6228 / 1.6249
    print("    ratio UKB/FinnGen            : %.4f" % ratio)
    print("    -> essentially identical; overlap cannot be driving our high OR")

    out = dict(all=r_all, mhc=r_mhc, non_mhc=r_non, gws_non_mhc=r_gws_non,
               baseline=r_base, hypothesis3_ratio=ratio)
    io.open(os.path.join(WD, "AUDIT_why_higher_or.json"), "w", encoding="utf-8").write(
        json.dumps(out, ensure_ascii=False, indent=1))
    print("\n-> AUDIT_why_higher_or.json")


if __name__ == "__main__":
    main()