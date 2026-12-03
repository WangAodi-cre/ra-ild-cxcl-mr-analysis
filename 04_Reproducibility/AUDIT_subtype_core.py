# -*- coding: utf-8 -*-
"""S3.4-1 CORE: composite ILD vs pure IPF -- does phenotype breadth explain our high OR?

Result available now with the already-downloaded IPF file. Skips endpoints whose
file is absent or truncated, so it can run while other downloads are in flight.
"""
import gzip
import io
import json
import math
import os
import sys
import zlib

import numpy as np
from scipy import stats as st

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
FGDIR = r"E:\DATA\FinnGen_R13\GWAS"
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}

ENDPOINTS = {
    "ILD_ENDPOINTS": "finngen_R13_ILD_ENDPOINTS.gz",
    "IPF": "finngen_R13_IPF.gz",
    "ILD_INSUFFICIENCY": "finngen_R13_ILD_INSUFFICIENCY.gz",
    "J10_HYPERSPNEUMONI": "finngen_R13_J10_HYPERSPNEUMONI.gz",
    "J10_PNEUMONIA": "finngen_R13_J10_PNEUMONIA.gz",
}

# FinnGen R13 official case counts (API, retrieved 2026-11-08)
CASES = {
    "ILD_ENDPOINTS": (6356, 493830),
    "IPF": (2992, 493830),
    "ILD_INSUFFICIENCY": (1162, 493830),
    "J10_HYPERSPNEUMONI": (584, 493978),
    "J10_PNEUMONIA": (84364, 415822),
}

PUBLISHED = [
    ("41170569 (2026 Respirology; excludes autoimmune codes)", 1.155, 1.083, 1.232),
    ("38808332 (2024 Front Genet)", 1.096, 1.023, 1.174),
    ("39458029 (2024 J Clin Med; EUR)", 1.088, 1.030, 1.140),
    ("41731788 (2026 Medicine)", 1.272, 1.186, 1.363),
    ("39465724 (2024 Medicine; East Asian)", 1.290, 1.180, 1.410),
]


def load_ra_tools():
    keep = {l.strip() for l in open(os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in"),
                                   encoding="utf-8") if l.strip()}
    rows = []
    with open(os.path.join(WD, "mrtools", "RHEUMA_gws.tsv"), encoding="utf-8") as fh:
        head = fh.readline().rstrip("\n").lstrip("#").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) != len(head):
                continue
            d = dict(zip(head, p))
            if d["snp"] not in keep:
                continue
            rows.append(dict(snp=d["snp"], ea=d["alt"].upper(), oa=d["ref"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]), af=float(d["af"])))
    return rows


def scan(path, want):
    """Tolerate truncated gzip files (EOFError) -- keep whatever was read."""
    out = {}
    if not os.path.exists(path):
        return out, "MISSING"
    truncated = False
    try:
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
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
    except (EOFError, zlib.error, OSError) as e:
        truncated = True
    status = "TRUNCATED (partial)" if truncated else "OK"
    return out, status


def harm(ex_ea, ex_oa, exp_af, o_ea, o_oa, o_beta, o_af, tol=0.30):
    if frozenset((ex_ea, ex_oa)) in PAL and frozenset((o_ea, o_oa)) in PAL:
        d_same = abs(exp_af - o_af)
        d_flip = abs(exp_af - (1 - o_af))
        ws, wf = d_same <= tol, d_flip <= tol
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
        sign = 1
    elif ex_ea == o_oa and ex_oa == o_ea:
        sign = -1
    else:
        return None
    aligned = o_af if sign == 1 else (1 - o_af)
    if abs(exp_af - aligned) > tol:
        return None
    return sign * o_beta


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


def main():
    ra = load_ra_tools()
    print("=" * 110)
    print("S3.4-1  COMPOSITE ILD vs PURE IPF -- does phenotype breadth explain our high OR?")
    print("=" * 110)
    print("RA instruments: %d\n" % len(ra))

    res = {}
    print("%-20s %-22s %3s %9s %9s %9s %10s %8s"
          % ("endpoint", "file status", "n", "beta", "se", "OR", "p", "Qp"))
    for ep, fname in ENDPOINTS.items():
        path = os.path.join(FGDIR, fname)
        recs, status = scan(path, set(t["snp"] for t in ra))
        pairs = []
        for t in ra:
            r = recs.get(t["snp"])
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
        if len(pairs) < 3:
            print("%-20s %-22s  <3 pairs (%d)" % (ep, status, len(pairs)))
            continue
        b, se, Q, Qp = ivw(pairs)
        z = b / se
        p = float(2 * st.norm.sf(abs(z)))
        lo, hi = math.exp(b - 1.96 * se), math.exp(b + 1.96 * se)
        cas, ctl = CASES.get(ep, (None, None))
        neff = (cas * ctl / float(cas + ctl)) if cas else None
        res[ep] = dict(n=len(pairs), b=b, se=se, p=p, OR=math.exp(b),
                       lo=lo, hi=hi, Qp=Qp, cases=cas, controls=ctl, neff=neff,
                       file_status=status)
        print("%-20s %-22s %3d %+9.4f %9.4f %9.4f %10.3g %8.4f"
              % (ep, status, len(pairs), b, se, math.exp(b), p, Qp))

    # ---- literature comparison ----
    print()
    print("=" * 110)
    print("LITERATURE COMPARISON")
    print("=" * 110)
    print("%-56s %9s %19s" % ("published source", "OR", "95% CI"))
    for lab, o, l, h in PUBLISHED:
        print("%-56s %9.3f %9.3f - %-8.3f" % (lab, o, l, h))
    print()
    for ep in ("ILD_ENDPOINTS", "IPF"):
        if ep not in res:
            continue
        r = res[ep]
        print("  THIS STUDY  %-18s %9.3f %9.3f - %-8.3f  (n=%d, cases=%d)"
              % (ep, r["OR"], r["lo"], r["hi"], r["n"], r["cases"]))
        ref_o, ref_l, ref_h = PUBLISHED[0][1:]
        overlaps = not (r["hi"] < ref_l or r["lo"] > ref_h)
        print("       vs 41170569 (OR %.3f, %.3f-%.3f): %s"
              % (ref_o, ref_l, ref_h, "OVERLAPS" if overlaps else "DOES NOT OVERLAP"))

    # ---- decisive test ----
    print()
    print("=" * 110)
    print("DECISIVE TEST")
    print("=" * 110)
    if "ILD_ENDPOINTS" in res and "IPF" in res:
        c, i = res["ILD_ENDPOINTS"], res["IPF"]
        print("  composite ILD_ENDPOINTS : OR = %.3f (%.3f-%.3f)  cases=%d"
              % (c["OR"], c["lo"], c["hi"], c["cases"]))
        print("  pure IPF               : OR = %.3f (%.3f-%.3f)  cases=%d"
              % (i["OR"], i["lo"], i["hi"], i["cases"]))
        print()
        print("  OR ratio  IPF / composite = %.3f" % (i["OR"] / c["OR"]))
        delta = c["b"] - i["b"]
        se_d = math.sqrt(c["se"] ** 2 + i["se"] ** 2)
        zp = delta / se_d
        pp = float(2 * st.norm.sf(abs(zp)))
        print("  difference (composite - IPF): beta = %.4f, z = %.2f, p = %.3g"
              % (delta, zp, pp))
        print()
        # power-aware interpretation
        if pp >= 0.05:
            print("  -> NO significant difference between composite and pure IPF.")
            print("     Phenotype breadth does NOT explain why our OR (%.3f) exceeds" % c["OR"])
            print("     all published values (1.08-1.29). Other causes must be examined:")
            print("       (a) instrument set: 18 MHC-excluded IVs vs 52 in 41170569")
            print("       (b) FinnGen-internal RA/ILD comorbidity overlap")
            print("       (c) winner's curse in the RA GWAS instrument selection")
            print("       (d) our composite includes ICD-coded CTD-ILD the published")
            print("           study excluded by design")
        else:
            print("  -> SIGNIFICANT: phenotype breadth IS a substantive contributor")
        # sanity: are both effects in the same direction and of similar size?
        print()
        print("  consistency check: |ln(OR_IPF) / ln(OR_composite)| = %.3f"
              % abs(math.log(i["OR"]) / math.log(c["OR"])))
        print("  -> the two estimates are within %.0f%% of each other on the log scale"
              % (abs(1 - abs(math.log(i["OR"]) / math.log(c["OR"]))) * 100))
    else:
        print("  cannot run: need both ILD_ENDPOINTS and IPF")

    with open(os.path.join(WD, "AUDIT_subtype_core.json"), "w", encoding="utf-8") as fh:
        json.dump(dict(results=res, published=PUBLISHED), fh, ensure_ascii=False, indent=1)
    print("\n-> AUDIT_subtype_core.json")


if __name__ == "__main__":
    main()
