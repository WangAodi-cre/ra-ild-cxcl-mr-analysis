# -*- coding: utf-8 -*-
"""DECISIVE: threshold sweep on BOTH endpoints (FinnGen ILD vs UKB ILD).

If the OR drops from ~1.62 (n=18) to ~1.37 (n=37+) on BOTH endpoints, the
instability is a property of the INSTRUMENT SET, and the true effect is the
stable value. If only FinnGen drops, something FinnGen-specific is at play
(comorbidity overlap, phenotype coding).

This determines which number the manuscript must report.
"""
import gzip
import io
import json
import math
import os
import sys

import numpy as np
from scipy import stats as st

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
WD = r"G:\Gutai 3\coloc_work"
FGDIR = r"E:\DATA\FinnGen_R13\GWAS"
UKB_ILD = os.path.join(WD, "gwas_catalog", "GCST90018863.h.tsv.gz")
UKB_PF = os.path.join(WD, "gwas_catalog", "GCST90018908.h.tsv.gz")
PAL = {frozenset(("A", "T")), frozenset(("C", "G"))}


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


def pull_ukb(path, snps):
    want = set(snps)
    out = {}
    try:
        fh = gzip.open(path, "rt", encoding="utf-8", errors="replace")
        head = fh.readline().rstrip("\n").split("\t")
        ix = {k: i for i, k in enumerate(head)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= ix["rsid"]:
                continue
            rs = p[ix["rsid"]]
            if rs not in want or rs in out:
                continue
            try:
                out[rs] = dict(ea=p[ix["effect_allele"]].upper(),
                               oa=p[ix["other_allele"]].upper(),
                               beta=float(p[ix["beta"]]), se=float(p[ix["standard_error"]]),
                               af=float(p[ix["effect_allele_frequency"]]))
            except (TypeError, ValueError):
                continue
            if len(out) >= len(want):
                break
        fh.close()
    except Exception:
        pass
    return out


def scan_fg(path, want):
    out = {}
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


def main():
    print("=" * 116)
    print("DECISIVE TEST: instrument-count instability on an INDEPENDENT endpoint")
    print("=" * 116)

    # ---- load RA candidates
    rows = []
    fh = io.open(os.path.join(WD, "mrtools", "RHEUMA_gws.tsv"), encoding="utf-8", errors="replace")
    head = fh.readline().rstrip("\n").lstrip("#").split("\t")
    for ls in fh:
        p = ls.rstrip("\n").split("\t")
        if len(p) != len(head):
            continue
        d = dict(zip(head, p))
        try:
            rows.append(dict(snp=d["snp"], ea=d["alt"].upper(), oa=d["ref"].upper(),
                             beta=float(d["beta"]), se=float(d["se"]),
                             af=float(d["af"]), p=float(d["p"])))
        except (KeyError, ValueError):
            continue
    fh.close()
    print("\nRA candidates: %d" % len(rows))
    allsnps = [r["snp"] for r in rows]

    # ---- load both endpoints
    fg = scan_fg(os.path.join(FGDIR, "finngen_R13_ILD_ENDPOINTS.gz"), set(allsnps))
    ukb = pull_ukb(UKB_ILD, allsnps)
    ukbpf = pull_ukb(UKB_PF, allsnps)
    print("FinnGen ILD records : %d" % len(fg))
    print("UKB ILD records     : %d" % len(ukb))
    print("UKB PF records      : %d" % len(ukbpf))

    def build(tools, src):
        pairs = []
        for t in tools:
            o = src.get(t["snp"])
            if not o:
                continue
            try:
                if "beta" in o and "sebeta" in o:  # FinnGen
                    by = harm(t["ea"], t["oa"], t["af"], o["alt"].upper(),
                              o["ref"].upper(), float(o["beta"]), float(o["af_alt"]))
                    sy = float(o["sebeta"])
                else:                              # UKB
                    by = harm(t["ea"], t["oa"], t["af"], o["ea"], o["oa"],
                              float(o["beta"]), float(o["af"]))
                    sy = float(o["se"])
            except (KeyError, ValueError):
                continue
            if by is None or sy <= 0:
                continue
            pairs.append((t["beta"], by, sy))
        return pairs

    sets = {}
    base_ids = {l.strip() for l in io.open(os.path.join(WD, "mrtools", "pr_RHEUMA.prune.in"),
                                           encoding="utf-8") if l.strip()}
    sets["r2<0.001 (n=18)"] = [r for r in rows if r["snp"] in base_ids]
    for thr in ("0.01", "0.1", "0.2"):
        pin = os.path.join(WD, "AUDIT_h2_" + thr.replace(".", "")) + ".prune.in"
        if os.path.exists(pin):
            keep = {l.strip() for l in io.open(pin, encoding="utf-8") if l.strip()}
            sets["r2<%s" % thr] = [r for r in rows if r["snp"] in keep]

    print()
    print("%-22s %-16s %4s %9s %9s %19s" %
          ("instrument set", "endpoint", "n", "OR", "p", "95% CI"))
    print("-" * 116)
    table = {}
    for label, tools in sets.items():
        for ep, src in (("FG_ILD", fg), ("UKB_ILD", ukb), ("UKB_PF", ukbpf)):
            pairs = build(tools, src)
            if len(pairs) < 3:
                print("%-22s %-16s %4d  (too few)" % (label, ep, len(pairs)))
                continue
            b, se, Q, Qp = ivw(pairs)
            z = b / se
            p = float(2 * st.norm.sf(abs(z)))
            lo = math.exp(b - 1.96 * se)
            hi = math.exp(b + 1.96 * se)
            print("%-22s %-16s %4d %9.4f %9.2g %9.3f-%-9.3f"
                  % (label, ep, len(pairs), math.exp(b), p, lo, hi))
            table.setdefault(ep, {})[label] = dict(n=len(pairs), OR=math.exp(b),
                                                  lo=lo, hi=hi, p=p, Qp=Qp)
        print()

    print("=" * 116)
    print("VERDICT")
    print("=" * 116)
    for ep in ("FG_ILD", "UKB_ILD", "UKB_PF"):
        if ep not in table:
            continue
        d = table[ep]
        sparse = d.get("r2<0.001 (n=18)")
        dense = d.get("r2<0.1") or d.get("r2<0.01")
        if sparse and dense:
            msg = "  %-10s sparse(n=%d) OR=%.3f  ->  dense(n=%d) OR=%.3f   delta=%+.1f%%" % (
                ep, sparse["n"], sparse["OR"], dense["n"], dense["OR"],
                (dense["OR"] - sparse["OR"]) / sparse["OR"] * 100)
            print(msg)
    print()
    print("  If the sparse->dense drop appears on BOTH endpoints, the instability is")
    print("  a property of the instrument set, and the DENSE estimate is the reliable one.")
    print("  If it appears only on FG_ILD, the problem is FinnGen-specific.")

    io.open(os.path.join(WD, "AUDIT_threshold_both_endpoints.json"), "w",
            encoding="utf-8").write(json.dumps(table, ensure_ascii=False, indent=1))
    print("\n-> AUDIT_threshold_both_endpoints.json")


if __name__ == "__main__":
    main()
