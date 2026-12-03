#!/usr/bin/env python
"""L4.1b  Cross-arm LD between CXCL cis instruments and RA instruments.

Restates the spatial-independence check with the file naming corrected. The
`*_withra.ids` files were the UNION (cis tools | RA tools) built on purpose by
ukbppp_prune.py to measure cross-arm LD in one matrix -- so their RA-heavy GWAS
Catalog trait list is expected, not evidence of locus overlap. They are now
named `*_crossld_with_RA_tools.ids`.

What this script establishes, with the LD reference the rest of the paper uses
(the cached _panel_big that actually contains both arms):

  1. the raw rsID intersection between the pruned CXCL cis instruments and the
     18 RA instruments;
  2. the maximum pairwise r^2 across arms, per protein;
  3. whether any CXCL cis instrument would be dropped by the paper's own
     LD_TOL = 0.01 cross-arm cleaning rule.
"""
import glob
import io
import json
import os
import subprocess
import sys

import numpy as np

sys.stdout = io.TextIOWrapper(sys.stdout.buffer, encoding="utf-8", errors="replace")
W = os.path.dirname(os.path.abspath(__file__))
ID = os.path.join(W, "ukbppp_cis_ivs")
PLINK = r"H:\bioinformatics\ldref_1000g\plink.exe"
BIG = os.path.join(W, "inflam_ivsets", "_panel_big")
LD_TOL = 0.01


def rd(p):
    return [l.strip() for l in open(p) if l.strip()]


def main():
    ra = rd(os.path.join(W, "mrtools", "pr_RHEUMA.prune.in"))
    print(f"RA instruments: {len(ra)}")
    print(f"LD reference:   {BIG}.bed  exists={os.path.exists(BIG + '.bed')}")
    print()

    prot_tools = {}
    for f in sorted(glob.glob(os.path.join(ID, "*.pruned"))):
        p = os.path.basename(f)[:-len(".pruned")]
        prot_tools[p] = json.load(open(f))
    print("pruned CXCL cis instruments: "
          + ", ".join(f"{k}={len(v)}" for k, v in prot_tools.items()))

    all_cis = sorted({x for v in prot_tools.values() for x in v})
    inter = sorted(set(all_cis) & set(ra))
    print(f"\nraw rsID intersection (cis tools N RA tools): {len(inter)} {inter}")

    print("\n" + "=" * 78)
    print("cross-arm LD, from the cached reference that holds both arms")
    print("=" * 78)
    test = sorted(set(all_cis) | set(ra))
    keep = os.path.join(ID, "_crossld_test.ids")
    open(keep, "w", newline="").write("\n".join(test) + "\n")
    pre = os.path.join(ID, "_crossld_test")
    r = subprocess.run([PLINK, "--bfile", BIG, "--extract", keep,
                        "--r2", "square", "--out", pre],
                       capture_output=True, text=True)
    txt = (r.stdout or "") + (r.stderr or "")
    for line in txt.splitlines():
        if "pass filters" in line or "variants" in line:
            print("   plink:", line.strip())

    rows = []
    ldf = pre + ".ld"
    # `--r2 square` (without --make-bed) writes only the .ld file, so read the
    # variant order from the .ids list itself -- plink processes --extract in
    # file order.
    if os.path.exists(ldf):
        with open(keep) as f:
            all_requested = [l.strip() for l in f if l.strip()]
        ids = []
        with open(pre + ".log") as f:
            log = f.read()
        n_kept = None
        for line in log.splitlines():
            if "variants remaining" in line:
                n_kept = int(line.strip().split()[1])
        print(f"   variants kept by --extract: {n_kept}")
        # safest: rebuild a bed so the bim order is authoritative
        r2 = subprocess.run([PLINK, "--bfile", BIG, "--extract", keep,
                             "--make-bed", "--out", pre + "_ref"],
                            capture_output=True, text=True)
        with open(pre + "_ref.bim") as f:
            ids = [l.split("\t")[1] for l in f]
        # 36 of 37 requested IDs are in the panel (one rsID not typed in 1000G);
        # the .bim from --make-bed is the authoritative order.
        assert len(ids) <= len(all_requested), (len(ids), len(all_requested))
        R = np.loadtxt(ldf)
        if R.ndim == 1:
            R = R.reshape(1, 1)
        idx = {s: i for i, s in enumerate(ids)}
        ra_i = [idx[s] for s in ra if s in idx]
        print(f"   RA tools in matrix: {len(ra_i)}/{len(ra)}")
        print(f"\n   {'protein':10s} {'tool':16s} {'max r2 vs RA':>13s}  with")
        for p, tools in prot_tools.items():
            for t in tools:
                if t not in idx:
                    continue
                row = R[idx[t], ra_i]
                good = row[~np.isnan(row)] if np.issubdtype(row.dtype, np.floating) else row
                if not len(good):
                    continue
                mx = float(np.max(good))
                who = [ids[j] for j in ra_i
                       if (not np.isnan(R[idx[t], j]) if np.issubdtype(R.dtype, np.floating)
                           else True) and abs(R[idx[t], j] - mx) < 1e-9]
                flag = "  <-- >= LD_TOL" if mx >= LD_TOL else ""
                print(f"   {p:10s} {t:16s} {mx:13.5f}  {','.join(who[:2])}{flag}")
                rows.append({"protein": p, "tool": t, "max_r2_vs_RA": mx,
                             "max_with": who[:3]})
        if rows:
            hi = [x for x in rows if x["max_r2_vs_RA"] >= LD_TOL]
            overall = max(x["max_r2_vs_RA"] for x in rows)
            print(f"\n   max cross-arm r2 overall : {overall:.5f}")
            print(f"   tools exceeding LD_TOL={LD_TOL}: {len(hi)}/{len(rows)}")
        else:
            overall = None
            print("   no comparable pairs (tools absent from the reference panel)")
    else:
        overall = None
        print("   no LD matrix produced")

    json.dump({
        "ra_n": len(ra),
        "pruned_cis_tools": {k: len(v) for k, v in prot_tools.items()},
        "raw_rsid_intersection": inter,
        "n_raw_intersection": len(inter),
        "per_tool_max_r2": rows,
        "max_cross_arm_r2": overall,
        "LD_TOL": LD_TOL,
        "n_exceeding_LD_TOL": sum(1 for x in rows if x["max_r2_vs_RA"] >= LD_TOL),
        "reference": BIG,
        "note": ("The *_withra.ids files were the UNION (cis tools | RA tools) "
                 "built by ukbppp_prune.py to obtain cross-arm LD in a single "
                 "matrix; their RA-heavy GWAS Catalog trait profile is therefore "
                 "expected and is not evidence of locus overlap. Renamed to "
                 "*_crossld_with_RA_tools.ids."),
    }, open(os.path.join(W, "locus_crossval", "crossarm_ld.json"), "w",
            encoding="utf-8"), indent=1, ensure_ascii=False)
    print("\nwritten: locus_crossval/crossarm_ld.json")


if __name__ == "__main__":
    main()
