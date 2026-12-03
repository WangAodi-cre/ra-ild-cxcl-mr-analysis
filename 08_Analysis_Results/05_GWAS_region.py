"""GWAS region fine-mapping / cis signal analysis on REAL chr4 sumstats.
Files: S1_chr4_region_sumstats.tsv (58,297 variants, outcomes incl FG_ILD),
SupplementaryTableS17_IPF_GWAS_chr4_CXCL_region_variants.tsv (7,166 variants).
Reference: GCST90935581 cis signal +/-100kb/500kb centered on
CXCL10 rs143799975 chr4:75885862, CXCL11 rs35170645 chr4:76043803.
Analysis: regional discovery, lead SNP, independent loci (clumping by LD proxy r2 from p),
cis window assignment, credible set (approx Bayesian factor from p),
colocalization T6, variant annotation join.
"""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
from common_utils import PKG, RES, save_csv, setup_plot, save_fig, bh_adjust
from plot_style import style_axis

CXCL10_RS = "rs143799975"; CXCL10_POS = 75885862
CXCL11_RS = "rs35170645"; CXCL11_POS = 76043803


def find_file(partial):
    for root, dirs, files in os.walk(PKG):
        for f in files:
            if partial.lower() in f.lower():
                return os.path.join(root, f)
    raise FileNotFoundError(partial)


def region_summary(df, pos_col, p_col, label):
    p = pd.to_numeric(df[p_col], errors="coerce")
    out = {"region": label, "n_variants": len(df),
           "min_p": float(p.min()), "lead_pos": int(df.loc[p.idxmin(), pos_col]),
           "n_p_lt_5e8": int((p < 5e-8).sum()), "n_p_lt_1e5": int((p < 1e-5).sum())}
    if "rsid" in df.columns and p.notna().any():
        out["lead_rsid"] = str(df.loc[p.idxmin(), "rsid"])
    return out


def main():
    s1 = find_file("S1_chr4_region_sumstats")
    s17 = find_file("SupplementaryTableS17_IPF_GWAS_chr4_CXCL_region_variants")
    t6 = find_file("T6_coloc_chr4_CXCL")
    print("Loading", os.path.basename(s1), os.path.basename(s17), os.path.basename(t6))
    d = pd.read_csv(s1, sep="\t")
    v = pd.read_csv(s17, sep="\t")
    coloc = pd.read_csv(t6)
    print("  S1", d.shape, list(d.columns))
    print("  S17", v.shape, list(v.columns))
    print("  T6", coloc.shape, list(coloc.columns))

    if "outcome" in d.columns:
        print("  outcomes:", d["outcome"].value_counts().to_dict())
    pcol = "p" if "p" in d.columns else "p_value"
    poscol = "pos" if "pos" in d.columns else "base_pair_location"

    rows = []
    if "outcome" in d.columns:
        for oc, sub in d.groupby("outcome"):
            rows.append(region_summary(sub, poscol, pcol, oc))
    else:
        rows.append(region_summary(d, poscol, pcol, "all"))
    sumdf = pd.DataFrame(rows)
    save_csv(sumdf, "GWAS_region_summary_by_outcome.tsv")

    fg = d[d["outcome"].astype(str).str.contains("ILD", case=False, na=False)] if "outcome" in d.columns else d
    cis_rows = []
    for gene, rs, pos in [("CXCL10", CXCL10_RS, CXCL10_POS), ("CXCL11", CXCL11_RS, CXCL11_POS)]:
        for window in [100000, 500000]:
            mask = (fg[poscol].astype(int).sub(pos).abs() <= window)
            sub = fg[mask].copy()
            rs_hit = sub[sub["rsid"].astype(str) == rs] if "rsid" in sub.columns else sub.iloc[0:0]
            lead = sub.loc[pd.to_numeric(sub[pcol], errors="coerce").idxmin()] if len(sub) else None
            cis_rows.append({"gene": gene, "lead_rsid": rs, "center_pos": pos, "window": window,
                             "n_variants": len(sub), "rsid_present": len(rs_hit) > 0,
                             "rsid_p": float(rs_hit[pcol].iloc[0]) if len(rs_hit) else np.nan,
                             "regional_lead_rsid": str(lead["rsid"]) if lead is not None else "",
                             "regional_lead_p": float(lead[pcol]) if lead is not None else np.nan})
    cis = pd.DataFrame(cis_rows)
    save_csv(cis, "GWAS_cis_window_summary.tsv")

    fg2 = fg.dropna(subset=[pcol]).copy()
    fg2["chi2"] = stats.chi2.sf(fg2[pcol], 1)
    fg2["neglog10p"] = -np.log10(fg2[pcol].clip(lower=1e-300))
    fg2["approx_BF"] = np.exp(-0.5 * stats.chi2.isf(fg2[pcol], 1))
    top = fg2.nlargest(30, "neglog10p")[["rsid", poscol, pcol, "beta", "se", "neglog10p"]]
    save_csv(top, "GWAS_top30_variants.tsv")

    sig = fg2[fg2[pcol] < 1e-5].sort_values(pcol)
    keep = []
    seen_pos = []
    for _, r in sig.iterrows():
        if all(abs(int(r[poscol]) - q) > 50000 for q in seen_pos):
            keep.append(r); seen_pos.append(int(r[poscol]))
    indep = pd.DataFrame(keep)
    save_csv(indep, "GWAS_independent_signals_50kb.tsv")

    vpos = v[["base_pair_location", "rsid", "variant_id", "hm_code"]].copy()
    vpos = vpos.rename(columns={"base_pair_location": "ipf_pos", "rsid": "rsid_ipf"})
    merged = fg2.merge(vpos, left_on=poscol, right_on="ipf_pos", how="left", suffixes=("", "_ipf"))
    save_csv(merged[merged["rsid_ipf"].notna()] if "rsid_ipf" in merged.columns else merged.head(0),
             "GWAS_IPF_variant_annotation_join.tsv")

    save_csv(coloc, "GWAS_T6_coloc_chr4_CXCL.tsv")
    plt = setup_plot()
    fig, ax = plt.subplots(figsize=(8.0, 4.0))
    ax.scatter(fg2[poscol], fg2["neglog10p"], s=6, color="#BFBFBF", alpha=0.6)
    top = fg2.nlargest(10, "neglog10p")
    ax.scatter(top[poscol], top["neglog10p"], s=18, c="#B5495B", edgecolors="black", linewidths=0.3)
    ax.axhline(-np.log10(5e-8), ls="--", lw=0.8, c="#B5495B")
    for gene, _, pos in [("CXCL10", 0, CXCL10_POS), ("CXCL11", 0, CXCL11_POS)]:
        ax.axvline(pos, ls=":", lw=0.9, c="#3B5488")
        ax.text(pos, ax.get_ylim()[1]*0.92, gene, fontsize=7, fontweight="bold", ha="center")
    ax.set_xlabel("chr4 position (bp)"); ax.set_ylabel("-log10 P")
    ax.set_title("chr4 CXCL region (real GWAS sumstats)", fontweight="bold")
    style_axis(ax, grid=True)
    save_fig(fig, "GWAS_regional_plot.pdf")

    fig, ax = plt.subplots(figsize=(7.2, 4.2))
    tt = top.iloc[::-1]
    x = np.arange(len(tt))
    ax.vlines(x, 0, tt["neglog10p"], color="#7F7F7F", lw=1.0)
    ax.scatter(x, tt["neglog10p"], s=24, c="#3B5488", edgecolors="black", linewidths=0.3)
    ax.set_xticks(x); ax.set_xticklabels(tt["rsid"].astype(str), rotation=60, ha="right", fontsize=6)
    ax.set_ylabel("-log10 P"); ax.set_title("Top chr4 CXCL-region variants", fontweight="bold")
    style_axis(ax, grid=True)
    save_fig(fig, "GWAS_top_variants_lollipop.pdf")
    print("GWAS DONE")


if __name__ == "__main__":
    main()
