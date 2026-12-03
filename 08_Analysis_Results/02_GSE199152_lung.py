"""GSE199152: lung biopsy RNA-seq, 27 samples.
Reference: Heliyon 2024, doi 10.1016/j.heliyon.2024.e28088.
DESeq2-style normalization; 3 contrasts; exact permutation; hub-gene
correlation network (STRING/CytoHubba analogue); GO-like pathway proxy.
"""
import os, sys, re
import numpy as np
import pandas as pd
from common_utils import (PUB, norm_log_deseq, welch_deg, exact_perm_diff,
                          module_zscore, bh_adjust, save_csv, setup_plot, save_fig,
                          FIB_MODULE, IFN_MODULE)
from plot_style import style_axis, style_heatmap_ax, style_cbar


def parse_groups(series_path):
    titles, diagnoses = None, None
    with __import__("gzip").open(series_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("!Sample_title"):
                titles = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")[1:]]
            if line.startswith("!Sample_characteristics_ch1") and "diagnosis:" in line:
                diagnoses = [x.strip().strip('"').replace("diagnosis:", "").strip()
                             for x in line.rstrip("\n").split("\t")[1:]]
    return dict(zip(titles, diagnoses))


def main():
    cf = os.path.join(PUB, "GSE199152_GeneCount.tsv.gz")
    sf = os.path.join(PUB, "GSE199152_series_matrix.txt.gz")
    print("Loading", cf)
    hdr = pd.read_csv(cf, sep="\t", compression="gzip", nrows=0)
    gencount_cols = [c for c in hdr.columns if c.endswith("_GeneCount")]
    usecols = ["GeneID"] + gencount_cols
    raw = pd.read_csv(cf, sep="\t", compression="gzip", usecols=usecols, index_col=0)
    raw.index = [str(x).strip() for x in raw.index]
    raw = raw[~raw.index.duplicated(keep="first")]
    raw.columns = [c.replace("_GeneCount", "") for c in raw.columns]
    print("  matrix", raw.shape)

    gmap = parse_groups(sf)
    sample_to_group = {c: gmap.get(c, "UNK") for c in raw.columns}
    print("  groups:", pd.Series(sample_to_group).value_counts().to_dict())

    logd, sizef = norm_log_deseq(raw)
    save_csv(pd.DataFrame({"sample": raw.columns,
                           "group": [sample_to_group[c] for c in raw.columns],
                           "sizefactor": sizef.values}), "GSE199152_sizefactors.tsv")

    contrasts = [("RA_UIP_vs_IPF_UIP", "RA-UIP", "IPF_UIP"),
                 ("RA_UIP_vs_CTL", "RA-UIP", "CTL"),
                 ("IPF_UIP_vs_CTL", "IPF_UIP", "CTL")]
    labels = pd.Series([sample_to_group[c] for c in logd.columns], index=logd.columns)
    all_deg = []
    for name, ga, gb in contrasts:
        deg = welch_deg(logd, labels, ga, gb)
        deg.insert(0, "contrast", name)
        all_deg.append(deg)
        print("  %s: p<0.05=%d q<0.05=%d" % (name,
              int((deg["p"] < 0.05).sum()), int((deg["q"] < 0.05).sum())))
    deg_all = pd.concat(all_deg, ignore_index=True)
    save_csv(deg_all, "GSE199152_DEG_full.tsv")

    # exact permutation on chemokine/fibrosis genes, per contrast
    targets = ["CXCL9", "CXCL10", "CXCL11", "IFNG", "THBS2", "TIMP1", "POSTN", "CD19"]
    rows = []
    for name, ga, gb in contrasts:
        sub = logd.loc[:, (labels == ga) | (labels == gb)]
        gl = labels.loc[sub.columns].to_numpy()
        for g in targets:
            if g not in sub.index:
                continue
            obs, p, n = exact_perm_diff(sub.loc[g].to_numpy(), gl, ga, gb)
            rows.append((name, g, obs, p, n))
    perm = pd.DataFrame(rows, columns=["contrast", "gene", "log2FC", "exact_perm_p", "n_perm"])
    perm["BH_q"] = bh_adjust(perm["exact_perm_p"].to_numpy())
    save_csv(perm, "GSE199152_target_exact_perm.tsv")

    # fibrosis module score per contrast
    fscore, fpresent = module_zscore(logd, FIB_MODULE)
    iscore, ipresent = module_zscore(logd, IFN_MODULE)
    mrows = []
    for name, ga, gb in contrasts:
        for mod, vals, genes in [("fibrosis", fscore, fpresent), ("IFN", iscore, ipresent)]:
            sub = vals.loc[[c for c in logd.columns if sample_to_group[c] in (ga, gb)]]
            gl = np.array([sample_to_group[c] for c in sub.index])
            obs, p, n = exact_perm_diff(sub.to_numpy(), gl, ga, gb)
            mrows.append((name, mod, ",".join(genes), obs, p, n))
    save_csv(pd.DataFrame(mrows, columns=["contrast", "module", "genes", "log2diff_z", "exact_perm_p", "n_perm"]),
             "GSE199152_module_exact_perm.tsv")

    # hub-gene correlation network (CytoHubba degree analogue)
    ra_deg = deg_all[deg_all["contrast"] == "RA_UIP_vs_IPF_UIP"]
    hub = [g for g in ["THBS2", "TIMP1", "POSTN", "CD19", "CXCL9", "CXCL10", "IFNG"] if g in logd.index]
    corr = logd.loc[hub].T.corr(method="spearman")
    save_csv(corr.reset_index().rename(columns={"index": "gene"}), "GSE199152_hub_correlation.tsv")
    degscore = (corr.abs().sum(axis=1) - 1).sort_values(ascending=False)
    save_csv(degscore.reset_index().rename(columns={"index": "gene", 0: "degree_proxy"}),
             "GSE199152_hub_degree_proxy.tsv")

    plt = setup_plot()
    import seaborn as sns

    # Figure 1: volcano, reference-paper style.
    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    sig = ra_deg[(ra_deg["p"] < 0.05) & (ra_deg["log2FC"].abs() > 1)]
    ax.scatter(ra_deg["log2FC"], -np.log10(ra_deg["p"].replace(0, 1e-300)), s=7, c="#BFBFBF", alpha=0.6)
    up = sig[sig["log2FC"] > 0]; dn = sig[sig["log2FC"] <= 0]
    ax.scatter(up["log2FC"], -np.log10(up["p"].replace(0, 1e-300)), s=15, c="#B5495B",
               edgecolors="black", linewidths=0.3, label="Up")
    ax.scatter(dn["log2FC"], -np.log10(dn["p"].replace(0, 1e-300)), s=15, c="#3B5488",
               edgecolors="black", linewidths=0.3, label="Down")
    for g in hub:
        if g in ra_deg["gene"].values:
            row = ra_deg[ra_deg["gene"] == g].iloc[0]
            ax.annotate(g, (row["log2FC"], -np.log10(max(float(row["p"]), 1e-300))),
                        fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.axhline(-np.log10(0.05), ls="--", lw=0.8, c="black")
    ax.axvline(1, ls="--", lw=0.6, c="#7F7F7F"); ax.axvline(-1, ls="--", lw=0.6, c="#7F7F7F")
    ax.set_xlabel("log2FC (RA-UIP - IPF-UIP)"); ax.set_ylabel("-log10 P")
    ax.set_title("GSE199152 RA-UIP vs IPF-UIP", fontweight="bold")
    ax.legend(frameon=False, loc="upper left")
    style_axis(ax, grid=True)
    save_fig(fig, "GSE199152_volcano_RA_vs_IPF.pdf")

    # Figure 2: hub-gene Spearman correlation network analogue, displayed
    # as a heat map (Fig. 1E / Fig. 2B-D language from the reference paper).
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    sns.heatmap(corr, cmap="vlag", vmin=-1, vmax=1, center=0, annot=True,
                fmt=".2f", annot_kws={"size": 6}, square=True, ax=ax,
                cbar_kws={"label": "Spearman r"}, linewidths=0.3, linecolor="white")
    ax.set_title("Hub-gene correlation (CytoHubba degree analogue)", fontweight="bold")
    style_heatmap_ax(ax); style_cbar(ax.collections[0].colorbar, "Spearman r")
    save_fig(fig, "GSE199152_hub_correlation_heatmap.pdf")
    print("GSE199152 DONE")


if __name__ == "__main__":
    main()