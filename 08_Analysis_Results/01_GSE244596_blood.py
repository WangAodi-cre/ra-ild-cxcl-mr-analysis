"""GSE244596: full analysis on REAL gene-name count matrix.
5 RA-ILD vs 5 RA-nonILD PBMC. Reference: Arthritis Res Ther 2026,
doi 10.1186/s13075-026-03767-0. Exact permutation = C(10,5)=252 splits.
"""
import os, sys
import numpy as np
import pandas as pd
from common_utils import (PUB, RES, cpm_log2, norm_log_deseq, welch_deg,
                          exact_perm_diff, module_zscore, bh_adjust,
                          save_csv, setup_plot, save_fig, IFN_MODULE, TARGETS)
from plot_style import style_axis, style_heatmap_ax, style_cbar

def main():
    path = PUB.replace("08_Public_Data_Expansion_20261118\\public_data",
                       "RR_Submission_Package_ Revised_20261118\\03_Supplementary\\geo")
    f = os.path.join(path, "GSE244596_gene-name.txt.gz")
    if not os.path.exists(f):
        f = os.path.join(PUB, "GSE244596_gene-name.txt.gz")
    print("Loading", f)
    raw = pd.read_csv(f, sep="\t", compression="gzip", index_col=0)
    print("  matrix", raw.shape, "cols:", list(raw.columns))
    groups = np.array(["RA_ILD"]*5 + ["RA_nonILD"]*5)
    labels = pd.Series(groups, index=raw.columns)

    # 1. CPM/log2 and DESeq2-style normalization
    logcpm = cpm_log2(raw)
    logdeseq, sf = norm_log_deseq(raw)
    save_csv(pd.DataFrame({"sample": raw.columns, "group": groups, "sizefactor": sf.values}),
             "GSE244596_sizefactors.tsv")

    # 2. Whole-transcriptome DE (Welch, BH) on DESeq2-normalized log2
    deg = welch_deg(logdeseq, labels, "RA_ILD", "RA_nonILD")
    save_csv(deg, "GSE244596_DEG_full.tsv")
    print("  DEG p<0.05:", int((deg["p"] < 0.05).sum()), 
          "q<0.05:", int((deg["q"] < 0.05).sum()))

    # 3. Target chemokine genes: exact permutation (252 splits)
    perm_rows = []
    for g in TARGETS:
        if g not in logcpm.index:
            continue
        vals = logcpm.loc[g].to_numpy()
        obs, p, n = exact_perm_diff(vals, groups, "RA_ILD", "RA_nonILD")
        perm_rows.append((g, obs, p, n))
    perm = pd.DataFrame(perm_rows, columns=["gene", "log2FC_RAILD_minus_control", "exact_perm_p", "n_perm"])
    perm["BH_q"] = bh_adjust(perm["exact_perm_p"].to_numpy())
    save_csv(perm, "GSE244596_target_genes_exact_perm.tsv")

    # 4. IFN module score exact permutation
    score, present = module_zscore(logcpm, IFN_MODULE)
    obs, p, n = exact_perm_diff(score.to_numpy(), groups, "RA_ILD", "RA_nonILD")
    save_csv(pd.DataFrame([{"module": "IFN", "genes": ",".join(present),
                            "log2diff_z": obs, "exact_perm_p": p, "n_perm": n}]),
             "GSE244596_IFN_module_exact_perm.tsv")
    print("  IFN module: diff_z=%.4f p=%.4f (n=%d)" % (obs, p, n))

    # 5. Figures: volcano + target heatmap + IFN module box
    plt = setup_plot()
    import seaborn as sns

    # Figure 1: volcano with the framed-axis style of the reference paper.
    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    ax.scatter(deg["log2FC"], -np.log10(deg["p"].replace(0, 1e-300)), s=7, c="#BFBFBF", alpha=0.6)
    sig = deg[(deg["p"] < 0.05) & (deg["log2FC"].abs() > 1)]
    ax.scatter(sig["log2FC"], -np.log10(sig["p"].replace(0, 1e-300)), s=14, c="#B5495B",
               edgecolors="black", linewidths=0.3)
    ax.axhline(-np.log10(0.05), ls="--", lw=0.8, c="black")
    ax.axvline(1, ls="--", lw=0.6, c="#7F7F7F"); ax.axvline(-1, ls="--", lw=0.6, c="#7F7F7F")
    ax.set_xlabel("log2FC (RA-ILD - RA-nonILD)"); ax.set_ylabel("-log10 P")
    ax.set_title("GSE244596 whole-transcriptome DE", fontweight="bold")
    style_axis(ax, grid=True)
    save_fig(fig, "GSE244596_volcano.pdf")

    # Figure 2: target-gene z-score heatmap; red-blue divergent scale,
    # matching the NES heat-map language of the reference paper.
    hgenes = [g for g in TARGETS if g in logcpm.index][:12]
    z = logcpm.loc[hgenes]
    z = z.sub(z.mean(axis=1), axis=0).div(z.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    fig, ax = plt.subplots(figsize=(7.2, 4.6))
    sns.heatmap(z, cmap="vlag", vmin=-2.5, vmax=2.5, center=0, ax=ax,
                cbar_kws={"label": "z-score"}, linewidths=0.3, linecolor="white")
    ax.set_title("GSE244596 target genes (CPM log2 z-score)", fontweight="bold")
    style_heatmap_ax(ax); style_cbar(ax.collections[0].colorbar, "z-score")
    save_fig(fig, "GSE244596_target_heatmap.pdf")
    print("GSE244596 DONE")


if __name__ == "__main__":
    main()