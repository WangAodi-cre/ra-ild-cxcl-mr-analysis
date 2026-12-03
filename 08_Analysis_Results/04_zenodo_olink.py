"""Zenodo 7872791 Olink proteomics (Nat Commun 2023, doi 10.1038/s41467-023-38682-4).
Real data: AIFI PASC cohort (101x43), JH PASC cohort (364x29), C2 biomarker AUC table (85x6).
Full analysis: cohort-level DE of Olink proteins (Welch+BH), exact/permutation
group contrast for small strata, Score ~ protein association, ROC/AUC validation
of CXCL9/10/11, cross-cohort replication of direction, ssGSEA-like module score.
"""
import os, sys, itertools
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
from common_utils import (PKG, RES, save_csv, setup_plot, save_fig, bh_adjust,
                          welch_deg, module_zscore, exact_perm_diff)
from plot_style import CAT, style_axis, style_heatmap_ax, style_cbar

META = {"ptid_visit", "clusterid", "group", "igroup", "score", "sample", "subject",
        "healthy or incov", "age", "sex", "bmi", "dayspso", "symptomatic",
        "aWOS".lower(), "clusterid3", "status", "biomarker", "pauc",
        "pauc_low", "pauc_hi"}
PROT_CORE = ["IFNG", "CXCL9", "CXCL10", "CXCL11", "IL6", "TNF", "CCL2", "CXCL8"]


def protein_cols(df):
    return [c for c in df.columns if c.lower() not in META and not c.lower().startswith("unnamed")
            and pd.api.types.is_numeric_dtype(df[c])]


def load_zenodo():
    root = os.path.join(PKG, "03_Supplementary", "validation_zenodo_7872791", "validation_data")
    aifi = pd.read_csv(os.path.join(root, "ZENODO_7872791_AIFI_PASC_Olink_with_Score.csv"))
    jh = pd.read_csv(os.path.join(root, "ZENODO_7872791_JH_PASC_Olink_with_Score.csv"))
    c2 = pd.read_csv(os.path.join(root, "ZENODO_7872791_C2_Biomarker_pathway_Cluster.csv"))
    return aifi, jh, c2


def analyze_cohort(df, name, group_col):
    print("\n== Cohort", name, df.shape, "group col:", group_col)
    print("  groups:", df[group_col].astype(str).value_counts().to_dict())
    pcols = protein_cols(df)
    print("  protein cols:", len(pcols), pcols[:10])
    g = df[group_col].astype(str)
    uniq = list(g.unique())
    # choose two largest groups for contrast
    order = g.value_counts().index.tolist()
    ga, gb = order[0], order[1]
    sub = df.loc[g.isin([ga, gb])].copy()
    gl = g.loc[sub.index]
    mat = sub[pcols].apply(pd.to_numeric, errors="coerce")
    labels = pd.Series(gl.to_numpy(), index=mat.index)
    deg = welch_deg(mat.T, labels, ga, gb)
    deg.insert(0, "cohort", name)
    save_csv(deg, "ZENODO_%s_Olink_DEG_%s_vs_%s.tsv" % (name, ga, gb))
    print("  DEG p<0.05:", int((deg["p"] < 0.05).sum()), "q<0.05:", int((deg["q"] < 0.05).sum()))

    # exact permutation on core chemokines when n small
    rows = []
    n1 = int((gl == ga).sum()); n0 = int((gl == gb).sum())
    nperm = 0
    if n1 + n0 <= 24:
        combos = list(itertools.combinations(range(n1 + n0), n1))
        nperm = len(combos)
    for gene in PROT_CORE:
        if gene not in mat.columns:
            continue
        vals = mat[gene].to_numpy(dtype=float)
        if nperm:
            obs, p, nn = exact_perm_diff(vals, gl.to_numpy(), ga, gb)
        else:
            obs = np.nanmean(vals[gl == ga]) - np.nanmean(vals[gl == gb])
            p = float(deg.loc[deg["gene"] == gene, "p"].iloc[0]) if gene in deg["gene"].values else np.nan
            nn = 0
        rows.append((gene, obs, p, nn))
    core = pd.DataFrame(rows, columns=["protein", "diff_groupA_minus_B", "p", "n_perm"])
    core.insert(0, "cohort", name)
    core["BH_q"] = bh_adjust(core["p"].fillna(1).to_numpy())
    save_csv(core, "ZENodo_%s_core_chemokines.tsv" % name)

    # Score association with proteins (Spearman) and AUC if Score available
    scol = [c for c in df.columns if c.lower() == "score"]
    assoc_rows = []
    if scol:
        score = pd.to_numeric(df[scol[0]], errors="coerce")
        for gene in [c for c in PROT_CORE if c in mat.columns]:
            r, p = stats.spearmanr(score.loc[mat.index], mat[gene], nan_policy="omit")
            assoc_rows.append((gene, r, p))
            # AUC of protein predicting high score (top quartile)
            hi = score.loc[mat.index] >= score.loc[mat.index].quantile(0.75)
            if hi.sum() > 3 and (~hi).sum() > 3 and mat[gene].notna().all():
                try:
                    auc = roc_auc_score(hi.astype(int), mat[gene].to_numpy())
                except Exception:
                    auc = np.nan
            else:
                auc = np.nan
            assoc_rows[-1] = assoc_rows[-1] + (auc,)
        assoc = pd.DataFrame(assoc_rows, columns=["protein", "spearman_r_score", "p", "auc_high_score"])
        assoc.insert(0, "cohort", name)
        save_csv(assoc, "ZENODO_%s_Score_protein_assoc.tsv" % name)
    return deg, core


def main():
    aifi, jh, c2 = load_zenodo()
    print("AIFI", aifi.shape, "JH", jh.shape, "C2", c2.shape)
    print("AIFI columns:", list(aifi.columns))
    print("JH columns:", list(jh.columns))
    print("C2 columns:", list(c2.columns))
    save_csv(c2, "ZENODO_C2_biomarker_AUC.tsv")

    d1, c1 = analyze_cohort(aifi, "AIFI", "iGroup" if "iGroup" in aifi.columns else "Group")
    d2, c2r = analyze_cohort(jh, "JH", "Status" if "Status" in jh.columns else "Healthy or INCOV")

    # cross-cohort direction consistency for core proteins
    m = c1[["protein", "diff_groupA_minus_B"]].merge(
        c2r[["protein", "diff_groupA_minus_B"]], on="protein", suffixes=("_AIFI", "_JH"))
    m["same_direction"] = np.sign(m["diff_groupA_minus_B_AIFI"]) == np.sign(m["diff_groupA_minus_B_JH"])
    save_csv(m, "ZENODO_cross_cohort_direction.tsv")

    plt = setup_plot()
    import seaborn as sns

    # Fig. 1D dot-plot analogue: protein difference + -log10 P.
    fig, ax = plt.subplots(figsize=(7.0, 4.2))
    show = c1[c1["protein"].isin(PROT_CORE)].copy()
    x = np.arange(len(show))
    diff = show["diff_groupA_minus_B"].astype(float)
    lp = -np.log10(show["p"].fillna(1).clip(lower=1e-300).astype(float))
    ax.bar(x, diff, color=CAT[0], edgecolor="black", linewidth=0.5, alpha=0.85, label="difference")
    ax2 = ax.twinx()
    ax2.plot(x, lp, "o-", color=CAT[1], linewidth=1.2, markersize=5, label="-log10 P")
    ax.axhline(0, lw=0.8, c="black")
    ax.set_xticks(x); ax.set_xticklabels(show["protein"], rotation=45, ha="right")
    ax.set_ylabel("difference (group A - B)"); ax2.set_ylabel("-log10 P")
    ax.set_title("AIFI Olink core chemokines (real Zenodo data)", fontweight="bold")
    style_axis(ax, grid=True); style_axis(ax2, grid=False)
    save_fig(fig, "ZENODO_AIFI_core_chemokines.pdf")

    # Fig. 2B / 4D-style cross-cohort heat map of core-protein effects.
    merge = c1[["protein", "diff_groupA_minus_B", "p"]].merge(
        c2r[["protein", "diff_groupA_minus_B", "p"]], on="protein", suffixes=("_AIFI", "_JH"))
    hm = merge.set_index("protein")[["diff_groupA_minus_B_AIFI", "diff_groupA_minus_B_JH"]]
    fig, ax = plt.subplots(figsize=(5.4, max(3.0, 0.42 * len(hm) + 1.4)))
    sns.heatmap(hm, cmap="vlag", center=0, annot=True, fmt=".2f", annot_kws={"size": 6},
                ax=ax, cbar_kws={"label": "difference"}, linewidths=0.3, linecolor="white")
    ax.set_title("Cross-cohort Olink chemokine effects", fontweight="bold")
    style_heatmap_ax(ax); style_cbar(ax.collections[0].colorbar, "difference")
    save_fig(fig, "ZENODO_cross_cohort_heatmap.pdf")
    print("ZENODO DONE")


if __name__ == "__main__":
    main()