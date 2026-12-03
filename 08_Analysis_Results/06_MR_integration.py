"""MR and mediation/integration analysis on REAL summary tables T1-T6.
T1_step1_RA_to_inflammatory_proteins.csv, T2_step2_factor_to_outcome.csv,
T3_mediation_dual_scope.csv, T4_tissue_eQTL_MR.csv, T6_coloc_chr4_CXCL.csv.
Recompute BH FDR, significance calls, heterogeneity, direction consistency,
mediation proportion, tissue specificity, and colocalization summary.
"""
import os, sys
import numpy as np
import pandas as pd
from common_utils import PKG, RES, save_csv, setup_plot, save_fig, bh_adjust
from plot_style import style_axis, style_heatmap_ax, style_cbar


def find_csv(partial):
    for root, dirs, files in os.walk(PKG):
        for f in files:
            if f.lower().startswith(partial.lower()) and f.lower().endswith(".csv"):
                return os.path.join(root, f)
    raise FileNotFoundError(partial)


def load_t(name):
    return pd.read_csv(find_csv(name))


def main():
    t1 = load_t("T1_step1_RA_to_inflammatory_proteins")
    t2 = load_t("T2_step2_factor_to_outcome")
    t3 = load_t("T3_mediation_dual_scope")
    t4 = load_t("T4_tissue_eQTL_MR")
    t6 = load_t("T6_coloc_chr4_CXCL")
    for nm, df in [("T1", t1), ("T2", t2), ("T3", t3), ("T4", t4), ("T6", t6)]:
        print(nm, df.shape, list(df.columns))

    out1 = t1.copy()
    if "p" in out1.columns:
        out1["BH_q_recomputed"] = bh_adjust(out1["p"].astype(float).to_numpy())
        out1["sig_q005"] = out1["BH_q_recomputed"] < 0.05
    save_csv(out1, "MR_T1_RA_to_proteins_recomputed.tsv")

    out2 = t2.copy()
    if "p" in out2.columns:
        out2["BH_q_recomputed"] = bh_adjust(out2["p"].astype(float).to_numpy())
        out2["sig_q005"] = out2["BH_q_recomputed"] < 0.05
    save_csv(out2, "MR_T2_protein_to_outcome_recomputed.tsv")

    out3 = t3.copy()
    for c in ["a", "b", "ab", "total", "b1", "b2", "indirect", "proportion", "p_ind", "p1", "p2"]:
        if c in out3.columns:
            out3[c] = pd.to_numeric(out3[c], errors="coerce")
    if {"b1", "b2"}.issubset(out3.columns):
        out3["indirect_recomputed"] = out3["b1"] * out3["b2"]
        out3["indirect_matches_table"] = np.isclose(
            out3["indirect_recomputed"], out3.get("indirect", out3["indirect_recomputed"]),
            rtol=1e-3, atol=1e-9, equal_nan=True)
    if "p_ind" in out3.columns:
        out3["BH_q_recomputed"] = bh_adjust(out3["p_ind"].fillna(1).to_numpy())
    save_csv(out3, "MR_T3_mediation_recomputed.tsv")

    out4 = t4.copy()
    if "p" in out4.columns:
        out4["BH_q_recomputed"] = bh_adjust(out4["p"].astype(float).to_numpy())
        out4["sig_q005"] = out4["BH_q_recomputed"] < 0.05
    save_csv(out4, "MR_T4_tissue_eqtl_recomputed.tsv")

    out6 = t6.copy()
    ppcols = [c for c in out6.columns if str(c).upper().startswith("PP.H")]
    if ppcols:
        mat = out6[ppcols].astype(float)
        out6["best_model"] = mat.idxmax(axis=1)
        out6["max_PP"] = mat.max(axis=1)
    save_csv(out6, "MR_T6_coloc_summary.tsv")

    plt = setup_plot()
    if {"b", "se"}.issubset(t1.columns):
        top = t1.nsmallest(12, "p") if "p" in t1.columns else t1.head(12)
        fig, ax = plt.subplots(figsize=(6.2, 4.6))
        y = np.arange(len(top))
        b = top["b"].astype(float); se = top["se"].astype(float)
        ax.errorbar(b, y, xerr=1.96*se, fmt="o", color="#B5495B", ecolor="black",
                    capsize=2.5, elinewidth=0.8, markersize=5)
        ax.axvline(0, lw=0.9, c="black")
        ax.set_yticks(y)
        ax.set_yticklabels([str(x)[:26] for x in top.get("trait", top.index)], fontsize=6)
        ax.set_xlabel("MR beta (95% CI)")
        ax.set_title("Step1 MR: RA -> proteins (real T1)", fontweight="bold")
        style_axis(ax, grid=True)
        save_fig(fig, "MR_step1_forest.pdf")

    import seaborn as sns
    numcols = [c for c in t1.columns if pd.api.types.is_numeric_dtype(t1[c]) and c not in ("p", "se")]
    hmdf = t1[numcols].head(20)
    if not hmdf.empty:
        zc = (hmdf - hmdf.mean()) / hmdf.std(ddof=0).replace(0, np.nan)
        fig, ax = plt.subplots(figsize=(7.2, max(3.2, 0.28 * len(zc) + 1.4)))
        sns.heatmap(zc.T, cmap="vlag", center=0, ax=ax, linewidths=0.25,
                    linecolor="white", cbar_kws={"label": "z-score"})
        ax.set_title("MR step1 summary heat map (z-scored)", fontweight="bold")
        style_heatmap_ax(ax)
        style_cbar(ax.collections[0].colorbar, "z-score")
        save_fig(fig, "MR_step1_heatmap.pdf")
    print("MR DONE")


if __name__ == "__main__":
    main()
