""""Journal-style plotting helpers for the RR project.
Design language reverse-engineered from the reference single-cell paper
(Fang et al., Translational Oncology 2026, doi:10.1016/j.tranon.2026.102784):
bold framed axes, inward ticks, restrained categorical palette, divergent
red-blue heat maps, clear title/label hierarchy. All text Times New Roman;
all figures exported at 1200 dpi via common_utils.save_fig.
"""
import numpy as np

# Restrained, colour-blind-friendly categorical palette used across figures.
CAT = ["#3B5488", "#B5495B", "#E69F00", "#009E73", "#56B4E9", "#7F7F7F", "#6A4C93"]
GROUP = {"case": "#B5495B", "control": "#3B5488", "sig_up": "#B5495B",
         "sig_dn": "#3B5488", "neutral": "#BFBFBF"}


def style_axis(ax, grid=False):
    """Apply the heavy black frame / inward ticks look of the reference paper."""
    ax.set_axisbelow(True)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(1.1)
        spine.set_color("black")
    ax.tick_params(axis="both", which="major", direction="in", length=3.5,
                   width=0.9, colors="black", labelsize=7)
    ax.tick_params(axis="both", which="minor", direction="in", length=2, width=0.6)
    if grid:
        ax.grid(True, linestyle="--", linewidth=0.5, color="#B0B0B0", alpha=0.6)


def style_heatmap_ax(ax):
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(1.0)
        spine.set_color("black")
    ax.tick_params(axis="both", labelsize=7, colors="black")


def style_cbar(cbar, label=None):
    cbar.outline.set_linewidth(1.0)
    cbar.ax.tick_params(labelsize=7, width=0.8, length=3)
    if label:
        cbar.set_label(label, fontsize=8)


def volcano(ax, df, fc_col="log2FC", p_col="p", q_col="q",
            title="", xlabel=None, lfc_thr=1.0, p_thr=0.05,
            highlight=None, label_genes=False):
    """Publication-style volcano plot from a DEG DataFrame."""
    lfc = df[fc_col].astype(float)
    lp = -np.log10(df[p_col].astype(float).clip(lower=1e-300))
    ax.scatter(lfc, lp, s=8, c=GROUP["neutral"], alpha=0.55,
               edgecolors="none", rasterized=False, zorder=1)
    sig = df[(df[p_col].astype(float) < p_thr) & (lfc.abs() > lfc_thr)]
    up = sig[lfc.loc[sig.index] > 0]; dn = sig[lfc.loc[sig.index] <= 0]
    ax.scatter(lfc.loc[up.index], lp.loc[up.index], s=14, c=GROUP["sig_up"],
               edgecolors="black", linewidths=0.3, zorder=2, label="Up")
    ax.scatter(lfc.loc[dn.index], lp.loc[dn.index], s=14, c=GROUP["sig_dn"],
               edgecolors="black", linewidths=0.3, zorder=2, label="Down")
    ax.axhline(-np.log10(p_thr), ls="--", lw=0.8, c="black", zorder=0)
    ax.axvline(lfc_thr, ls="--", lw=0.6, c="#7F7F7F", zorder=0)
    ax.axvline(-lfc_thr, ls="--", lw=0.6, c="#7F7F7F", zorder=0)
    ax.set_xlabel(xlabel or "log2 fold change"); ax.set_ylabel("-log10 P")
    if title: ax.set_title(title, fontweight="bold")
    if label_genes and highlight:
        for g in highlight:
            if g in df["gene"].values:
                r = df[df["gene"] == g].iloc[0]
                ax.annotate(g, (r[fc_col], -np.log10(max(float(r[p_col]), 1e-300))),
                            fontsize=6, xytext=(3, 3), textcoords="offset points")
    style_axis(ax, grid=True)
    return ax
