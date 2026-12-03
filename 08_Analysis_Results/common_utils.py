"""Shared utilities for real-data analysis, RR project 2026-11-20."""
import os, sys, gzip, csv
import numpy as np
import pandas as pd
from scipy import stats

sys.stdout.reconfigure(encoding="utf-8")

BASE = r"G:\Gutai 3\RR_Submission_20261117"
PKG = BASE + r"\RR_Submission_Package_ Revised_20261118"
PUB = BASE + r"\08_Public_Data_Expansion_20261118\public_data"
OUT = PKG + r"\analysis_real_20261120"
RES = OUT + r"\results"
FIG = OUT + r"\figures"

TARGETS = ["CXCL9", "CXCL10", "CXCL11", "IFNG", "GBP1", "IDO1", "JAK2", "STAT1",
           "THBS2", "TIMP1", "POSTN", "CD19", "SMAD3", "SMAD7", "TGIF1"]
IFN_MODULE = ["CXCL9", "CXCL10", "CXCL11", "IFNG", "GBP1", "IDO1", "STAT1", "IRF9", "SAMD9L", "DDX58"]
FIB_MODULE = ["THBS2", "TIMP1", "POSTN", "SMAD3", "SMAD7", "TGIF1", "TGFB1"]


def ensure_dirs():
    for d in (OUT, RES, FIG):
        os.makedirs(d, exist_ok=True)


def read_gz_table(path, sep="\t", **kw):
    return pd.read_csv(path, sep=sep, compression="gzip", **kw)


def cpm_log2(counts):
    """counts: genes x samples DataFrame of raw counts."""
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    counts = counts[counts.sum(axis=1) > 0]
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    return np.log2(cpm + 1)


def deseq2_sizefactor(counts):
    """Median-of-ratios size factors (DESeq2 style)."""
    counts = counts.apply(pd.to_numeric, errors="coerce").fillna(0)
    nz = counts[(counts > 0).all(axis=1)]
    if nz.empty:
        return pd.Series(1.0, index=counts.columns)
    loggm = np.log(nz).mean(axis=1)
    sf = np.exp((np.log(nz).sub(loggm, axis=0)).median(axis=0))
    return sf


def norm_log_deseq(counts):
    sf = deseq2_sizefactor(counts)
    norm = counts.div(sf, axis=1)
    return np.log2(norm + 1), sf


def bh_adjust(p):
    p = np.asarray(p, dtype=float)
    ok = ~np.isnan(p)
    out = np.full(p.shape, np.nan)
    pv = p[ok]
    if pv.size == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order]
    q = ranked * len(ranked) / (np.arange(len(ranked)) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    fixed = np.empty_like(q)
    fixed[order] = np.minimum(q, 1)
    out[ok] = fixed
    return out


def welch_deg(mat, labels, group_a, group_b):
    """Per-gene Welch t-test; mat genes x samples, labels aligned to columns."""
    a = mat.loc[:, labels == group_a].to_numpy()
    b = mat.loc[:, labels == group_b].to_numpy()
    with np.errstate(all="ignore"):
        t, p = stats.ttest_ind(a, b, axis=1, equal_var=False)
    lfc = a.mean(axis=1) - b.mean(axis=1)
    df = pd.DataFrame({"gene": mat.index, "log2FC": lfc, "t": t, "p": p})
    df["q"] = bh_adjust(df["p"].to_numpy())
    return df.sort_values("p").reset_index(drop=True)


def exact_perm_diff(values, labels, group_a, group_b, max_perm=None):
    """Exact two-sided permutation on mean difference of a module score."""
    import itertools
    values = np.asarray(values, dtype=float)
    labels = np.asarray(labels)
    n_a = int((labels == group_a).sum())
    obs = values[labels == group_a].mean() - values[labels == group_b].mean()
    combos = itertools.combinations(range(len(values)), n_a)
    null = []
    for i, idx in enumerate(combos):
        if max_perm and i >= max_perm:
            break
        mask = np.zeros(len(values), dtype=bool)
        mask[list(idx)] = True
        null.append(values[mask].mean() - values[~mask].mean())
    null = np.asarray(null)
    p = (np.abs(null) >= abs(obs) - 1e-12).mean()
    return obs, p, len(null)


def module_zscore(mat, genes):
    """Row-wise z-score then mean of present module genes per sample."""
    present = [g for g in genes if g in mat.index]
    sub = mat.loc[present]
    z = sub.sub(sub.mean(axis=1), axis=0).div(sub.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
    return z.mean(axis=0), present


def save_csv(df, name, index=False):
    path = os.path.join(RES, name)
    df.to_csv(path, sep="\t", index=index)
    print("  saved", path)
    return path


PLOT_DPI = 1200
FONT_FAMILY = "Times New Roman"
PAPER_COLORS = ["#3B5488", "#B5495B", "#E69F00", "#009E73", "#56B4E9", "#7F7F7F", "#6A4C93"]


def setup_plot():
    """Journal-style plotting defaults: Times New Roman, 1200 dpi, vector PDF."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib import font_manager as fm
    font_path = r"C:WindowsFonts	imes.ttf"
    if os.path.exists(font_path):
        fm.fontManager.addfont(font_path)
        fam = fm.FontProperties(fname=font_path).get_name()
    else:
        fam = FONT_FAMILY
    plt.rcParams.update({
        "font.family": "serif",
        "font.serif": [fam, "Times New Roman", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 8,
        "axes.titlesize": 9,
        "axes.labelsize": 8,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.linewidth": 0.8,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "figure.dpi": PLOT_DPI,
        "savefig.dpi": PLOT_DPI,
        "savefig.facecolor": "white",
        "figure.facecolor": "white",
    })
    return plt


def save_fig(fig, name):
    """Save a vector PDF (Times New Roman embedded as Type42) plus a
    raster PNG rendered at exactly 1200 dpi for reviewers/journals that
    require a fixed-resolution bitmap."""
    path = os.path.join(FIG, name)
    fig.savefig(path, bbox_inches="tight", dpi=PLOT_DPI, facecolor="white")
    png_path = os.path.splitext(path)[0] + ".png"
    fig.savefig(png_path, bbox_inches="tight", dpi=PLOT_DPI, facecolor="white")
    plt = sys.modules.get("matplotlib.pyplot")
    if plt:
        plt.close(fig)
    print("  saved", path, "+", os.path.basename(png_path), "@%ddpi" % PLOT_DPI)
    return path