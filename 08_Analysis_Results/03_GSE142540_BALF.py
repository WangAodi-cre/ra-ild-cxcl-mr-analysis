"""GSE142540 BALF alveolar macrophage: secondary analysis of REAL tabulated
results (RAW.tar absent locally). Reference: BALF alveolar macrophages.
Uses S16 module results + S18 mechanistic evidence matrix; no fabricated
single-cell counts. All statistics below are recomputed from real tables."""
import os, sys
import numpy as np
import pandas as pd
from scipy import stats
from common_utils import PKG, RES, save_csv, setup_plot, save_fig, bh_adjust
from plot_style import CAT, style_axis, style_heatmap_ax, style_cbar


def find_file(partial):
    for root, dirs, files in os.walk(PKG):
        for f in files:
            if partial.lower() in f.lower():
                return os.path.join(root, f)
    raise FileNotFoundError(partial)


def main():
    s16 = find_file("S16_GSE142540_BALF_module_results")
    s18 = find_file("S18_mechanistic_evidence_matrix")
    print("Loading", os.path.basename(s16), "and", os.path.basename(s18))
    df = pd.read_csv(s16, sep="\t")
    mech = pd.read_csv(s18, sep="\t")
    print("  S16", df.shape, "S18", mech.shape)
    print("  S16 columns:", list(df.columns))
    print("  S18 columns:", list(mech.columns))
    print(df.head().to_string(index=False))
