#!/usr/bin/env python3
"""Figure 5: prophage burden + prophage-linked virulence (binary heatmap).

Regenerated to address reviewer comment R1.6 (Figure 5 axis text too small).
Analysis is unchanged; only the rendering is enlarged:
- larger isolate (x) tick labels and y labels
- wider figure so 36 rotated labels are legible
- larger titles, axis labels and colourbar labels
- bbox_inches='tight' so nothing is clipped
"""
from __future__ import annotations
import argparse, os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

GENES = ["iss2", "sitA", "sitB", "sitC", "sitD", "ompT"]

# ---- rendering controls (the R1.6 fix) ----
XTICK_FS = 9
YTICK_FS = 12
TITLE_FS = 14
LABEL_FS = 12
CBAR_FS = 11
PER_ISO_W = 0.45     # was 0.35; widens the canvas per isolate


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--outfile_base", default="Fig5_Prophage_burden_and_virulence")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    df = pd.read_csv(args.matrix, sep="\t")
    for g in GENES:
        if g not in df.columns:
            df[g] = 0

    df["is_eaec"] = df["Pathotype_call"].fillna("").astype(str).str.contains("EAEC")
    df["ST_sort"] = df["ST"].astype(str).replace({"-": "999999"})
    df = df.sort_values(["is_eaec", "ST_sort", "Isolate"],
                        ascending=[False, True, True]).reset_index(drop=True)

    isolates = df["Isolate"].tolist()
    heat = df[GENES].to_numpy(dtype=int).T

    cmap = ListedColormap(["#440154", "#FDE725"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)

    fig = plt.figure(figsize=(max(12, PER_ISO_W * len(isolates)), 7))
    gs = fig.add_gridspec(2, 1, height_ratios=[1, 2], hspace=0.30)

    ax1 = fig.add_subplot(gs[0, 0])
    ax1.bar(np.arange(len(isolates)), df["N_prophages"].to_numpy())
    ax1.set_ylabel("No. prophage regions", fontsize=LABEL_FS)
    ax1.set_xticks([])
    ax1.set_title("Prophage burden per assembly", fontsize=TITLE_FS)
    ax1.tick_params(axis="y", labelsize=YTICK_FS)

    ax2 = fig.add_subplot(gs[1, 0])
    im = ax2.imshow(heat, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    ax2.set_yticks(np.arange(len(GENES)))
    ax2.set_yticklabels(GENES, fontsize=YTICK_FS, fontstyle="italic")
    ax2.set_xticks(np.arange(len(isolates)))
    ax2.set_xticklabels(isolates, rotation=90, fontsize=XTICK_FS)
    ax2.set_xlabel("Isolate", fontsize=LABEL_FS)
    ax2.set_title("Prophage-linked virulence genes (present/absent)", fontsize=TITLE_FS)

    cbar = fig.colorbar(im, ax=ax2, fraction=0.02, pad=0.02, ticks=[0, 1])
    cbar.ax.set_yticklabels(["Absent (0)", "Present (1)"], fontsize=CBAR_FS)

    for ext in ("pdf", "svg", "png"):
        out = os.path.join(args.outdir, f"{args.outfile_base}.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print("Wrote", out)


if __name__ == "__main__":
    main()
