#!/usr/bin/env python3
"""Figure 2 (replacement): E. coli phylogroup distribution.

Replaces the withdrawn Kaptive capsule figure (reviewer R1.4). Bars show the
number of isolates per Clermont phylogroup; if a Pathotype_call column is
present in the typing summary, bars are stacked by pathotype.
"""
from __future__ import annotations
import argparse, os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TITLE_FS, LABEL_FS, TICK_FS, LEG_FS = 14, 12, 11, 10


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", default="results/typing/typing_summary.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--outfile_base", default="Fig2_Phylogroup_distribution")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    df = pd.read_csv(args.summary, sep="\t")
    df["Phylogroup"] = df["Phylogroup"].fillna("Unknown").replace({"-": "Unknown"})

    order = sorted(df["Phylogroup"].unique(),
                   key=lambda x: (x in ("Unknown", "NA", "cryptic"), str(x)))

    fig, ax = plt.subplots(figsize=(max(7, 0.9 * len(order) + 3), 5))
    has_patho = "Pathotype_call" in df.columns and df["Pathotype_call"].replace("-", np.nan).notna().any()

    if has_patho:
        pt = df.copy()
        pt["Pathotype_call"] = pt["Pathotype_call"].fillna("Unassigned").replace({"-": "Unassigned"})
        ct = pt.groupby(["Phylogroup", "Pathotype_call"]).size().unstack(fill_value=0).reindex(order)
        bottom = np.zeros(len(ct))
        for col in ct.columns:
            ax.bar(ct.index, ct[col].to_numpy(), bottom=bottom, label=str(col))
            bottom += ct[col].to_numpy()
        ax.legend(title="Pathotype", fontsize=LEG_FS, title_fontsize=LEG_FS)
    else:
        counts = df["Phylogroup"].value_counts().reindex(order, fill_value=0)
        ax.bar(counts.index, counts.to_numpy())

    ax.set_xlabel("Clermont phylogroup", fontsize=LABEL_FS)
    ax.set_ylabel("Number of isolates", fontsize=LABEL_FS)
    ax.set_title("E. coli phylogroup distribution (n=%d)" % len(df), fontsize=TITLE_FS)
    ax.tick_params(axis="both", labelsize=TICK_FS)

    for ext in ("pdf", "svg", "png"):
        out = os.path.join(args.outdir, f"{args.outfile_base}.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print("Wrote", out)


if __name__ == "__main__":
    main()
