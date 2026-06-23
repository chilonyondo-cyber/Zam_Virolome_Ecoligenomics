#!/usr/bin/env python3
"""Figure 4: plasmid replicons (PlasmidFinder) + key virulence markers (heatmap).

Regenerated to address reviewer comment R1.6 (Figure 4 text too small).
Analysis unchanged; only rendering enlarged: bigger fonts, wider canvas per
isolate, bbox_inches='tight', and a PNG written alongside PDF/SVG.
"""
from __future__ import annotations
import argparse, glob, os
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

XTICK_FS, YTICK_FS, TITLE_FS, LABEL_FS, CBAR_FS = 9, 11, 13, 12, 11
PER_ISO_W = 0.45


def read_abricate_genes(tsv_path: str) -> set:
    genes = set()
    with open(tsv_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 6:
                genes.add(parts[5])
    return genes


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--plasmid_dir", default="results/abricate/plasmidfinder_genomes")
    ap.add_argument("--key_matrix", default="results/virulence_summary/key_gene_matrix.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--top_replicons", type=int, default=12)
    ap.add_argument("--outfile_base", default="Fig4_Plasmid_replicons_and_key_virulence")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    tsvs = sorted(glob.glob(os.path.join(args.plasmid_dir, "*.tsv")))
    if not tsvs:
        raise SystemExit(f"No plasmidfinder TSVs found in {args.plasmid_dir}")

    isolates = [os.path.basename(p).replace(".tsv", "") for p in tsvs]
    iso_to_rep = {iso: read_abricate_genes(p) for iso, p in zip(isolates, tsvs)}

    all_reps = sorted({g for s in iso_to_rep.values() for g in s})
    rep_counts = {r: sum(r in iso_to_rep[i] for i in isolates) for r in all_reps}
    top_reps = [r for r, _ in sorted(rep_counts.items(), key=lambda x: x[1], reverse=True)[:args.top_replicons]]

    key_df = None
    vir_cols = []
    if os.path.exists(args.key_matrix):
        key_df = pd.read_csv(args.key_matrix, sep="\t").set_index("Isolate")
        vir_cols = [c for c in ["aggR", "aatA", "aatP", "stx2A", "eae"] if c in key_df.columns]

    rows = top_reps + vir_cols
    mat = np.zeros((len(rows), len(isolates)), dtype=int)
    for j, iso in enumerate(isolates):
        reps = iso_to_rep[iso]
        for i, rep in enumerate(top_reps):
            mat[i, j] = 1 if rep in reps else 0
        if key_df is not None:
            for k, col in enumerate(vir_cols):
                mat[len(top_reps) + k, j] = int(key_df.loc[iso, col]) if iso in key_df.index else 0

    cmap = ListedColormap(["#440154", "#FDE725"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5], cmap.N)

    fig = plt.figure(figsize=(max(12, PER_ISO_W * len(isolates)), 0.45 * len(rows) + 2.5))
    ax = fig.add_subplot(1, 1, 1)
    im = ax.imshow(mat, aspect="auto", cmap=cmap, norm=norm, interpolation="nearest")
    ax.set_yticks(np.arange(len(rows)))
    ax.set_yticklabels(rows, fontsize=YTICK_FS)
    ax.set_xticks(np.arange(len(isolates)))
    ax.set_xticklabels(isolates, rotation=90, fontsize=XTICK_FS)
    ax.set_xlabel("Isolate", fontsize=LABEL_FS)
    ax.set_title("Plasmid replicons (top %d) and key virulence markers (present/absent)" % len(top_reps),
                 fontsize=TITLE_FS)
    cbar = fig.colorbar(im, ax=ax, fraction=0.02, pad=0.02, ticks=[0, 1])
    cbar.ax.set_yticklabels(["Absent (0)", "Present (1)"], fontsize=CBAR_FS)

    for ext in ("pdf", "svg", "png"):
        out = os.path.join(args.outdir, f"{args.outfile_base}.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print("Wrote", out)


if __name__ == "__main__":
    main()
