#!/usr/bin/env python3
"""Figure 3: whole-genome virulence-gene burden by sequence type (read-based MLST).

Per-genome virulence-gene counts are taken from the whole-genome ABRicate
ecoli_vf output (one TSV per isolate, gene in column 6); the count is the number
of DISTINCT genes per genome, identical to N_ecoli_vf_genes_present in Supp
File 5. Sequence types come from results/mlst_reads/st_final.tsv (single-locus
variants / recA-unresolved members folded into the parent ST; the one untypeable
genome shown separately).

Input options (one required):
  --abricate_dir   directory of ABRicate ecoli_vf TSVs (preferred, reproducible)
  --vf             a precomputed table with Isolate + N_ecoli_vf_genes_present
"""
from __future__ import annotations
import argparse, glob, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import numpy as np

LABEL_FS, TICK_FS, TITLE_FS, ANN_FS = 12, 11, 13, 9


def count_distinct_genes(tsv_path: str) -> int:
    genes = set()
    with open(tsv_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 6:
                genes.add(parts[5])
    return len(genes)


def load_counts(args) -> pd.DataFrame:
    if args.abricate_dir:
        tsvs = sorted(glob.glob(os.path.join(args.abricate_dir, "*.tsv")))
        if not tsvs:
            raise SystemExit(f"no TSVs in {args.abricate_dir}")
        rows = [(os.path.basename(t)[:-4] if t.endswith(".tsv") else os.path.basename(t),
                 count_distinct_genes(t)) for t in tsvs]
        return pd.DataFrame(rows, columns=["Isolate", "n_vf"])
    if args.vf.lower().endswith((".xlsx", ".xls")):
        df = pd.read_excel(args.vf)
    else:
        df = pd.read_csv(args.vf, sep=None, engine="python")
    col = "N_ecoli_vf_genes_present"
    if col not in df.columns:
        raise SystemExit(f"column {col} not in {args.vf}; columns={list(df.columns)}")
    return df[["Isolate", col]].rename(columns={col: "n_vf"})


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--abricate_dir", default="results/abricate/ecoli_vf",
                    help="directory of whole-genome ABRicate ecoli_vf TSVs")
    ap.add_argument("--vf", default="", help="precomputed Isolate/N_ecoli_vf_genes_present table")
    ap.add_argument("--st", default="results/mlst_reads/st_final.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--outfile_base", default="Fig3_Virulence_burden_by_ST")
    args = ap.parse_args()
    if args.vf:
        args.abricate_dir = ""

    vf = load_counts(args)
    stf = pd.read_csv(args.st, sep="\t")
    stf["ST"] = stf["ST_short"].str.replace("*", "", regex=False).replace({"UT": "Untypeable"})
    m = vf.merge(stf[["Isolate", "ST"]], on="Isolate", how="left")
    if m["ST"].isna().any():
        raise SystemExit(f"isolates without ST mapping: {m[m.ST.isna()].Isolate.tolist()}")

    order = m.groupby("ST")["n_vf"].count().sort_values(ascending=False)
    sts = [s for s in order.index if s != "Untypeable"] + (["Untypeable"] if "Untypeable" in order.index else [])

    os.makedirs(args.outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(max(8, 0.85 * len(sts) + 2), 5.2))
    rng = np.random.default_rng(0)
    for i, s in enumerate(sts):
        vals = m.loc[m.ST == s, "n_vf"].values
        x = np.full(len(vals), i, dtype=float) + rng.uniform(-0.12, 0.12, len(vals))
        ax.scatter(x, vals, s=28, color="#2c6fbb", edgecolor="black", linewidth=0.3, zorder=3, alpha=0.85)
        med = float(np.median(vals))
        ax.plot([i - 0.25, i + 0.25], [med, med], color="#c0392b", linewidth=2, zorder=4)
        ax.text(i, max(vals) + 2, f"n={len(vals)}", ha="center", va="bottom", fontsize=ANN_FS, color="#555555")

    ax.set_xticks(range(len(sts)))
    ax.set_xticklabels(sts, rotation=45, ha="right", fontsize=TICK_FS)
    ax.set_ylabel("Virulence genes per genome (ecoli_vf)", fontsize=LABEL_FS)
    ax.set_xlabel("Sequence type", fontsize=LABEL_FS)
    ax.set_title("Virulence-gene burden by sequence type (read-based MLST; n=%d)" % len(m), fontsize=TITLE_FS)
    ax.tick_params(axis="y", labelsize=TICK_FS)
    ax.margins(y=0.12)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.plot([], [], color="#c0392b", linewidth=2, label="per-ST median")
    ax.legend(fontsize=TICK_FS, frameon=False, loc="upper right")

    for ext in ("pdf", "svg", "png"):
        out = os.path.join(args.outdir, f"{args.outfile_base}.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print("Wrote", out)
    print("\nSource:", "ABRicate dir " + args.abricate_dir if args.abricate_dir else "table " + args.vf)
    print("Overall median per-genome virulence genes:", float(np.median(m["n_vf"])))
    print("Per-ST median:")
    for s in sts:
        vals = m.loc[m.ST == s, "n_vf"].values
        print("  %-11s n=%-2d median=%g" % (s, len(vals), float(np.median(vals))))


if __name__ == "__main__":
    main()
