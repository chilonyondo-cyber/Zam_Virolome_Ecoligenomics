#!/usr/bin/env python3
"""Figure 1: sequence-type distribution (read-based Achtman MLST).

Reads results/mlst_reads/st_final.tsv (from script 23). Single-locus variants
and recA-unresolved members (ST69*, ST617*) are grouped with their parent ST
for the distribution; the precise per-isolate status is in Table S1. The one
untypeable isolate is shown as a separate 'Untypeable' bar.
"""
from __future__ import annotations
import argparse, csv, collections, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TITLE_FS, LABEL_FS, TICK_FS, ANN_FS = 13, 12, 11, 11


def base_st(short: str) -> str:
    s = short.strip()
    if s in ("UT", "Untypeable", "-", ""):
        return "Untypeable"
    return s.rstrip("*")  # fold ST69*/ST617* into ST69/ST617


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--st", default="results/mlst_reads/st_final.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--outfile_base", default="Fig1_ST_distribution")
    args = ap.parse_args()
    if not os.path.exists(args.st):
        raise SystemExit(f"missing {args.st}; run script 23 first")

    counts = collections.Counter()
    for r in csv.DictReader(open(args.st), delimiter="\t"):
        counts[base_st(r["ST_short"])] += 1

    def sortkey(item):
        name, n = item
        if name == "Untypeable":
            return (1, 0, 0)
        num = int("".join(ch for ch in name if ch.isdigit()) or 0)
        return (0, -n, num)

    items = sorted(counts.items(), key=sortkey)
    labels = [k for k, _ in items]
    values = [v for _, v in items]

    os.makedirs(args.outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(max(8, 0.7 * len(labels) + 2), 5))
    bars = ax.bar(range(len(labels)), values, color="#2c6fbb", edgecolor="black", linewidth=0.4)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=TICK_FS)
    ax.set_ylabel("Number of genomes", fontsize=LABEL_FS)
    ax.set_xlabel("Sequence type", fontsize=LABEL_FS)
    ax.set_title("Sequence-type distribution (Achtman MLST, read-based; n=36)", fontsize=TITLE_FS)
    ax.tick_params(axis="y", labelsize=TICK_FS)
    ax.set_ylim(0, max(values) + 1)
    for b, v in zip(bars, values):
        ax.text(b.get_x() + b.get_width() / 2, v + 0.05, str(v),
                ha="center", va="bottom", fontsize=ANN_FS)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

    for ext in ("pdf", "svg", "png"):
        out = os.path.join(args.outdir, f"{args.outfile_base}.{ext}")
        fig.savefig(out, dpi=300, bbox_inches="tight")
        print("Wrote", out)
    print("Counts:", dict(items), "| total =", sum(values))


if __name__ == "__main__":
    main()
