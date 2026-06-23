#!/usr/bin/env python3
"""Figure 2: Clermont phylogroup distribution (replaces the former K-typing figure).

Reads results/typing/typing_summary.tsv and counts the Phylogroup column.
Isolates whose EzClermont control locus was not detected appear as 'Unassigned'.
Bars follow the conventional phylogroup order, with Unassigned last.
"""
from __future__ import annotations
import argparse, csv, collections, os, re
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

TITLE_FS, LABEL_FS, TICK_FS, ANN_FS = 13, 12, 11, 11
ORDER = ["A", "B1", "B2", "C", "D", "E", "F", "G"]


def norm(pg: str) -> str:
    p = re.sub(r"\s*\(.*\)$", "", str(pg).strip())  # drop any "(partial)" suffix
    if p in ("", "-", "unassigned", "Unassigned", "NA", "ND"):
        return "Unassigned"
    return p


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", default="results/typing/typing_summary.tsv")
    ap.add_argument("--outdir", default="results/figures")
    ap.add_argument("--outfile_base", default="Fig2_Phylogroup_distribution")
    args = ap.parse_args()
    if not os.path.exists(args.summary):
        raise SystemExit(f"missing {args.summary}; run script 14 first")

    counts = collections.Counter()
    with open(args.summary) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            counts[norm(r.get("Phylogroup", ""))] += 1

    labels = [g for g in ORDER if counts.get(g)] + (["Unassigned"] if counts.get("Unassigned") else [])
    values = [counts[g] for g in labels]

    os.makedirs(args.outdir, exist_ok=True)
    fig, ax = plt.subplots(figsize=(max(7, 0.8 * len(labels) + 2), 5))
    colors = ["#888888" if g == "Unassigned" else "#3a7d44" for g in labels]
    bars = ax.bar(range(len(labels)), values, color=colors, edgecolor="black", linewidth=0.4)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=TICK_FS)
    ax.set_ylabel("Number of genomes", fontsize=LABEL_FS)
    ax.set_xlabel("Clermont phylogroup", fontsize=LABEL_FS)
    ax.set_title("Phylogroup distribution (Clermont scheme; n=36)", fontsize=TITLE_FS)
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
    print("Counts:", {k: counts[k] for k in labels}, "| total =", sum(values))


if __name__ == "__main__":
    main()
