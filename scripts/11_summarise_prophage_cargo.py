#!/usr/bin/env python3
"""Summarise the virulence/AMR cargo carried by predicted prophage regions.

Purpose
-------
Reviewer comment R1.8 asked that, rather than only stating that Shiga-toxin
genes were absent from prophages, the manuscript describe the cargo the
prophages DO carry. This script inventories that cargo from two sources the
pipeline already produces, so it needs no new tools:

  1. ABRicate ecoli_vf hits on the extracted prophage sequences (step 06).
  2. geNomad's own per-gene annotation for prophage regions, i.e. the
     <iso>_summary/<iso>_virus_genes.tsv table, restricted to genes whose
     seq_name marks a provirus. This table carries 'annotation_amr' and
     'annotation_description' columns.

Outputs (TSV, written to --out_dir)
-----------------------------------
  prophage_cargo_per_isolate.tsv   : Isolate, N_prophage_regions,
                                     ecoli_vf_genes_on_prophage,
                                     genomad_annotated_genes, amr_annotated_genes
  prophage_cargo_gene_frequency.tsv: Gene, N_isolates, N_hits (dataset-level
                                     tally of ecoli_vf cargo across prophages)

Honest scope note
-----------------
This captures the virulence (ecoli_vf / VFDB-derived) and AMR cargo that these
two resources detect. Neither resource is built to catalogue toxin-antitoxin
(TA) systems specifically; a dedicated TA screen (e.g. TADB) would be the
heavier route if a complete TA inventory is wanted.
"""
from __future__ import annotations
import argparse, csv, glob, os
from collections import defaultdict


def abricate_genes(tsv_path: str):
    genes = []
    if not os.path.exists(tsv_path):
        return genes
    with open(tsv_path, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            if len(row) >= 6 and row[5]:
                genes.append(row[5])
    return genes


def genomad_provirus_gene_annotation(genes_tsv: str):
    """Return (n_annotated_genes, n_amr_genes) for genes on provirus seq_names."""
    n_ann = n_amr = 0
    if not os.path.exists(genes_tsv):
        return n_ann, n_amr
    with open(genes_tsv, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        cols = r.fieldnames or []
        seqcol = "gene" if "gene" in cols else cols[0]
        for row in r:
            ident = (row.get(seqcol) or "")
            if "provirus" not in ident.lower():
                continue
            desc = (row.get("annotation_description") or "").strip()
            amr = (row.get("annotation_amr") or "").strip()
            if desc:
                n_ann += 1
            if amr:
                n_amr += 1
    return n_ann, n_amr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--abricate_dir",
                    default="results/genomad/prophage_virulence/abricate_ecoli_vf")
    ap.add_argument("--genomad_dir", default="results/genomad")
    ap.add_argument("--out_dir", default="results/prophage_cargo")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    ab_tsvs = sorted(glob.glob(os.path.join(args.abricate_dir, "*.prophage_ecoli_vf.tsv")))
    if not ab_tsvs:
        raise SystemExit(f"No prophage ABRicate TSVs in {args.abricate_dir}")

    gene_isolates = defaultdict(set)
    gene_hits = defaultdict(int)
    per_iso = []

    for tsv in ab_tsvs:
        iso = os.path.basename(tsv).replace(".prophage_ecoli_vf.tsv", "")
        genes = abricate_genes(tsv)
        for g in genes:
            gene_isolates[g].add(iso)
            gene_hits[g] += 1
        prov_fna = os.path.join(args.genomad_dir, "prophage_virulence",
                                "proviruses", f"{iso}.proviruses.fna")
        n_regions = 0
        if os.path.exists(prov_fna):
            with open(prov_fna) as fh:
                n_regions = sum(1 for ln in fh if ln.startswith(">"))
        genes_tsv = os.path.join(args.genomad_dir, iso, f"{iso}_summary",
                                 f"{iso}_virus_genes.tsv")
        n_ann, n_amr = genomad_provirus_gene_annotation(genes_tsv)
        per_iso.append((iso, n_regions, sorted(set(genes)), n_ann, n_amr))

    p1 = os.path.join(args.out_dir, "prophage_cargo_per_isolate.tsv")
    with open(p1, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Isolate", "N_prophage_regions", "ecoli_vf_genes_on_prophage",
                    "genomad_annotated_genes", "amr_annotated_genes"])
        for iso, n_reg, genes, n_ann, n_amr in per_iso:
            w.writerow([iso, n_reg, ";".join(genes) if genes else "-", n_ann, n_amr])

    p2 = os.path.join(args.out_dir, "prophage_cargo_gene_frequency.tsv")
    with open(p2, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Gene", "N_isolates", "N_hits"])
        for g in sorted(gene_isolates, key=lambda x: (-len(gene_isolates[x]), x)):
            w.writerow([g, len(gene_isolates[g]), gene_hits[g]])

    print("Wrote", p1)
    print("Wrote", p2)


if __name__ == "__main__":
    main()
