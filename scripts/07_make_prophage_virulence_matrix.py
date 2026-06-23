#!/usr/bin/env python3
"""Build a prophage-linked virulence presence/absence matrix per isolate.

Inputs:
- MLST TSV from `mlst --scheme ecoli` (results/mlst/ecoli_mlst.tsv)
- Pathotype calls TSV from scripts/03_make_virulence_summary.py
- ABRicate ecoli_vf outputs on proviruses FASTA (scripts/06_...)

Outputs:
- One TSV matrix (default columns match what we used in the chat):
  Isolate, ST, Pathotype_call, N_prophages, iss2, sitA, sitB, sitC, sitD, ompT
"""

from __future__ import annotations

import argparse
import csv
import glob
import os
from typing import Dict, Set, List


TARGET_GENES: List[str] = ["iss2", "sitA", "sitB", "sitC", "sitD", "ompT"]


def isolate_from_mlst_path(p: str) -> str:
    # genomes/Zam_UTH_42.fna  -> Zam_UTH_42
    base = os.path.basename(p)
    if base.endswith(".fna"):
        return base[:-4]
    return os.path.splitext(base)[0]


def read_mlst(mlst_tsv: str) -> Dict[str, str]:
    m: Dict[str, str] = {}
    with open(mlst_tsv, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            iso = isolate_from_mlst_path(row[0])
            st = row[2] if len(row) > 2 else "-"
            m[iso] = st
    return m


def read_pathotypes(pathotypes_tsv: str) -> Dict[str, str]:
    m: Dict[str, str] = {}
    with open(pathotypes_tsv, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            iso = row.get("Isolate") or row.get("isolate") or ""
            call = row.get("Pathotype_call") or row.get("Pathotype") or row.get("call") or ""
            if iso:
                m[iso] = call
    return m


def count_proviruses_fna(fna_path: str) -> int:
    n = 0
    with open(fna_path) as f:
        for line in f:
            if line.startswith(">"):
                n += 1
    return n


def find_proviruses_fna(iso: str, genomad_dir: str) -> str | None:
    # Prefer the collected path
    p1 = os.path.join(genomad_dir, "prophage_virulence", "proviruses", f"{iso}.proviruses.fna")
    if os.path.exists(p1):
        return p1
    # Otherwise, search inside results/genomad/<iso>/
    hits = glob.glob(os.path.join(genomad_dir, iso, "**", "*proviruses.fna"), recursive=True)
    return hits[0] if hits else None


def genes_from_abricate(tsv_path: str) -> Set[str]:
    genes: Set[str] = set()
    with open(tsv_path, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            if len(row) >= 6:
                genes.add(row[5])
    return genes


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mlst", required=True)
    ap.add_argument("--pathotypes", required=True)
    ap.add_argument("--abricate_dir", required=True)
    ap.add_argument("--genomad_dir", required=True, help="Top-level results/genomad directory")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    st_map = read_mlst(args.mlst)
    pt_map = read_pathotypes(args.pathotypes)

    # ABRicate prophage TSVs
    ab_tsvs = sorted(glob.glob(os.path.join(args.abricate_dir, "*.tsv")))
    if not ab_tsvs:
        raise SystemExit(f"No ABRicate TSVs found in {args.abricate_dir}")

    isolates = sorted({os.path.basename(p).split(".")[0] for p in ab_tsvs})

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Isolate", "ST", "Pathotype_call", "N_prophages"] + TARGET_GENES)

        for iso in isolates:
            st = st_map.get(iso, "-")
            pt = pt_map.get(iso, "NA")

            prov_fna = find_proviruses_fna(iso, args.genomad_dir)
            n_pro = count_proviruses_fna(prov_fna) if prov_fna else 0

            genes = genes_from_abricate(os.path.join(args.abricate_dir, f"{iso}.prophage_ecoli_vf.tsv")) \
                if os.path.exists(os.path.join(args.abricate_dir, f"{iso}.prophage_ecoli_vf.tsv")) \
                else genes_from_abricate(os.path.join(args.abricate_dir, f"{iso}.tsv"))

            row = [iso, st, pt, n_pro] + [1 if g in genes else 0 for g in TARGET_GENES]
            w.writerow(row)

    print(f"Wrote {args.out}")


if __name__ == "__main__":
    main()
