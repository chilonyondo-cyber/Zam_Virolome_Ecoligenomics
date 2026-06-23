#!/usr/bin/env python3
"""Compare assembly-based vs read-based STs and flag where they differ.

Inputs:
  results/mlst/ecoli_mlst.tsv            (assembly-based, Seemann mlst)
  results/mlst_reads/read_based_st.tsv   (read-based, ARIBA; from script 21)
Output:
  results/mlst_reads/st_comparison.tsv
"""
from __future__ import annotations
import csv, os


def norm(n):
    b = os.path.basename(str(n))
    return b[:-4] if b.endswith(".fna") else b


def read_assembly(path):
    out = {}
    if os.path.exists(path):
        with open(path) as f:
            for row in csv.reader(f, delimiter="\t"):
                if row:
                    out[norm(row[0])] = row[2] if len(row) > 2 else "-"
    return out


def read_reads(path):
    out = {}
    if os.path.exists(path):
        with open(path) as f:
            r = csv.DictReader(f, delimiter="\t")
            for row in r:
                out[norm(row["Isolate"])] = row.get("ST", "-")
    return out


def main():
    asm = read_assembly("results/mlst/ecoli_mlst.tsv")
    rds = read_reads("results/mlst_reads/read_based_st.tsv")
    isos = sorted(set(asm) | set(rds))
    out = "results/mlst_reads/st_comparison.tsv"
    os.makedirs(os.path.dirname(out), exist_ok=True)
    resolved = changed = 0
    with open(out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Isolate", "Assembly_ST", "ReadBased_ST", "Note"])
        for iso in isos:
            a = asm.get(iso, "-"); r = rds.get(iso, "-")
            note = "agree"
            if a in ("-", "", "ND") and r not in ("-", "", "ND", "ST_not_found"):
                note = "resolved by reads"; resolved += 1
            elif a not in ("-", "") and r not in ("-", "") and a.rstrip("*") != r.rstrip("*"):
                note = "DIFF — review"; changed += 1
            w.writerow([iso, a, r, note])
    print(f"Wrote {out}  (resolved by reads: {resolved}; genuine differences: {changed})")


if __name__ == "__main__":
    main()
