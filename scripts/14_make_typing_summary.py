#!/usr/bin/env python3
"""Merge phylogroup + serotype + ANI (and optional ST/pathotype) per isolate.

Replaces the invalid Kaptive capsule table (reviewer R1.4) and now also carries
independent species corroboration via FastANI to the E. coli type strain.

Prefers results/typing/ezclermont/phylogroups_final.tsv (with --partial fixes)
over phylogroups.tsv if present. ST and pathotype fill in once 01/03 are run.

Output: results/typing/typing_summary.tsv
"""
from __future__ import annotations
import argparse, csv, os


def norm(name: str) -> str:
    b = os.path.basename(str(name))
    for ext in (".fna", ".fasta", ".fa"):
        if b.endswith(ext):
            b = b[: -len(ext)]
    return b


def read_ectyper(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        cols = r.fieldnames or []

        def pick(row, *cands):
            for c in cands:
                if c in cols and row.get(c) not in (None, ""):
                    return row[c]
            return "-"

        for row in r:
            iso = norm(pick(row, "Name"))
            out[iso] = {"Serotype": pick(row, "Serotype"),
                        "O_type": pick(row, "O-type", "O_type"),
                        "H_type": pick(row, "H-type", "H_type"),
                        "QC": pick(row, "QC")}
    return out


def read_phylo(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            iso = norm(row.get("Isolate", ""))
            if iso:
                pg = row.get("Phylogroup", "-")
                meth = row.get("Method", "")
                out[iso] = f"{pg} ({meth})" if meth == "partial" else pg
    return out


def read_phylo_plain(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        r = csv.reader(f, delimiter="\t")
        next(r, None)
        for row in r:
            if len(row) >= 2:
                out[norm(row[0])] = row[1]
    return out


def read_ani(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            iso = norm(row.get("Isolate", ""))
            if iso:
                out[iso] = (row.get("ANI", "-"), row.get("Species_call", "-"))
    return out


def read_mlst(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if row:
                out[norm(row[0])] = row[2] if len(row) > 2 else "-"
    return out


def read_pathotypes(path):
    out = {}
    if not os.path.exists(path):
        return out
    with open(path, newline="") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            iso = norm(row.get("Isolate") or row.get("isolate") or "")
            call = (row.get("Pathotype_call") or row.get("Pathotype") or row.get("call") or "")
            if iso:
                out[iso] = call
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ectyper", default="results/typing/ectyper/output.tsv")
    ap.add_argument("--phylo_final", default="results/typing/ezclermont/phylogroups_final.tsv")
    ap.add_argument("--phylo", default="results/typing/ezclermont/phylogroups.tsv")
    ap.add_argument("--ani", default="results/ani/ani_summary.tsv")
    ap.add_argument("--mlst", default="results/mlst/ecoli_mlst.tsv")
    ap.add_argument("--pathotypes", default="results/virulence_summary/pathotype_calls.tsv")
    ap.add_argument("--out", default="results/typing/typing_summary.tsv")
    args = ap.parse_args()

    sero = read_ectyper(args.ectyper)
    phylo = read_phylo(args.phylo_final) or read_phylo_plain(args.phylo)
    ani = read_ani(args.ani)
    st = read_mlst(args.mlst)
    patho = read_pathotypes(args.pathotypes)

    isolates = sorted(set(sero) | set(phylo) | set(ani) | set(st) | set(patho))
    if not isolates:
        raise SystemExit("No isolates found; check input paths.")

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["Isolate", "Phylogroup", "Serotype", "O_type", "H_type",
                    "ST", "Pathotype_call", "ANI_to_typestrain", "Species_ANI", "QC"])
        for iso in isolates:
            s = sero.get(iso, {})
            a = ani.get(iso, ("-", "-"))
            w.writerow([iso, phylo.get(iso, "-"),
                        s.get("Serotype", "-"), s.get("O_type", "-"),
                        s.get("H_type", "-"), st.get(iso, "-"),
                        patho.get(iso, "-"), a[0], a[1], s.get("QC", "-")])
    print("Wrote", args.out, f"({len(isolates)} isolates)")


if __name__ == "__main__":
    main()
