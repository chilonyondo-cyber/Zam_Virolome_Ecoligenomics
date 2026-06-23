#!/usr/bin/env python3
"""Independent, sequence-based circularity check: detect terminal redundancy
(start-of-contig repeated at its end across the circular junction).
Positive => circular. Negative does NOT prove linear (trimmed circles leave no overlap).
Run from PROJECT ROOT:  python3 36_check_circularity.py"""
import csv, os, glob
from collections import defaultdict

CR  = "results/plasmids/all_contig_report.tsv"
GEN = "genomes"

meta = {}
if os.path.exists(CR):
    with open(CR) as fh:
        r = csv.reader(fh, delimiter="\t"); h = next(r); ix = {c: i for i, c in enumerate(h)}
        for row in r:
            key = row[ix["contig_id"]].split()[0]
            meta[(row[ix["isolate"]], key)] = (row[ix["molecule_type"]],
                                               row[ix["primary_cluster_id"]],
                                               row[ix["rep_type(s)"]],
                                               row[ix["size"]])

def read_fasta(fa):
    name = None; seq = []
    with open(fa) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name: yield name, "".join(seq)
                name = ln[1:].split()[0]; seq = []
            else:
                seq.append(ln.strip())
        if name: yield name, "".join(seq)

def circ_evidence(seq):
    n = len(seq)
    for k in (5000, 2000, 1000, 500, 300, 200, 127, 55, 31):
        if n > 2 * k and seq[:k] == seq[-k:]:
            return ("terminal_repeat", k)
    k0 = 127
    if n > 2 * k0:
        start = max(k0, n - 20000)
        idx = seq.find(seq[:k0], start)
        if idx != -1 and idx > n * 0.5:
            return ("head_near_end", n - idx)
    return (None, 0)

print(f"{'isolate':<13}{'accession':<18}{'mol':<11}{'size':>9}  {'evidence':<16}{'overlap_bp':>10}  rep")
hit_by_mol = defaultdict(int); tested = 0; circ_isolates = set(); rows_out = []
for fa in sorted(glob.glob(os.path.join(GEN, "*.fna"))):
    iso = os.path.basename(fa)[:-4]
    for name, seq in read_fasta(fa):
        tested += 1
        kind, ov = circ_evidence(seq)
        m = meta.get((iso, name), ("?", "?", "?", str(len(seq))))
        if kind:
            hit_by_mol[m[0]] += 1; circ_isolates.add(iso)
            rows_out.append((iso, name.split("|")[-1], m[0], m[3], kind, ov, m[2]))
for iso, acc, mol, size, kind, ov, rep in sorted(rows_out):
    print(f"{iso:<13}{acc:<18}{mol:<11}{size:>9}  {kind:<16}{ov:>10}  {rep}")

print(f"\nContigs tested: {tested}")
print("Contigs with terminal-redundancy circularity evidence, by molecule_type:")
if hit_by_mol:
    for k, v in sorted(hit_by_mol.items()):
        print(f"   {k}: {v}")
    print(f"Isolates involved: {len(circ_isolates)}")
else:
    print("   NONE detected (no untrimmed circular junctions present)")
print("\nNote: a negative result does not prove linearity; confirm against ENA topology.")
print("Done.")
