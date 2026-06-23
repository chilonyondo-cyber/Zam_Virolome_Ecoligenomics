#!/usr/bin/env python3
"""Coordinate-level reconciliation of the prophage-linked claim for sit/iss.
For each sit/iss hit: compartment (MOB-suite) x prophage-overlap (geNomad provirus interval).
Run from PROJECT ROOT:  python3 34_prophage_reconcile.py"""
import csv, os, glob, re
from collections import defaultdict, Counter

GENOMAD = "results/genomad"
AVF     = "results/abricate/ecoli_vf"
CARGO   = "results/plasmids/cargo_assignments.tsv"

ACC = re.compile(r'([A-Z]{4}\d{6,}\.\d+)')
def canon(name):
    n = name.split()[0]
    m = ACC.search(n)
    return m.group(1) if m else re.split(r'\|provirus', n)[0]

# 1. peek provirus schema
prov_files = sorted(glob.glob(os.path.join(GENOMAD, "*", "*_find_proviruses", "*_provirus.tsv")))
print(f"provirus.tsv files: {len(prov_files)}")
if prov_files:
    print("schema of", prov_files[0], ":")
    with open(prov_files[0]) as fh:
        for i, line in enumerate(fh):
            print("   ", line.rstrip("\n"))
            if i >= 2: break

# 2. prophage intervals per isolate: iso -> [(canon_contig, start, end)]
prov = defaultdict(list)
for f in prov_files:
    iso = os.path.basename(f).replace("_provirus.tsv", "")
    with open(f) as fh:
        r = csv.reader(fh, delimiter="\t"); hdr = next(r, None)
        if not hdr: continue
        H = {h: i for i, h in enumerate(hdr)}
        si = H.get("seq_name", 0); ai = H.get("start"); bi = H.get("end")
        for row in r:
            if not row: continue
            try:
                c = canon(row[si]); s = int(row[ai]); e = int(row[bi])
            except Exception:
                continue
            prov[iso].append((c, min(s, e), max(s, e)))
print(f"isolates with >=1 provirus: {len(prov)}; total intervals: {sum(len(v) for v in prov.values())}")

# 3. compartment lookup keyed (iso, canon_contig)
comp = {}
with open(CARGO) as fh:
    for d in csv.DictReader(fh, delimiter="\t"):
        comp[(d["isolate"], canon(d["contig"]))] = d["compartment"]

def in_prophage(iso, c, s, e):
    for (pc, ps, pe) in prov.get(iso, []):
        if pc == c and not (e < ps or s > pe):
            return True
    return False

# 4. classify sit/iss hits
cells = Counter(); isos = defaultdict(set); unmatched = 0
for f in sorted(glob.glob(os.path.join(AVF, "*.tsv"))):
    with open(f) as fh:
        r = csv.reader(fh, delimiter="\t"); hdr = next(r, None)
        if not hdr: continue
        H = {h: i for i, h in enumerate(hdr)}
        for row in r:
            if not row or row[0].startswith("#"): continue
            gene = row[H["GENE"]]; gl = gene.lower()
            fam = "sit" if gl.startswith("sit") else ("iss" if gl.startswith("iss") else None)
            if not fam: continue
            iso = os.path.basename(row[H["#FILE"]]).rsplit(".", 1)[0]
            c = canon(row[H["SEQUENCE"]]); s = int(row[H["START"]]); e = int(row[H["END"]])
            compartment = comp.get((iso, c), "?")
            if (iso, c) not in comp: unmatched += 1
            inp = in_prophage(iso, c, s, e)
            cells[(fam, compartment, inp)] += 1
            isos[(fam, compartment, inp)].add(iso)

print(f"\nunmatched contig lookups (want 0): {unmatched}")
print("\n=== sit / iss : compartment x in_prophage  (hits / distinct isolates) ===")
print(f"{'family':<7}{'compartment':<12}{'in_prophage':<12}{'hits':>6}{'isolates':>10}")
for k in sorted(cells):
    fam, cm, inp = k
    print(f"{fam:<7}{cm:<12}{str(inp):<12}{cells[k]:>6}{len(isos[k]):>10}")
print("\nInterpretation key: plasmid+False = canonical IncF carriage, not prophage;")
print("chromosome+True = genuine chromosomal prophage co-localisation;")
print("plasmid+True = geNomad called a provirus inside a plasmid contig (scrutinise).")
print("\nDone.")
