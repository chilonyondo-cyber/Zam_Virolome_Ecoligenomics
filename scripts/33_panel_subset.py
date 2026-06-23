#!/usr/bin/env python3
"""Re-confirm plasmid findings on the reliable contiguity subset, pull the canonical
ExPEC virulence-plasmid gene panel, and locate geNomad output for prophage reconciliation.
Run from PROJECT ROOT:  python3 33_panel_subset.py"""
import csv, os
from collections import defaultdict, Counter

CARGO = "results/plasmids/cargo_assignments.tsv"
RELIABLE = {"near_complete", "intermediate"}

rows = []
with open(CARGO) as fh:
    for d in csv.DictReader(fh, delimiter="\t"):
        rows.append(d)

def norm_rep(s):
    seen = []
    for p in s.split(","):
        p = p.strip()
        if p and p != "-" and p not in seen:
            seen.append(p)
    return ",".join(seen) if seen else "-"

PANEL = ["iuc","iut","iro","iss","cva","cba","cma","mch","hlyf","ompt","tsh",
         "trat","sit","ets","eit","hek","hra","cvi","pic","sen","vat","kps"]
def in_panel(g):
    gl = g.lower()
    return any(gl.startswith(p) for p in PANEL)

def compartments(gclass="virulence", subset=None, predicate=None):
    iso_by = defaultdict(lambda: defaultdict(set))
    for d in rows:
        if d["gene_class"] != gclass: continue
        if subset and d["tier"] not in subset: continue
        if predicate and not predicate(d["gene"]): continue
        iso_by[d["gene"]][d["compartment"]].add(d["isolate"])
    out = []
    for g in iso_by:
        out.append((g,
                    len(iso_by[g].get("chromosome", set())),
                    len(iso_by[g].get("plasmid", set())),
                    len(iso_by[g].get("unmapped", set()))))
    out.sort(key=lambda x: -(x[1] + x[2]))
    return out

def show(title, data, w1=14):
    print(f"\n=== {title} ===")
    print(f"{'gene':<{w1}}{'chrom':>7}{'plasmid':>9}{'unmapped':>10}")
    for g,c,p,u in data:
        print(f"{g:<{w1}}{c:>7}{p:>9}{u:>10}")

show("Canonical ExPEC virulence-plasmid panel — ALL 36", compartments(predicate=in_panel))
show("Canonical panel — RELIABLE subset (near_complete+intermediate)",
     compartments(subset=RELIABLE, predicate=in_panel))
show("Headline AMR — RELIABLE subset", compartments(gclass="amr", subset=RELIABLE)[:25], w1=18)

print("\n=== Backbone (deduped) x cargo — plasmid-borne, RELIABLE subset ===")
rc = defaultdict(Counter)
for d in rows:
    if d["compartment"] == "plasmid" and d["tier"] in RELIABLE:
        rc[norm_rep(d["replicon"])][d["gene_class"]] += 1
print(f"{'backbone':<34}{'vir':>5}{'amr':>5}")
for rep in sorted(rc, key=lambda r: -(rc[r]['virulence'] + rc[r]['amr'])):
    print(f"{rep:<34}{rc[rep]['virulence']:>5}{rc[rep]['amr']:>5}")

print("\n=== Locating geNomad output under results/ ===")
hits = []
if os.path.isdir("results"):
    for dp, dn, fn in os.walk("results"):
        if dp.count(os.sep) > 4: continue
        for f in fn:
            low = (dp + "/" + f).lower()
            if any(k in low for k in ("genomad", "provirus", "virus_summary", "prophage")):
                hits.append(os.path.join(dp, f))
for h in sorted(set(hits))[:50]:
    print("  ", h)
print(f"  candidate geNomad/prophage files: {len(set(hits))}")
for h in sorted(set(hits)):
    if h.endswith(".tsv") and ("virus_summary" in h or "summary" in h):
        print(f"\n  --- header of {h} ---")
        with open(h) as fh:
            print("   ", fh.readline().strip())
        break
print("\nDone.")
