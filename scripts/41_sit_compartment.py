#!/usr/bin/env python3
"""Classify each sitABCD / iss2 hit by genomic compartment.
Reads whole-genome ABRicate vf hits, joins each hit's contig to geNomad
plasmid/virus scores and plassembler closed-plasmid contigs.
Run from project root: python3 41_sit_compartment.py"""
import csv, glob, os, re
from collections import defaultdict

VF   = "results/abricate/ecoli_vf"           # whole-genome vf hits (one per isolate)
GD   = "results/genomad"
PLAS = "results/plassembler"
TARGET = ("sita","sitb","sitc","sitd","iss2","iss")

def iso_of(p):
    m = re.search(r"(Zam_UTH_\d+)", p); return m.group(1) if m else os.path.basename(p)

# locate the whole-genome vf hit files (adjust pattern if extension differs)
vf_files = sorted(glob.glob(os.path.join(VF, "*.tsv")))
if not vf_files:
    print(f"[!] no vf hit files under {VF} -- list candidates:")
    for f in sorted(glob.glob("results/abricate/**/*.tsv", recursive=True)): print("   ", f)
    raise SystemExit

def genomad_contig_scores(iso):
    """contig -> (plasmid_score, virus_score) from aggregated_classification."""
    d = {}
    g = glob.glob(os.path.join(GD, iso, f"{iso}_aggregated_classification",
                               f"{iso}_aggregated_classification.tsv"))
    # note: file may be named *_provirus_aggregated_classification.tsv; try both
    if not g:
        g = glob.glob(os.path.join(GD, iso, f"{iso}_aggregated_classification", "*aggregated_classification.tsv"))
    if g:
        with open(g[0]) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                try:
                    d[r["seq_name"]] = (float(r.get("plasmid_score",0) or 0),
                                        float(r.get("virus_score",0) or 0))
                except ValueError:
                    pass
    return d

def plassembler_contigs(iso):
    """set of contig ids plassembler called as (circular) plasmids."""
    s = set()
    p = glob.glob(os.path.join(PLAS, iso, "plassembler_summary.tsv"))
    if p and os.path.getsize(p[0]) > 0:
        with open(p[0]) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                c = r.get("contig")
                if c: s.add(c.strip())
    return s

print(f"{'isolate':14}{'gene':8}{'contig':40}{'pScore':>7}{'vScore':>7}{'plasmbl':>8}  call")
iso_sit = defaultdict(set)   # compartment -> {isolates with sit there}
iso_iss = defaultdict(set)
for f in vf_files:
    iso = iso_of(f)
    gscore = genomad_contig_scores(iso)
    pcontigs = plassembler_contigs(iso)
    with open(f) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            g = (r.get("GENE") or "").strip()
            if not g or not g.lower().startswith(TARGET): continue
            contig = (r.get("SEQUENCE") or "").strip()
            ps, vs = gscore.get(contig, (float('nan'), float('nan')))
            on_plas = contig in pcontigs
            # compartment call: plassembler-closed plasmid > geNomad plasmid-scored > viral > chromosomal
            if on_plas:                       call = "plasmid(plassembler)"
            elif ps==ps and ps>=0.7:          call = "plasmid(genomad)"
            elif vs==vs and vs>=0.7:          call = "virus(genomad)"
            else:                             call = "chrom/unclassified"
            fam = "sit" if g.lower().startswith("sit") else "iss"
            (iso_sit if fam=="sit" else iso_iss)[call.split("(")[0]].add(iso)
            print(f"{iso:14}{g[:7]:8}{contig[:38]:40}"
                  f"{ps:7.2f}{vs:7.2f}{str(on_plas):>8}  {call}")

def summ(name, d):
    print(f"\n=== {name}: isolates with locus by compartment (sets may overlap) ===")
    for k in ("plasmid","virus","chrom/unclassified"):
        v = sorted(d.get(k, []))
        print(f"  {k:20}: n={len(v):2}  {', '.join(x.replace('Zam_UTH_','') for x in v)}")
    both = sorted(d.get("plasmid", set()) & d.get("virus", set()))
    print(f"  plasmid AND virus    : n={len(both):2}  {', '.join(x.replace('Zam_UTH_','') for x in both)}")
summ("sitABCD", iso_sit)
summ("iss2/iss", iso_iss)
