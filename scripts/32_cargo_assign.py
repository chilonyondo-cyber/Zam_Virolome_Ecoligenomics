#!/usr/bin/env python3
"""Assign each virulence (ecoli_vf) and AMR (resfinder) gene hit to chromosome or a
named plasmid, tag the isolate's assembly-contiguity tier, and summarise.
Run from PROJECT ROOT:  python3 32_cargo_assign.py"""
import csv, os, glob, sys
from collections import defaultdict, Counter

P   = "results/plasmids"
A   = "results/abricate"
GEN = "genomes"
CR  = os.path.join(P, "all_contig_report.tsv")
OUT = os.path.join(P, "cargo_assignments.tsv")

def largest_contig(fa):
    lg = cur = 0
    with open(fa) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if cur > lg: lg = cur
                cur = 0
            else:
                cur += len(ln.strip())
        if cur > lg: lg = cur
    return lg

# ---- contiguity tier from largest contig ----
tier = {}
for fa in sorted(glob.glob(os.path.join(GEN, "*.fna"))):
    iso = os.path.basename(fa)[:-4]
    lg  = largest_contig(fa)
    tier[iso] = ("near_complete" if lg >= 4_000_000
                 else "intermediate" if lg >= 3_000_000
                 else "fragmented")

# ---- contig -> assignment map, keyed (isolate, first-token accession) ----
contig_map = {}
with open(CR) as fh:
    r = csv.reader(fh, delimiter="\t"); hdr = next(r)
    ix = {h: i for i, h in enumerate(hdr)}
    for row in r:
        if not row: continue
        iso = row[ix["isolate"]]
        seq = row[ix["contig_id"]].split()[0]
        contig_map[(iso, seq)] = {
            "mol":  row[ix["molecule_type"]],
            "clus": row[ix["primary_cluster_id"]],
            "rep":  row[ix["rep_type(s)"]],
            "mob":  row[ix["predicted_mobility"]],
            "circ": row[ix["circularity_status"]],
        }

# ---- read abricate hits; isolate derived from #FILE basename ----
def read_abricate(d, gclass):
    out = []
    for f in sorted(glob.glob(os.path.join(d, "*.tsv"))):
        with open(f) as fh:
            rr = csv.reader(fh, delimiter="\t")
            try: h = next(rr)
            except StopIteration: continue
            hi = {x: i for i, x in enumerate(h)}
            for row in rr:
                if not row or row[0].startswith("#"): continue
                fb  = os.path.basename(row[hi["#FILE"]])
                iso = fb.rsplit(".", 1)[0]
                seq = row[hi["SEQUENCE"]]
                gene= row[hi["GENE"]]
                cov = row[hi.get("%COVERAGE", -1)] if "%COVERAGE" in hi else ""
                idn = row[hi.get("%IDENTITY", -1)] if "%IDENTITY" in hi else ""
                out.append((iso, gclass, gene, seq, cov, idn))
    return out

hits  = read_abricate(os.path.join(A, "ecoli_vf"), "virulence")
rdir  = os.path.join(A, "resfinder_genomes")
if os.path.isdir(rdir):
    hits += read_abricate(rdir, "amr")
else:
    print("WARNING: resfinder_genomes not found; AMR overlay skipped", file=sys.stderr)

# ---- assign + write master table ----
recs = []
unmapped = 0
with open(OUT, "w", newline="") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["isolate","tier","gene_class","gene","contig","compartment",
                "plasmid_cluster","replicon","mobility","circularity","pct_cov","pct_id"])
    for iso, gc, gene, seq, cov, idn in hits:
        m = contig_map.get((iso, seq))
        if m is None:
            comp, clus, rep, mob, circ = "unmapped","-","-","-","-"; unmapped += 1
        else:
            comp, clus, rep, mob, circ = m["mol"], m["clus"], m["rep"], m["mob"], m["circ"]
        t = tier.get(iso, "?")
        w.writerow([iso,t,gc,gene,seq,comp,clus,rep,mob,circ,cov,idn])
        recs.append((iso,t,gc,gene,comp,clus,rep))

print(f"Master table: {OUT}  ({len(recs)} hits; {unmapped} unmapped)")
print(f"Tiers: " + ", ".join(f"{k}={sum(1 for v in tier.values() if v==k)}"
      for k in ("near_complete","intermediate","fragmented")))

def isolates_with(genes_pred, gclass, comp):
    s = set()
    for iso,t,gc,gene,c,clus,rep in recs:
        if gc==gclass and c==comp and genes_pred(gene): s.add(iso)
    return s

# ---- compartment split for virulence and AMR (distinct isolates per gene) ----
def gene_compartment_table(gclass, top=25):
    by = defaultdict(lambda: Counter())
    for iso,t,gc,gene,c,clus,rep in recs:
        if gc==gclass:
            by[gene][c]+=1
    iso_by = defaultdict(lambda: defaultdict(set))
    for iso,t,gc,gene,c,clus,rep in recs:
        if gc==gclass: iso_by[gene][c].add(iso)
    rows=[]
    for gene in by:
        chrom=len(iso_by[gene].get("chromosome",set()))
        plas =len(iso_by[gene].get("plasmid",set()))
        rows.append((gene,chrom,plas))
    rows.sort(key=lambda x:-(x[1]+x[2]))
    print(f"\n=== {gclass}: distinct isolates carrying gene on chromosome vs plasmid (top {top}) ===")
    print(f"{'gene':<16}{'chrom':>7}{'plasmid':>9}")
    for gene,chrom,plas in rows[:top]:
        print(f"{gene:<16}{chrom:>7}{plas:>9}")

gene_compartment_table("virulence", 30)
gene_compartment_table("amr", 30)

# ---- prophage reconciliation: where do iss / sit actually map? ----
print("\n=== PROPHAGE-CLAIM RECONCILIATION: iss / sit compartment by isolate ===")
target = lambda g: g.lower().startswith("iss") or g.lower().startswith("sit")
comp_counter = Counter()
rep_counter  = Counter()
detail = defaultdict(set)
for iso,t,gc,gene,c,clus,rep in recs:
    if gc=="virulence" and target(gene):
        comp_counter[(gene,c)]+=1
        detail[(gene,c)].add(iso)
        if c=="plasmid": rep_counter[(gene,rep)]+=1
for (gene,c),n in sorted(comp_counter.items()):
    print(f"  {gene:<10} {c:<12} hits={n:<4} isolates={len(detail[(gene,c)])}")
print("  -- replicon of plasmid-borne iss/sit hits --")
for (gene,rep),n in sorted(rep_counter.items(), key=lambda x:-x[1]):
    print(f"     {gene:<10} {rep:<24} {n}")

# ---- replicon x cargo: which backbones carry AMR / key virulence ----
print("\n=== Plasmid-borne cargo by replicon (hits) ===")
rep_cargo = defaultdict(Counter)
for iso,t,gc,gene,c,clus,rep in recs:
    if c=="plasmid":
        rep_cargo[rep][gc]+=1
print(f"{'replicon':<26}{'virulence':>10}{'amr':>6}")
for rep in sorted(rep_cargo, key=lambda r:-(rep_cargo[r]['virulence']+rep_cargo[r]['amr'])):
    print(f"{rep:<26}{rep_cargo[rep]['virulence']:>10}{rep_cargo[rep]['amr']:>6}")

# ---- plasmid-borne calls by tier (confidence flag) ----
print("\n=== Plasmid-borne hits by contiguity tier (fragmented = low confidence) ===")
tcount = defaultdict(lambda: Counter())
for iso,t,gc,gene,c,clus,rep in recs:
    if c=="plasmid": tcount[t][gc]+=1
for t in ("near_complete","intermediate","fragmented"):
    print(f"  {t:<14} virulence={tcount[t]['virulence']:<5} amr={tcount[t]['amr']}")
print("\nDone.")
