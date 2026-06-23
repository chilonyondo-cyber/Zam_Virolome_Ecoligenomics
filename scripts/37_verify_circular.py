#!/usr/bin/env python3
"""Stricter circularity verification: exact prefix==suffix terminal overlap per plasmid
contig, joined to MOB-suite mash nearest-reference evidence. Run from PROJECT ROOT."""
import csv, os, glob

CR  = "results/plasmids/all_contig_report.tsv"
MT  = "results/plasmids/all_mobtyper.tsv"
GEN = "genomes"

def read_fasta(fa):
    name = None; seq = []
    with open(fa) as fh:
        for ln in fh:
            if ln.startswith(">"):
                if name: yield name, "".join(seq)
                name = ln[1:].split()[0]; seq = []
            else: seq.append(ln.strip())
        if name: yield name, "".join(seq)

def max_terminal_overlap(seq, cap=8000, seed=50):
    """largest m (<=cap) with seq[:m] == seq[-m:]; verified, not fuzzy."""
    n = len(seq); cap = min(cap, n // 2)
    if n < 2 * seed or cap < seed: return 0
    T = seq[-cap:]; head = seq[:seed]; best = 0; start = 0
    while True:
        p = T.find(head, start)
        if p == -1: break
        m = cap - p
        if 0 < m <= n // 2 and seq[:m] == seq[-m:] and m > best:
            best = m
        start = p + 1
    return best

meta = {}
with open(CR) as fh:
    r = csv.reader(fh, delimiter="\t"); h = next(r); ix = {c: i for i, c in enumerate(h)}
    for row in r:
        key = row[ix["contig_id"]].split()[0]
        meta[(row[ix["isolate"]], key)] = {
            "mol": row[ix["molecule_type"]], "clus": row[ix["primary_cluster_id"]],
            "rep": row[ix["rep_type(s)"]], "size": row[ix["size"]]}

mob = {}
if os.path.exists(MT):
    with open(MT) as fh:
        r = csv.reader(fh, delimiter="\t"); h = next(r); ix = {c: i for i, c in enumerate(h)}
        for row in r:
            k = (row[ix["isolate"]], row[ix["primary_cluster_id"]])
            mob[k] = {"size": row[ix["size"]],
                      "nn": row[ix.get("mash_nearest_neighbor", -1)] if "mash_nearest_neighbor" in ix else "",
                      "nid": row[ix.get("mash_neighbor_identification", -1)] if "mash_neighbor_identification" in ix else "",
                      "dist": row[ix.get("mash_neighbor_distance", -1)] if "mash_neighbor_distance" in ix else "",
                      "mob": row[ix.get("predicted_mobility", -1)] if "predicted_mobility" in ix else ""}

print(f"{'isolate':<12}{'accession':<16}{'size':>9}{'overlap':>8}  {'mobility':<14}{'mash_d':>8}  rep / nearest_ref")
results = []
for fa in sorted(glob.glob(os.path.join(GEN, "*.fna"))):
    iso = os.path.basename(fa)[:-4]
    for name, seq in read_fasta(fa):
        m = meta.get((iso, name))
        if not m or m["mol"] != "plasmid":
            continue
        ov = max_terminal_overlap(seq)
        if ov >= 30:
            mb = mob.get((iso, m["clus"]), {})
            results.append((iso, name.split("|")[-1], len(seq), ov,
                            mb.get("mob", "-"), mb.get("dist", "-"),
                            m["rep"], mb.get("nid", "-")))
for iso, acc, size, ov, mob_, dist, rep, nid in sorted(results, key=lambda x: -x[2]):
    print(f"{iso:<12}{acc:<16}{size:>9}{ov:>8}  {mob_:<14}{str(dist):>8}  {rep}  ||  {nid}")

print(f"\nVerified terminal-overlap plasmid contigs (>=30 bp exact junction): {len(results)}")
print("Strong circular call = clean exact junction AND small mash distance to a named complete reference.")
print("Done.")
