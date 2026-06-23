#!/usr/bin/env python3
"""Reconcile prophage-linked sit/iss2 calls against geNomad provirus quality.
Run from project root: python3 40_sit_prophage_reconcile.py"""
import csv, glob, os, re
from collections import defaultdict

GD   = "results/genomad"
ABR  = os.path.join(GD, "prophage_virulence", "abricate_ecoli_vf")
TARGET = ("sita","sitb","sitc","sitd","iss2","iss")

def isolate_of(p):
    m = re.search(r"(Zam_UTH_\d+)", p); return m.group(1) if m else os.path.basename(p)

# 1) ABRicate hits: region (SEQUENCE) -> set(genes), per isolate
hits = defaultdict(lambda: defaultdict(set))   # iso -> region -> {genes}
for f in sorted(glob.glob(os.path.join(ABR, "*.prophage_ecoli_vf.tsv"))):
    iso = isolate_of(f)
    with open(f) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            g = (row.get("GENE") or "").strip()
            if g and g.lower().startswith(TARGET):
                hits[iso][row["SEQUENCE"].strip()].add(g)

# 2) geNomad per-region quality: provirus.tsv (length,integrases) + features (n_virus_hallmarks)
def load_region_quality(iso):
    base = os.path.join(GD, iso)
    q = {}  # region -> dict
    pv = glob.glob(os.path.join(base, f"{iso}_find_proviruses", f"{iso}_provirus.tsv"))
    if pv:
        with open(pv[0]) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                q.setdefault(r["seq_name"], {}).update(
                    length=int(r["length"]), n_genes=int(r["n_genes"]),
                    integrases=r.get("integrases","").strip(), edge=r.get("in_seq_edge","").strip())
    feats = glob.glob(os.path.join(base, f"{iso}_marker_classification", f"{iso}_provirus_features.tsv"))
    if feats:
        with open(feats[0]) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                q.setdefault(r["seq_name"], {})["v_hall"] = int(float(r.get("n_virus_hallmarks",0) or 0))
                q[r["seq_name"]]["p_hall"] = int(float(r.get("n_plasmid_hallmarks",0) or 0))
    return q

print(f"{'isolate':14}{'region':40}{'genes':18}{'len':>8}{'vHall':>6}{'pHall':>6}{'integ':>6}  verdict")
summary = defaultdict(int)
for iso in sorted(hits):
    q = load_region_quality(iso)
    for region, genes in sorted(hits[iso].items()):
        qq = q.get(region, {})
        vh = qq.get("v_hall", 0); ph = qq.get("p_hall", 0)
        integ = qq.get("integrases","") or "0"
        ln = qq.get("length", 0)
        # genuine prophage heuristic: >=1 virus hallmark AND plausible phage length (>=10 kb)
        genuine = (vh >= 1 and ln >= 10000)
        verdict = "phage-like" if genuine else "suspect(island/edge?)"
        gl = ",".join(sorted(genes))
        sit = any(g.lower().startswith("sit") for g in genes)
        iss = any(g.lower().startswith("iss") for g in genes)
        if sit: summary["sit_region_phage" if genuine else "sit_region_suspect"] += 1
        if iss: summary["iss_region_phage" if genuine else "iss_region_suspect"] += 1
        print(f"{iso:14}{region[:38]:40}{gl[:16]:18}{ln:>8}{vh:>6}{ph:>6}{str(integ)[:5]:>6}  {verdict}")

print("\n=== summary (region-level) ===")
for k in ("sit_region_phage","sit_region_suspect","iss_region_phage","iss_region_suspect"):
    print(f"  {k:22}: {summary[k]}")
print("\nInterpretation: if sit_region_suspect >> sit_region_phage, the sit-in-prophage")
print("signal is mostly mis-bounded chromosomal/island sequence -> keep the hedge.")
