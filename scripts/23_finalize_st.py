#!/usr/bin/env python3
"""Produce the final, adjudicated ST assignments from read-based MLST.

Most isolates take their clean read-based ST directly. Five isolates were
adjudicated individually from per-locus coverage/identity (mlst_report.details.tsv)
and are handled by the explicit OVERRIDES table below, each with a documented
reason. Coverage artefacts (locus not sequenced to full length) are distinguished
from genuine divergent alleles (locus full-length but <100% identity):

  Zam_UTH_01 : recA 1031* = 74% coverage  -> coverage artefact; keep assembly ST540
  Zam_UTH_17 : recA 1031* = 66% coverage  -> coverage artefact; ST69 at other 6 loci
  Zam_UTH_36 : fumC 2657* = 99% cov, 93% id -> genuine SLV of ST69 (divergent fumC)
  Zam_UTH_45 : recA 398*  = 99.8% cov, 99% id -> genuine SLV of ST617 (divergent recA)
  Zam_UTH_51 : purA 1169* (divergent) + recA 1031* (not covered) -> untypeable

Outputs (results/mlst_reads/):
  st_final.tsv                 Isolate, ST_short, ST_detail   (authoritative)
  ecoli_read_mlst_detail.tsv   mlst(1)-format, col3 = ST_detail (for script 14/table)
  ecoli_read_mlst_short.tsv    mlst(1)-format, col3 = ST_short  (for script 07/figure)
"""
from __future__ import annotations
import csv, os

IN = "results/mlst_reads/read_based_st.tsv"
OUTDIR = "results/mlst_reads"

# (ST_short, ST_detail) — explicit, documented adjudications
OVERRIDES = {
    "Zam_UTH_01": ("ST540",   "ST540 (assembly; read-based recA was a coverage artefact)"),
    "Zam_UTH_17": ("ST69*",   "ST69 (recA not covered)"),
    "Zam_UTH_36": ("ST69*",   "ST69-like (SLV: fumC)"),
    "Zam_UTH_45": ("ST617*",  "ST617-like (SLV: recA)"),
    "Zam_UTH_51": ("UT",      "Untypeable (divergent purA; recA not covered)"),
}


def main() -> None:
    if not os.path.exists(IN):
        raise SystemExit(f"missing {IN}; run script 21 first")
    rows = list(csv.DictReader(open(IN), delimiter="\t"))
    allele_cols = ["adk", "fumC", "gyrB", "icd", "mdh", "purA", "recA"]
    os.makedirs(OUTDIR, exist_ok=True)

    final = os.path.join(OUTDIR, "st_final.tsv")
    detail_m = os.path.join(OUTDIR, "ecoli_read_mlst_detail.tsv")
    short_m = os.path.join(OUTDIR, "ecoli_read_mlst_short.tsv")

    with open(final, "w", newline="") as ff, \
         open(detail_m, "w", newline="") as fd, \
         open(short_m, "w", newline="") as fs:
        wf = csv.writer(ff, delimiter="\t"); wf.writerow(["Isolate", "ST_short", "ST_detail"])
        wd = csv.writer(fd, delimiter="\t"); ws = csv.writer(fs, delimiter="\t")
        for r in rows:
            iso = r["Isolate"]
            if iso in OVERRIDES:
                short, detail = OVERRIDES[iso]
            else:
                raw = r["ST"].strip()
                if raw.replace("*", "").isdigit() and "*" not in raw:
                    short = detail = f"ST{raw}"
                else:
                    short, detail = "REVIEW", f"REVIEW (raw={raw})"
            wf.writerow([iso, short, detail])
            alleles = [r.get(c, "") for c in allele_cols]
            wd.writerow([f"genomes/{iso}.fna", "ecoli", detail] + alleles)
            ws.writerow([f"genomes/{iso}.fna", "ecoli", short] + alleles)

    print("Wrote", final)
    import collections
    shorts = collections.Counter()
    for r in csv.DictReader(open(final), delimiter="\t"):
        shorts[r["ST_short"]] += 1
        print(f"  {r['Isolate']:<12}{r['ST_short']:<10}{r['ST_detail']}")
    print("\nShort-ST tally:", dict(sorted(shorts.items(), key=lambda x: (-x[1], x[0]))))


if __name__ == "__main__":
    main()
