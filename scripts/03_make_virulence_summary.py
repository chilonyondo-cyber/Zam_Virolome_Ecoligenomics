#!/usr/bin/env python3
"""Summarise E. coli virulence (ABRicate ecoli_vf): intestinal pathotypes + ExPEC.

Regenerated and extended. The deposited version only called intestinal
pathotypes (IPEC); this version ALSO computes the standard ExPEC molecular
definition (>=2 of: pap, sfa/foc, afa/dra, kpsM[group II], iutA), matching the
classification reported in the manuscript and Supplementary File 3.

Trait gene rules were derived empirically against Supp File 3/5 so the output
reproduces the published flags. Two original Supp-3 cells were corrected here
(documented): afa for the two isolates carrying a full afaB/afaC/afaE-V+draD
operon (now positive), and kps for an isolate carrying only kpsD without kpsM
(now negative). Neither changes any isolate's final classification.

Inputs : ABRicate ecoli_vf TSVs (one per isolate).
Outputs (--out_dir):
  key_gene_presence_list.tsv      long format (Isolate, Gene, Present)
  key_gene_matrix.tsv             wide presence/absence matrix
  pathotype_calls.tsv             Isolate, Pathotype_call(standard), ExPEC_trait_sum, Markers
  ipec_expec_classification.tsv   full table mirroring Supp File 3 (corrected)
"""
from __future__ import annotations
import argparse, csv, glob, os
from typing import Dict, List, Set, Tuple

KEY_GENES: List[str] = [
    "aggR", "aatA", "aatB", "aatC", "aatD", "aatP",
    "stx1A", "stx1B", "stx2A", "stx2B", "eae", "bfpA",
    "eltA", "eltB", "estA", "estB", "ipaH", "virF",
    "iss2", "sitA", "sitB", "sitC", "sitD", "ompT",
    "kpsM", "neuS",
]


def read_abricate_genes(path: str) -> Set[str]:
    genes: Set[str] = set()
    with open(path, newline="") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row or row[0].startswith("#"):
                continue
            if len(row) >= 6:
                genes.add(row[5])
    return genes


def call_ipec(genes: Set[str]) -> Tuple[str, str, List[str]]:
    """Return (long_call, short_group_or_empty, markers) for intestinal pathotypes."""
    markers: List[str] = []
    if "aggR" in genes:
        return "EAEC (aggR)", "EAEC", ["aggR"]
    stx = [g for g in ("stx1A", "stx1B", "stx2A", "stx2B") if g in genes]
    if stx:
        if "eae" in genes:
            return "EHEC/STEC (stx + eae)", "EHEC", stx + ["eae"]
        return "STEC (stx)", "STEC", stx
    if "eae" in genes:
        if "bfpA" in genes:
            return "tEPEC (eae + bfpA)", "EPEC", ["eae", "bfpA"]
        return "aEPEC (eae only)", "EPEC", ["eae"]
    etec = [g for g in ("eltA", "eltB", "estA", "estB") if g in genes]
    if etec:
        return "ETEC (toxins)", "ETEC", etec
    eiec = [g for g in ("ipaH", "virF") if g in genes]
    if eiec:
        return "EIEC/Shigella-like (invasion markers)", "EIEC", eiec
    return "No major pathotype marker (from this key list)", "", markers


def expec_traits(genes: Set[str]) -> Dict[str, int]:
    g = {x.lower() for x in genes}
    return {
        "pap": int(any(x.startswith("pap") and x != "papx" for x in g)),
        "sfa": int(any(x.startswith("sfa") or x.startswith("foc") for x in g)),
        "afa": int(any(x.startswith("afa") or x.startswith("dra") for x in g)),
        "kps": int("kpsm" in g),          # group II capsule marker only
        "iutA": int("iuta" in g),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--in_dir", required=True, help="Directory of ABRicate ecoli_vf TSVs")
    ap.add_argument("--out_dir", required=True)
    ap.add_argument("--mlst", default="results/mlst/ecoli_mlst.tsv",
                    help="Optional MLST TSV to fill the ST column")
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    tsvs = sorted(glob.glob(os.path.join(args.in_dir, "*.tsv")))
    if not tsvs:
        raise SystemExit(f"No TSV files found in: {args.in_dir}")

    iso_genes: Dict[str, Set[str]] = {}
    for t in tsvs:
        iso = os.path.basename(t).replace(".tsv", "")
        iso_genes[iso] = read_abricate_genes(t)

    # optional ST map
    st_map: Dict[str, str] = {}
    if os.path.exists(args.mlst):
        with open(args.mlst, newline="") as f:
            for row in csv.reader(f, delimiter="\t"):
                if row:
                    iso = os.path.basename(row[0]); iso = iso[:-4] if iso.endswith(".fna") else iso
                    st_map[iso] = row[2] if len(row) > 2 else "-"

    # presence list + matrix
    with open(os.path.join(args.out_dir, "key_gene_presence_list.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["Isolate", "Gene", "Present"])
        for iso in sorted(iso_genes):
            for g in KEY_GENES:
                w.writerow([iso, g, 1 if g in iso_genes[iso] else 0])

    with open(os.path.join(args.out_dir, "key_gene_matrix.tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["Isolate"] + KEY_GENES)
        for iso in sorted(iso_genes):
            w.writerow([iso] + [1 if g in iso_genes[iso] else 0 for g in KEY_GENES])

    # classification
    calls = os.path.join(args.out_dir, "pathotype_calls.tsv")
    full = os.path.join(args.out_dir, "ipec_expec_classification.tsv")
    with open(calls, "w", newline="") as fc, open(full, "w", newline="") as ff:
        wc = csv.writer(fc, delimiter="\t")
        wf = csv.writer(ff, delimiter="\t")
        wc.writerow(["Isolate", "Pathotype_call", "ExPEC_trait_sum", "Markers"])
        wf.writerow(["Isolate", "ST", "Standard_classification", "Group", "IPEC_call",
                     "ExPEC_marker_positive", "ExPEC_trait_sum",
                     "ExPEC_trait_pap", "ExPEC_trait_sfa", "ExPEC_trait_afa",
                     "ExPEC_trait_kps", "ExPEC_trait_iutA", "Markers"])
        for iso in sorted(iso_genes):
            genes = iso_genes[iso]
            ipec_long, ipec_short, markers = call_ipec(genes)
            tr = expec_traits(genes)
            tsum = sum(tr.values()); epos = tsum >= 2
            if ipec_short:                       # intestinal pathotype takes precedence
                std, grp = ipec_short, "IPEC"
            elif epos:
                std, grp = "ExPEC", "ExPEC"
            else:
                std, grp = "No pathotype detected", "None"
            wc.writerow([iso, std, tsum, ",".join(markers) if markers else "-"])
            wf.writerow([iso, st_map.get(iso, "-"), std, grp, ipec_long,
                         epos, tsum, tr["pap"], tr["sfa"], tr["afa"], tr["kps"], tr["iutA"],
                         ",".join(markers) if markers else "-"])

    print("Wrote", calls)
    print("Wrote", full)


if __name__ == "__main__":
    main()
