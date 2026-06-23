# Virulence gene profiles of ExPEC from Zambia: secondary in silico analysis

Reproducibility and verification materials for the manuscript ACMI-D-25-00247
(Access Microbiology). This repository contains the analysis code, pinned
software environment, derived result tables, and a claims-to-evidence map for a
secondary in silico analysis of 36 publicly available *Escherichia coli* genome
assemblies.

## Provenance

The genome assemblies are not redistributed here. They originate from the parent
study (Shawa et al., 2021) and are available from DDBJ under BioProject
PRJDB10450. Per-sample accessions are listed in
`data/accessions/sample_accessions.tsv` and are fetched by
`scripts/00_fetch_assemblies.sh`. No raw reads or assemblies are stored in this
repository.

## Contents

    environment/    pinned conda or micromamba environment and version manifest
    data/accessions per-sample DDBJ accession map (derived from assembly headers)
    data/derived    small result tables that back every reported figure
    scripts/        analysis scripts in run order
    docs/           claims-to-evidence map linking each manuscript number to its file
    MANIFEST.sha256 checksums for all committed data and derived files

## Reproducing the analysis

1. Recreate the environment from `environment/environment.yml`.
2. Fetch the assemblies with `scripts/00_fetch_assemblies.sh`.
3. Run the numbered scripts in order.
4. Confirm outputs against `MANIFEST.sha256` and `docs/claims_to_evidence.tsv`.

## Software versions

Exact tool versions are recorded in `environment/versions.txt` and pinned in
`environment/environment.yml`. geNomad results depend on both the software
release and the database release, and both are recorded.

## Known provenance and method notes

Assembly contiguity varies across the set (1 to 17 contigs, median 9.5; one
genome resolved to a single contig). Replicon and prophage assignments are
therefore most reliable for the near-complete assemblies, and a plasmid call on
a short contig represents a marker rather than a resolved replicon. Plasmid
localisation of virulence genes was assessed from geNomad per-contig plasmid
scores with support from plassembler closed contigs and PlasmidFinder or
MOB-suite replicon typing. *sitABCD* was found in both chromosomal and
IncF-plasmid contexts, consistent with ColV-type virulence plasmids, whereas
*iss2* was associated with chromosomal prophage regions.

## Citation

See `CITATION.cff`. The manuscript DOI and an archival DOI for this repository
will be added on acceptance and on deposition.

## Licence

Code is released under the MIT Licence (`LICENSE`). Derived data tables are
released under CC-BY-4.0 (`LICENSE-DATA`). The underlying assemblies remain
under the terms of their original DDBJ deposition.
