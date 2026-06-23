#!/usr/bin/env bash
set -uo pipefail
#
# 24_verify_alleles.sh
# Settle whether ARIBA's flagged alleles (Zam_UTH_36 fumC, _45 recA, _51 purA,
# plus the recA-not-covered cases _17/_01) are genuine variants or local-assembly
# artefacts, using an INDEPENDENT method: assembly-based MLST (Seemann mlst),
# which shares no algorithm with ARIBA. Run from PROJECT ROOT.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
MLST_ENV="${MLST_ENV:-kp-typing-v3}"
RUN="results/mlst_reads"

echo "########## PART A: independent assembly-based per-locus MLST ##########"
SCHEME=$(micromamba run -n "$MLST_ENV" mlst --longlist 2>/dev/null \
         | awk '/adk/&&/fumC/&&/gyrB/&&/mdh/&&/purA/&&/recA/{print $1; exit}')
echo "Achtman scheme key: ${SCHEME:-NOT FOUND}"
echo "(loci order: ST  adk  fumC  gyrB  icd  mdh  purA  recA)"
echo
for iso in Zam_UTH_36 Zam_UTH_45 Zam_UTH_51 Zam_UTH_17 Zam_UTH_01; do
  fa="genomes/${iso}.fna"
  if [[ -s "$fa" ]]; then
    printf '%s\t' "$iso"
    micromamba run -n "$MLST_ENV" mlst --scheme "$SCHEME" "$fa" 2>/dev/null | cut -f2-
  else
    echo "$iso : assembly not found at $fa"
  fi
done

echo
echo "########## PART B: ARIBA output layout (for sequence extraction if needed) ##########"
echo "--- one run dir (Zam_UTH_36) ---"
ls -1 "$RUN/Zam_UTH_36/" 2>/dev/null || echo "no run dir"
echo "--- report.tsv header, if present ---"
head -1 "$RUN/Zam_UTH_36/report.tsv" 2>/dev/null || echo "no report.tsv"
echo "--- ariba_ecoli_db layout (2 levels) ---"
find ariba_ecoli_db -maxdepth 2 2>/dev/null | head -30 || echo "no ariba_ecoli_db"
echo "done"
