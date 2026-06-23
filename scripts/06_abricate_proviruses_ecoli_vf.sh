#!/usr/bin/env bash
set -euo pipefail
#
# 06_abricate_proviruses_ecoli_vf.sh  (regenerated for micromamba)
# Screen prophage region sequences for virulence genes (ecoli_vf), same
# thresholds as the genome-level screen (--minid 90 --mincov 80).
#
# Run from PROJECT ROOT after 05.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ABRICATE_ENV="${ABRICATE_ENV:-kp-amr}"

IN_DIR="results/genomad/prophage_virulence/proviruses"
OUT_DIR="results/genomad/prophage_virulence/abricate_ecoli_vf"
mkdir -p "$OUT_DIR" results/logs

micromamba run -n "$ABRICATE_ENV" abricate --version >> results/logs/versions.txt 2>&1 || true
micromamba run -n "$ABRICATE_ENV" abricate --list 2>/dev/null | awk 'NR==1||/ecoli_vf/' >> results/logs/versions.txt || true

shopt -s nullglob
provs=("${IN_DIR}"/*.proviruses.fna)
[[ ${#provs[@]} -gt 0 ]] || { echo "ERROR: no provirus FASTAs in ${IN_DIR}" >&2; exit 1; }

for fna in "${provs[@]}"; do
  iso=$(basename "$fna" .proviruses.fna)
  out="${OUT_DIR}/${iso}.prophage_ecoli_vf.tsv"
  if [[ -s "$fna" ]] && grep -q '^>' "$fna"; then
    echo "==> ABRicate ecoli_vf on proviruses: $iso"
    micromamba run -n "$ABRICATE_ENV" abricate --db ecoli_vf --minid 90 --mincov 80 "$fna" > "$out"
  else
    # no prophage regions: write a header-only file so downstream counts as zero
    printf '#FILE\tSEQUENCE\tSTART\tEND\tSTRAND\tGENE\tCOVERAGE\tCOVERAGE_MAP\tGAPS\t%%COVERAGE\t%%IDENTITY\tDATABASE\tACCESSION\tPRODUCT\tRESISTANCE\n' > "$out"
    echo "==> $iso has no prophage regions; wrote empty screen"
  fi
done

echo "Done. Prophage virulence screens in ${OUT_DIR}/"
