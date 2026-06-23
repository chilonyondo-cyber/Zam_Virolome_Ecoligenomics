#!/usr/bin/env bash
set -euo pipefail
#
# 04_run_genomad_all.sh  (regenerated for micromamba setup)
# Prophage/virus prediction with geNomad, run per assembly.
#
# Run from PROJECT ROOT (the folder that contains genomes/).
#   bash 04_run_genomad_all.sh [DB_DIR] [THREADS] [SPLITS]
#
# Defaults match this machine: geNomad lives in the 'kp-genomad' env and the
# database is already downloaded, so no 1.4 GB re-download is needed.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
GENOMAD_ENV="${GENOMAD_ENV:-kp-genomad}"

DB_DIR="${1:-/home/backspace/databases/genomad/genomad_db}"
THREADS="${2:-4}"
SPLITS="${3:-4}"

[[ -d "$DB_DIR" ]] || { echo "ERROR: geNomad DB not found at: $DB_DIR" >&2; exit 1; }

mkdir -p results/genomad results/logs
micromamba run -n "$GENOMAD_ENV" genomad --version >> results/logs/versions.txt 2>&1 || true

shopt -s nullglob
genomes=(genomes/*.fna)
[[ ${#genomes[@]} -gt 0 ]] || { echo "ERROR: no genomes at genomes/*.fna" >&2; exit 1; }

for fa in "${genomes[@]}"; do
  iso=$(basename "$fa" .fna)
  outdir="results/genomad/${iso}"
  if [[ -s "${outdir}/${iso}_summary/${iso}_virus_summary.tsv" ]]; then
    echo "==> skip $iso (already done)"; continue
  fi
  mkdir -p "$outdir"
  echo "==> geNomad: $iso"
  micromamba run -n "$GENOMAD_ENV" genomad end-to-end \
    "$fa" "$outdir" "$DB_DIR" \
    --splits "$SPLITS" --threads "$THREADS" --cleanup
done

echo "Done. Per-isolate outputs in results/genomad/<iso>/<iso>_summary/"
