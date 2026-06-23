#!/usr/bin/env bash
set -uo pipefail
#
# 13_run_ezclermont.sh  -- Clermont phylogroup assignment (reviewer R1.4)
# ezclermont prints the phylotype as the last stdout field, per genome.
# Run from PROJECT ROOT.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
TYPING_ENV="${TYPING_ENV:-ecoli-typing}"

OUT="results/typing/ezclermont"
mkdir -p "$OUT" results/logs
LOG="${OUT}/ezclermont_raw.log"
TSV="${OUT}/phylogroups.tsv"
: > "$LOG"
printf 'Isolate\tPhylogroup\n' > "$TSV"

micromamba run -n "$TYPING_ENV" ezclermont --version >> results/logs/versions.txt 2>&1 || true

shopt -s nullglob
for fa in genomes/*.fna; do
  iso=$(basename "$fa" .fna)
  echo "==> ezclermont: $iso"
  echo "### $iso" >> "$LOG"
  pg=$(micromamba run -n "$TYPING_ENV" ezclermont "$fa" 2>>"$LOG" | awk 'NF{last=$NF} END{print last}')
  printf '%s\t%s\n' "$iso" "${pg:-NA}" >> "$TSV"
done

echo "Done. Phylogroups: $TSV  (full PCR-product log: $LOG)"
column -t "$TSV"
