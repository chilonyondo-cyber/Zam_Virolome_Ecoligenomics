#!/usr/bin/env bash
set -euo pipefail
#
# 12_run_ectyper.sh  -- E. coli O:H serotyping (replaces Kaptive; reviewer R1.4)
# Runs ECTyper on the whole genomes/ folder at once.
# Run from PROJECT ROOT.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
TYPING_ENV="${TYPING_ENV:-ecoli-typing}"
CORES="${1:-4}"

OUT="results/typing/ectyper"
mkdir -p "$OUT" results/logs

micromamba run -n "$TYPING_ENV" ectyper --version >> results/logs/versions.txt 2>&1 || true

echo "==> ECTyper on genomes/ (cores=$CORES)"
micromamba run -n "$TYPING_ENV" ectyper -i genomes/ -o "$OUT" -c "$CORES"

echo "Done. Serotype table: ${OUT}/output.tsv"
