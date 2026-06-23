#!/usr/bin/env bash
set -euo pipefail
#
# 02_run_abricate_genomes.sh  (regenerated for micromamba)
# ABRicate on all genomes: ecoli_vf (90/80), plasmidfinder (95/60),
# resfinder (90/80, optional). Run from PROJECT ROOT.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ABRICATE_ENV="${ABRICATE_ENV:-kp-amr}"
run() { micromamba run -n "$ABRICATE_ENV" "$@"; }

mkdir -p results/abricate/ecoli_vf \
         results/abricate/plasmidfinder_genomes \
         results/abricate/resfinder_genomes results/logs

run abricate --version >> results/logs/versions.txt 2>&1 || true
run abricate --list 2>/dev/null | awk 'NR==1||/ecoli_vf|plasmidfinder|resfinder/' >> results/logs/versions.txt || true
have_resfinder=$(run abricate --list 2>/dev/null | awk '{print $1}' | grep -qx resfinder && echo yes || echo no)

shopt -s nullglob
for fa in genomes/*.fna; do
  iso=$(basename "$fa" .fna)
  echo "==> $iso"
  run abricate --db ecoli_vf --minid 90 --mincov 80 "$fa" > "results/abricate/ecoli_vf/${iso}.tsv"
  run abricate --db plasmidfinder --minid 95 --mincov 60 "$fa" > "results/abricate/plasmidfinder_genomes/${iso}.tsv"
  if [[ "$have_resfinder" == yes ]]; then
    run abricate --db resfinder --minid 90 --mincov 80 "$fa" > "results/abricate/resfinder_genomes/${iso}.tsv"
  fi
done
echo "Done. See results/abricate/"
