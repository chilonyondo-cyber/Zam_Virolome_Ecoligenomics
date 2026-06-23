#!/usr/bin/env bash
set -euo pipefail
#
# 17_run_fastani.sh
# ANI of each of the 36 assemblies vs the E. coli type strain (species check).
# Species boundary: ANI >= 95% => E. coli (Richter & Rossello-Mora 2009).
# Run from PROJECT ROOT after 16.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ANI_ENV="${ANI_ENV:-ecoli-ani}"
ACC="${1:-GCF_003018035.1}"
REF="ref/Ecoli_typestrain_${ACC}.fna"

[[ -s "$REF" ]] || { echo "ERROR: reference $REF not found; run 16 first." >&2; exit 1; }
mkdir -p results/ani results/logs

# query list = the 36 genomes
ql="results/ani/query_list.txt"
ls genomes/*.fna > "$ql"
[[ -s "$ql" ]] || { echo "ERROR: no genomes/*.fna" >&2; exit 1; }

micromamba run -n "$ANI_ENV" fastANI --version >> results/logs/versions.txt 2>&1 || true

echo "==> FastANI: 36 queries vs type strain"
micromamba run -n "$ANI_ENV" fastANI \
  --ql "$ql" --ref "$REF" \
  -o results/ani/fastani_raw.tsv 2>>results/logs/ani_ref.log

# tidy: Isolate, ANI, mapped_fragments, total_fragments, percent_aligned, species_call
{
  printf 'Isolate\tANI\tMapped_fragments\tTotal_fragments\tPercent_aligned\tSpecies_call\n'
  awk -F'\t' '{
    iso=$1; sub(/.*\//,"",iso); sub(/\.fna$/,"",iso);
    ani=$3; mf=$4; tf=$5;
    pa=(tf>0)? (100.0*mf/tf):0;
    call=(ani>=95)? "E. coli (>=95% ANI)":"BELOW 95% - review";
    printf "%s\t%.4f\t%d\t%d\t%.2f\t%s\n", iso, ani, mf, tf, pa, call;
  }' results/ani/fastani_raw.tsv | sort
} > results/ani/ani_summary.tsv

echo "Done -> results/ani/ani_summary.tsv"
column -t -s$'\t' results/ani/ani_summary.tsv
