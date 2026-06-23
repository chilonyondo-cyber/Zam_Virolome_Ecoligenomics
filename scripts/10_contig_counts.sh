#!/usr/bin/env bash
# 10_contig_counts.sh -- contigs per assembly, from the .fna set.
# Output: data/derived/contig_counts.tsv  (sample <tab> n_contigs)
set -uo pipefail
OUT="data/derived/contig_counts.tsv"; mkdir -p data/derived
printf 'sample\tn_contigs\n' > "$OUT"
for f in data/*.fna genomes/*.fna *.fna; do
  [ -e "$f" ] || continue
  iso=$(basename "$f" .fna)
  n=$(grep -c '^>' "$f")
  printf '%s\t%s\n' "$iso" "$n" >> "$OUT"
done
