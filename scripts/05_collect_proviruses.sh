#!/usr/bin/env bash
set -euo pipefail
#
# 05_collect_proviruses.sh  (regenerated, corrected extraction)
# geNomad does NOT emit a file named '*proviruses.fna'. Integrated prophage
# regions are inside <iso>_summary/<iso>_virus.fna with headers containing
# '|provirus_'. We extract exactly those records.
#
# Run from PROJECT ROOT after 04.

OUTDIR="results/genomad/prophage_virulence/proviruses"
mkdir -p "$OUTDIR"

shopt -s nullglob
n_total=0; n_withpro=0
for fa in genomes/*.fna; do
  iso=$(basename "$fa" .fna)
  n_total=$((n_total+1))

  # locate the summary virus FASTA (robust to minor layout differences)
  vfna="results/genomad/${iso}/${iso}_summary/${iso}_virus.fna"
  if [[ ! -s "$vfna" ]]; then
    vfna=$(find "results/genomad/${iso}" -type f -name "*_virus.fna" 2>/dev/null | head -n1 || true)
  fi
  out="${OUTDIR}/${iso}.proviruses.fna"
  : > "$out"   # create/empty

  if [[ -n "${vfna:-}" && -s "$vfna" ]]; then
    # keep only records whose header marks an excised provirus
    awk '/^>/{keep=($0 ~ /provirus/)} keep' "$vfna" > "$out"
  else
    echo "WARN: no virus.fna for ${iso}" >&2
  fi

  c=$(grep -c '^>' "$out" 2>/dev/null || echo 0)
  [[ "$c" -gt 0 ]] && n_withpro=$((n_withpro+1))
  printf '  %-12s %s prophage region(s)\n' "$iso" "$c"
done

echo "Collected proviruses for $n_total isolates ($n_withpro with >=1 region) -> $OUTDIR/"
