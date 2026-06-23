#!/usr/bin/env bash
set -uo pipefail
#
# 18_ezclermont_partial.sh
# Re-type ONLY the isolates that returned EC_control_fail, using --partial
# (relaxes amplicon-length requirement; helps with fragmented assemblies).
# Confident calls from the standard run are kept untouched. Writes
# phylogroups_final.tsv with a provenance flag.
# Run from PROJECT ROOT after 13 (and ideally after 17, for context).

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
TYPING_ENV="${TYPING_ENV:-ecoli-typing}"

IN="results/typing/ezclermont/phylogroups.tsv"
OUT="results/typing/ezclermont/phylogroups_final.tsv"
LOG="results/typing/ezclermont/ezclermont_partial.log"
[[ -s "$IN" ]] || { echo "ERROR: $IN not found; run 13 first." >&2; exit 1; }
: > "$LOG"
printf 'Isolate\tPhylogroup\tMethod\n' > "$OUT"

while IFS=$'\t' read -r iso pg; do
  [[ "$iso" == "Isolate" ]] && continue
  if [[ "$pg" == "EC_control_fail" || "$pg" == "NA" || -z "$pg" ]]; then
    fa="genomes/${iso}.fna"
    echo "### $iso (partial)" >> "$LOG"
    ppg=$(micromamba run -n "$TYPING_ENV" ezclermont --partial "$fa" 2>>"$LOG" | awk 'NF{l=$NF} END{print l}')
    if [[ -n "$ppg" && "$ppg" != "EC_control_fail" ]]; then
      printf '%s\t%s\tpartial\n' "$iso" "$ppg" >> "$OUT"
    else
      printf '%s\tunassigned\tcontrol_fail\n' "$iso" >> "$OUT"
    fi
  else
    printf '%s\t%s\tstandard\n' "$iso" "$pg" >> "$OUT"
  fi
done < "$IN"

echo "Done -> $OUT"
column -t "$OUT"
