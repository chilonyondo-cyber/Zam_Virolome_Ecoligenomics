#!/usr/bin/env bash
set -euo pipefail
#
# 01_run_mlst_all.sh  (corrected: Achtman scheme, selected by loci)
# The bare '--scheme ecoli' key is ambiguous across mlst database builds and
# can resolve to the Pasteur scheme. The manuscript and parent study use the
# Achtman 7-gene scheme (adk fumC gyrB icd mdh purA recA), so we detect that
# scheme explicitly by its loci. Run from PROJECT ROOT.
# Output: results/mlst/ecoli_mlst.tsv

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
MLST_ENV="${MLST_ENV:-kp-typing-v3}"
run() { micromamba run -n "$MLST_ENV" "$@"; }

mkdir -p results/mlst results/logs

# Find the scheme whose loci are the Achtman set
SCHEME=$(run mlst --longlist 2>/dev/null | \
  awk '/adk/ && /fumC/ && /gyrB/ && /mdh/ && /purA/ && /recA/ {print $1; exit}')
if [[ -z "${SCHEME:-}" ]]; then
  echo "ERROR: could not find the Achtman E. coli scheme in 'mlst --longlist'." >&2
  echo "       Run: micromamba run -n $MLST_ENV mlst --longlist | grep -i ecoli" >&2
  exit 1
fi
echo "==> Using Achtman scheme: $SCHEME"
run mlst --longlist 2>/dev/null | awk -v s="$SCHEME" '$1==s' | tee -a results/logs/versions.txt

shopt -s nullglob
genomes=(genomes/*.fna)
[[ ${#genomes[@]} -gt 0 ]] || { echo "ERROR: no genomes/*.fna" >&2; exit 1; }

run mlst --version >> results/logs/versions.txt 2>&1 || true
echo "mlst_scheme_used: $SCHEME (Achtman)" >> results/logs/versions.txt

run mlst --scheme "$SCHEME" "${genomes[@]}" > results/mlst/ecoli_mlst.tsv
echo "Wrote results/mlst/ecoli_mlst.tsv (scheme: $SCHEME)"
column -t results/mlst/ecoli_mlst.tsv | head
