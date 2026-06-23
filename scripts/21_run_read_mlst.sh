#!/usr/bin/env bash
set -uo pipefail
#
# 21_run_read_mlst.sh  -- read-based MLST (Achtman) with ARIBA, all 36 isolates.
# Mirrors the parent study's read-based approach; resolves loci that fall on
# contig breaks in assembly-based typing. Run from PROJECT ROOT after 20.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ENV="${MLST_READS_ENV:-ecoli-readmlst}"
run(){ micromamba run -n "$ENV" "$@"; }
DB="ariba_ecoli_db"; OUT="results/mlst_reads"
mkdir -p "$OUT" results/logs

# 1) PubMLST Achtman scheme (download once)
if [[ ! -d "$DB" ]]; then
  echo "== fetching PubMLST Achtman scheme (Escherichia coli#1)"
  run ariba pubmlstget "Escherichia coli#1" "$DB" || { echo "ERROR: pubmlstget failed" >&2; exit 1; }
fi
run ariba version 2>/dev/null | head -n1 >> results/logs/versions.txt || true
echo "read_based_mlst: ARIBA vs PubMLST Escherichia coli#1 (Achtman)" >> results/logs/versions.txt

# 2) run per isolate
shopt -s nullglob
for r1 in reads/*_1.fastq.gz; do
  strain=$(basename "$r1" _1.fastq.gz); r2="reads/${strain}_2.fastq.gz"
  [[ -s "$r2" ]] || { echo "skip $strain (no R2)"; continue; }
  od="$OUT/$strain"
  [[ -s "$od/mlst_report.tsv" ]] && { echo "skip $strain (done)"; continue; }
  rm -rf "$od"; echo "== ariba $strain"
  run ariba run "$DB/ref_db" "$r1" "$r2" "$od" || echo "  !! ariba failed: $strain" >&2
done

# 3) collect into a readable table + an mlst(1)-format table for script 14
READTAB="$OUT/read_based_st.tsv"; SEEMANN="$OUT/ecoli_read_mlst.tsv"
printf 'Isolate\tST\tadk\tfumC\tgyrB\ticd\tmdh\tpurA\trecA\n' > "$READTAB"; : > "$SEEMANN"
for od in "$OUT"/*/; do
  strain=$(basename "$od"); rep="${od}mlst_report.tsv"
  [[ -s "$rep" ]] || continue
  vals=$(sed -n '2p' "$rep"); st=$(printf '%s' "$vals" | cut -f1); al=$(printf '%s' "$vals" | cut -f2-)
  printf '%s\t%s\t%s\n' "$strain" "$st" "$al" >> "$READTAB"
  printf 'genomes/%s.fna\tecoli\t%s\t%s\n' "$strain" "$st" "$al" >> "$SEEMANN"
done
echo "Wrote $READTAB and $SEEMANN"
column -t "$READTAB" 2>/dev/null || cat "$READTAB"
