#!/usr/bin/env bash
set -uo pipefail
# 31_run_mob_recon.sh — plasmid reconstruction/typing with MOB-suite on all 36 genomes.
# Tests on the first genome, then processes all (idempotent), then collates:
#   results/plasmids/all_contig_report.tsv   (per-contig chromosome/plasmid assignment)
#   results/plasmids/all_mobtyper.tsv        (per-reconstructed-plasmid typing)
# Interpretation is stratified by contiguity downstream; this just produces the data.
# Run from PROJECT ROOT.  bash 31_run_mob_recon.sh [genomes_dir] [outdir] [threads]

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
PLAS_ENV="${PLAS_ENV:-kp-plasmids}"
GENOMES="${1:-genomes}"
OUTDIR="${2:-results/plasmids}"
THREADS="${3:-4}"

mkdir -p "$OUTDIR" results/logs
[ -d "$GENOMES" ] || { echo "ERROR: genomes dir '$GENOMES' not found" >&2; exit 1; }
micromamba run -n "$PLAS_ENV" mob_recon --version >/dev/null 2>&1 \
  || { echo "ERROR: mob_recon not runnable in env '$PLAS_ENV'" >&2; exit 1; }

run_one () {
  local fa="$1" iso outd
  iso=$(basename "$fa"); iso="${iso%.*}"
  outd="$OUTDIR/$iso"
  if [ -s "$outd/contig_report.txt" ]; then echo "  [$iso] already done, skipping"; return 0; fi
  rm -rf "$outd"
  echo "  [$iso] running mob_recon ..."
  micromamba run -n "$PLAS_ENV" mob_recon \
      --infile "$fa" --outdir "$outd" --num_threads "$THREADS" --force \
      >>"results/logs/mob_recon_${iso}.log" 2>&1 \
    || { echo "    !! FAILED $iso (see results/logs/mob_recon_${iso}.log)"; return 1; }
}

echo "=== Test run on first genome ==="
first=$(ls "$GENOMES"/*.fna "$GENOMES"/*.fasta "$GENOMES"/*.fa 2>/dev/null | head -1)
if [ -n "$first" ]; then
  run_one "$first"
  fiso=$(basename "$first"); fiso="${fiso%.*}"
  echo "--- files written for $fiso ---"; ls -1 "$OUTDIR/$fiso" 2>/dev/null
  echo "--- contig_report.txt (head) ---"; head -3 "$OUTDIR/$fiso/contig_report.txt" 2>/dev/null
  mtf0=$(ls "$OUTDIR/$fiso"/*mobtyper* 2>/dev/null | head -1)
  echo "--- mobtyper (head) ---"; [ -n "$mtf0" ] && head -3 "$mtf0"
fi

echo
echo "=== Processing all 36 (idempotent) ==="
ok=0; fail=0
for fa in "$GENOMES"/*.fna "$GENOMES"/*.fasta "$GENOMES"/*.fa; do
  [ -e "$fa" ] || continue
  if run_one "$fa"; then ok=$((ok+1)); else fail=$((fail+1)); fi
done
echo "Completed: $ok   Failed: $fail"

echo
echo "=== Collating ==="
cr="$OUTDIR/all_contig_report.tsv"; mt="$OUTDIR/all_mobtyper.tsv"
: > "$cr"; : > "$mt"; crh=0; mth=0
for d in "$OUTDIR"/*/; do
  [ -d "$d" ] || continue
  iso=$(basename "$d")
  if [ -s "$d/contig_report.txt" ]; then
    [ "$crh" -eq 0 ] && { printf 'isolate\t%s\n' "$(head -1 "$d/contig_report.txt")" >> "$cr"; crh=1; }
    tail -n +2 "$d/contig_report.txt" | awk -v iso="$iso" 'BEGIN{OFS="\t"}{print iso,$0}' >> "$cr"
  fi
  mtf=$(ls "$d"/*mobtyper* 2>/dev/null | head -1)
  if [ -n "$mtf" ] && [ -s "$mtf" ]; then
    [ "$mth" -eq 0 ] && { printf 'isolate\t%s\n' "$(head -1 "$mtf")" >> "$mt"; mth=1; }
    tail -n +2 "$mtf" | awk -v iso="$iso" 'BEGIN{OFS="\t"}{print iso,$0}' >> "$mt"
  fi
done
echo "Wrote $cr ($(wc -l < "$cr") lines)"
echo "Wrote $mt ($(wc -l < "$mt") lines)"

echo
echo "=== Distinct plasmid clusters per isolate ==="
awk -F'\t' '
  NR==1{ for(i=1;i<=NF;i++){ if($i=="molecule_type")mc=i; if($i=="primary_cluster_id")pc=i } next }
  { if(mc && pc && $mc=="plasmid" && $pc!="" && $pc!="-"){ k=$1"|"$pc; if(!(k in s)){s[k]=1; c[$1]++} } }
  END{ for(i in c) print i"\t"c[i] }' "$cr" | sort

echo
echo "=== contig_report columns ==="; head -1 "$cr" | tr '\t' '\n' | nl
echo "=== mobtyper columns ==="; head -1 "$mt" | tr '\t' '\n' | nl
echo
echo "=== DONE — paste back: test inventory, line counts, cluster counts, both column listings ==="
