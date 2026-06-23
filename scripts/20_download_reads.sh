#!/usr/bin/env bash
set -uo pipefail
#
# 20_download_reads.sh  -- fetch MiSeq paired reads for all 36 isolates.
# Each DDBJ BioSample holds both MiSeq (Illumina) and MinION (Nanopore) runs;
# we resolve the BioSample to its ILLUMINA paired run via the ENA Portal API
# and download only those FASTQs. Run from PROJECT ROOT.
#   Input : reads_accessions.tsv  (strain_id <tab> biosample)
#   Output: reads/<strain>_1.fastq.gz , reads/<strain>_2.fastq.gz

ACC="${1:-reads_accessions.tsv}"
OUT="reads"; mkdir -p "$OUT"
PORTAL="https://www.ebi.ac.uk/ena/portal/api/filereport"
[[ -s "$ACC" ]] || { echo "ERROR: $ACC not found" >&2; exit 1; }

ok=0; fail=0; failed=()
while IFS=$'\t' read -r strain biosample; do
  [[ "$strain" == "strain_id" || -z "${strain:-}" ]] && continue
  r1o="$OUT/${strain}_1.fastq.gz"; r2o="$OUT/${strain}_2.fastq.gz"
  if [[ -s "$r1o" && -s "$r2o" ]]; then echo "skip  $strain (present)"; ok=$((ok+1)); continue; fi
  echo "== $strain ($biosample)"
  rep=$(curl -fsSL "${PORTAL}?accession=${biosample}&result=read_run&fields=run_accession,instrument_platform,library_layout,fastq_ftp&format=tsv" 2>/dev/null)
  line=$(printf '%s\n' "$rep" | awk -F'\t' 'NR>1 && $2=="ILLUMINA" && $4!="" {print; exit}')
  if [[ -z "$line" ]]; then echo "  !! no Illumina run found" >&2; fail=$((fail+1)); failed+=("$strain"); continue; fi
  run=$(printf '%s' "$line" | cut -f1)
  fastq=$(printf '%s' "$line" | cut -f4)
  r1=$(printf '%s' "$fastq" | tr ';' '\n' | grep -E '_1\.fastq\.gz$' | head -n1)
  r2=$(printf '%s' "$fastq" | tr ';' '\n' | grep -E '_2\.fastq\.gz$' | head -n1)
  if [[ -z "$r1" || -z "$r2" ]]; then echo "  !! run $run not paired: $fastq" >&2; fail=$((fail+1)); failed+=("$strain"); continue; fi
  if curl -fsSL --retry 4 --retry-delay 5 "https://${r1}" -o "$r1o" \
     && curl -fsSL --retry 4 --retry-delay 5 "https://${r2}" -o "$r2o"; then
    echo "  ok $run"; ok=$((ok+1))
  else
    echo "  !! download failed" >&2; rm -f "$r1o" "$r2o"; fail=$((fail+1)); failed+=("$strain")
  fi
done < "$ACC"

echo "Reads: $ok ok, $fail failed -> $OUT/"
[[ $fail -gt 0 ]] && echo "Failed (re-run to retry): ${failed[*]}"
exit 0
