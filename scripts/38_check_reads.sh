#!/usr/bin/env bash
set -uo pipefail
# 38_check_reads.sh — query ENA for raw reads under the parent BioProject, to test
# feasibility of targeted hybrid plasmid re-assembly (plassembler). Read-only, network.
# Usage: bash 38_check_reads.sh [PROJECT_ACCESSION]   (default PRJDB10450)
PROJ="${1:-PRJDB10450}"
mkdir -p results/logs
OUT=results/logs/ena_reads.tsv
URL="https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${PROJ}&result=read_run&fields=run_accession,sample_accession,sample_alias,instrument_platform,instrument_model,library_strategy,library_source,read_count,base_count,fastq_ftp&format=tsv"

echo "Querying ENA for read runs under $PROJ ..."
curl -s --max-time 120 "$URL" -o "$OUT"
rows=$(($(wc -l < "$OUT") - 1))
echo "read_run rows: $rows"
if [ "$rows" -le 0 ]; then
  echo "No read runs returned. The reads may be under a different study/BioProject accession."
  echo "Header returned was:"; head -1 "$OUT"
  exit 0
fi

echo
echo "=== platform tally ==="
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="instrument_platform")p=i;next}{print $p}' "$OUT" | sort | uniq -c

echo
echo "=== per-run (alias, platform, model, strategy, reads, ~cov@5Mb, fastq?) ==="
awk -F'\t' '
 NR==1{for(i=1;i<=NF;i++)h[$i]=i; next}
 { alias=$(h["sample_alias"]); plat=$(h["instrument_platform"]); model=$(h["instrument_model"]);
   strat=$(h["library_strategy"]); bc=$(h["base_count"]); rc=$(h["read_count"]); ftp=$(h["fastq_ftp"]);
   cov=(bc+0>0)? sprintf("%.0fx", bc/5000000) : "NA";
   has=(length(ftp)>0)?"yes":"no";
   printf "%-18s %-18s %-14s %-10s reads=%-9s cov~%-7s fastq=%s\n", alias, plat, model, strat, rc, cov, has }' "$OUT" | sort

echo
echo "=== isolates with BOTH Nanopore and Illumina ==="
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i;next}
 { a=$(h["sample_alias"]); p=$(h["instrument_platform"]);
   if(p ~ /NANOPORE/)nano[a]=1; if(p ~ /ILLUMINA/)illu[a]=1 }
 END{ n=0; for(a in nano) if(a in illu){print "  "a; n++}; if(n==0)print "  (none paired by sample_alias; may need mapping via sample_accession)" }' "$OUT" | sort

echo
echo "=== Nanopore run count: $(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)if($i=="instrument_platform")p=i;next} $p ~ /NANOPORE/{n++} END{print n+0}' "$OUT") ==="
echo "Done."
