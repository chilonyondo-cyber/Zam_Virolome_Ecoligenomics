#!/usr/bin/env bash
set -uo pipefail
# 35_scope_struct_pai.sh — READ-ONLY scoping for (1) circular-plasmid maps and (2) PAI analysis.
# Reports plasmid circularity, existing genome annotations, and tool availability.
# Run from PROJECT ROOT.
export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ENVS_DIR="$MAMBA_ROOT_PREFIX/envs"
P=results/plasmids
CR="$P/all_contig_report.tsv"

NC="Zam_UTH_01 Zam_UTH_03 Zam_UTH_06 Zam_UTH_08 Zam_UTH_11 Zam_UTH_12 Zam_UTH_13 Zam_UTH_15 Zam_UTH_17 Zam_UTH_18 Zam_UTH_20 Zam_UTH_21 Zam_UTH_22 Zam_UTH_23 Zam_UTH_24 Zam_UTH_25 Zam_UTH_26 Zam_UTH_27 Zam_UTH_28 Zam_UTH_32"
INT="Zam_UTH_33 Zam_UTH_39 Zam_UTH_42 Zam_UTH_43 Zam_UTH_45 Zam_UTH_50"

echo "=== A) PLASMID CIRCULARITY (for circular-map figure) ==="
[ -s "$CR" ] || echo "ERROR: $CR not found"
echo "-- molecule_type x circularity_status --"
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++){if($i=="molecule_type")mt=i;if($i=="circularity_status")cs=i}next}
  {print $mt"\t"$cs}' "$CR" | sort | uniq -c

echo
echo "-- CIRCULAR plasmid contigs (isolate [tier], cluster, size, replicon) --"
awk -F'\t' -v nc="$NC" -v intt="$INT" '
  BEGIN{split(nc,a," "); for(i in a)NCm[a[i]]=1; split(intt,b," "); for(i in b)INTm[b[i]]=1}
  NR==1{for(i=1;i<=NF;i++){if($i=="molecule_type")mt=i;if($i=="circularity_status")cs=i;if($i=="primary_cluster_id")pc=i;if($i=="size")sz=i;if($i=="rep_type(s)")rt=i}next}
  $mt=="plasmid" && $cs=="circular"{
    tier=(($1 in NCm)?"near_complete":(($1 in INTm)?"intermediate":"fragmented"))
    printf "%-13s [%-13s] clust=%-7s size=%-8s rep=%s\n",$1,tier,$pc,$sz,$rt}' "$CR" | sort

echo
echo "-- counts of circular plasmid contigs by tier --"
awk -F'\t' -v nc="$NC" -v intt="$INT" '
  BEGIN{split(nc,a," "); for(i in a)NCm[a[i]]=1; split(intt,b," "); for(i in b)INTm[b[i]]=1}
  NR==1{for(i=1;i<=NF;i++){if($i=="molecule_type")mt=i;if($i=="circularity_status")cs=i}next}
  $mt=="plasmid" && $cs=="circular"{
    tier=(($1 in NCm)?"near_complete":(($1 in INTm)?"intermediate":"fragmented")); c[tier]++}
  END{for(t in c)print "   "t": "c[t]}'

echo
echo "=== B) EXISTING GENOME ANNOTATIONS (IslandPath-DIMOB needs GenBank) ==="
find results -maxdepth 3 -type f \( -iname '*.gbk' -o -iname '*.gbff' -o -iname '*.gff' -o -iname '*.gff3' \) 2>/dev/null | head -15
echo "annotation files (gbk/gbff/gff): $(find results -maxdepth 3 -type f \( -iname '*.gbk' -o -iname '*.gbff' -o -iname '*.gff' -o -iname '*.gff3' \) 2>/dev/null | wc -l)"

echo
echo "=== C) TOOL AVAILABILITY (PAI + plasmid map) ==="
if [ -d "$ENVS_DIR" ]; then
  for env in $(ls "$ENVS_DIR"); do
    for tool in prokka bakta islandpath Dimob.pl dimob; do
      micromamba run -n "$env" bash -lc "command -v $tool" >/dev/null 2>&1 && echo "  [$env] $tool : present"
    done
    for lib in pycirclize Bio; do
      micromamba run -n "$env" python -c "import $lib" >/dev/null 2>&1 && echo "  [$env] python:$lib : importable"
    done
  done
fi
echo "(absent tools we install into a dedicated env; nothing is installed by this script)"
echo
echo "=== DONE — paste output back ==="
