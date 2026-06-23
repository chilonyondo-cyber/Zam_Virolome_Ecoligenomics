#!/usr/bin/env bash
set -uo pipefail
# 30_assess_plasmids.sh  — READ-ONLY scoping for plasmid analysis
# Inventories contigs (chromosome vs plasmid candidates), inspects header
# topology, and reports MOB-suite / ABRicate availability + DB presence.
# Nothing is written or downloaded. Run from PROJECT ROOT (e.g. ~/ecoli_project).
#   bash 30_assess_plasmids.sh [genomes_dir]

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
ENVS_DIR="$MAMBA_ROOT_PREFIX/envs"
GENOMES="${1:-genomes}"
CHROM_MIN=2000000   # contigs >= 2 Mb = chromosome candidates (parent-study threshold)

echo "=== A) CONTIG INVENTORY (chromosome vs plasmid candidates; split at ${CHROM_MIN} bp) ==="
if [ ! -d "$GENOMES" ]; then
  echo "ERROR: genomes dir '$GENOMES' not found (pass it as argument 1)"
else
  printf '%-16s %8s %13s %9s %13s %s\n' Isolate nContigs Largest_bp nPlasmid PlasmidBp HeaderTopology
  n_scanned=0
  for fa in "$GENOMES"/*.fna "$GENOMES"/*.fasta "$GENOMES"/*.fa; do
    [ -e "$fa" ] || continue
    iso=$(basename "$fa"); iso="${iso%.*}"
    awk -v cmin="$CHROM_MIN" '
      /^>/ {if(s!=""){L[++n]=length(s)}; s=""; next} {s=s $0}
      END{if(s!=""){L[++n]=length(s)}
          lg=0;pc=0;pb=0
          for(i=1;i<=n;i++) if(L[i]>lg)lg=L[i]
          for(i=1;i<=n;i++) if(L[i]<cmin){pc++;pb+=L[i]}
          printf "%-16s %8d %13d %9d %13d", "'"$iso"'",n,lg,pc,pb}' "$fa"
    hint=$(grep '^>' "$fa" | grep -ioE 'circular|complete|plasmid|chromosome|topology=[a-z]+|circular=[a-z]+' | sort -u | paste -sd, -)
    printf " %s\n" "${hint:-none}"
    n_scanned=$((n_scanned+1))
  done
  echo "Genomes scanned: $n_scanned"
fi

echo
echo "=== B) HEADER STYLE (first genome, up to 12 headers) ==="
first=$(ls "$GENOMES"/*.fna "$GENOMES"/*.fasta "$GENOMES"/*.fa 2>/dev/null | head -1)
[ -n "$first" ] && { echo "file: $first"; grep '^>' "$first" | head -12; }

echo
echo "=== C) MOB-SUITE / PLASMID TOOLS ACROSS ENVS ==="
if [ -d "$ENVS_DIR" ]; then
  for env in $(ls "$ENVS_DIR"); do
    for tool in mob_recon mob_typer plasmidfinder; do
      if micromamba run -n "$env" bash -lc "command -v $tool" >/dev/null 2>&1; then
        v=$(micromamba run -n "$env" bash -lc "$tool --version 2>&1 | head -1")
        echo "  [$env] $tool : $v"
      fi
    done
  done
  echo "--- MOB-suite database presence (only for envs that have mob_recon) ---"
  for env in $(ls "$ENVS_DIR"); do
    if micromamba run -n "$env" bash -lc "command -v mob_recon" >/dev/null 2>&1; then
      echo "  [$env]:"
      micromamba run -n "$env" python - <<'PY' 2>/dev/null
import os
try:
    import mob_suite
    base=os.path.dirname(mob_suite.__file__)
    checked=[os.path.join(base,'databases')]
    if os.environ.get('MOB_DB'): checked.append(os.environ['MOB_DB'])
    for d in checked:
        if d and os.path.isdir(d):
            files=os.listdir(d)
            print("     db_dir:",d,"| n_files:",len(files),
                  "| has_mash:",any(f.endswith('.msh') for f in files),
                  "| has_fasta:",any(f.endswith(('.fas','.fasta','.fa')) for f in files))
            break
    else:
        print("     db_dir: NOT FOUND  -> mob_init needed")
except Exception as e:
    print("     mob_suite import issue:",e)
PY
    fi
  done
else
  echo "envs dir not found at $ENVS_DIR"
fi

echo
echo "=== D) ABRICATE DATABASES (cargo-assignment readiness) ==="
if [ -d "$ENVS_DIR" ]; then
  for env in $(ls "$ENVS_DIR"); do
    if micromamba run -n "$env" bash -lc "command -v abricate" >/dev/null 2>&1; then
      echo "  [$env] abricate dbs:"
      micromamba run -n "$env" abricate --list 2>/dev/null | awk 'NR==1 || /plasmidfinder|resfinder|ncbi|ecoli_vf|vfdb/{print "     "$0}'
    fi
  done
fi

echo
echo "=== DONE — paste this entire output back ==="
