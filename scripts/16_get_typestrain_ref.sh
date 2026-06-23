#!/usr/bin/env bash
set -euo pipefail
#
# 16_get_typestrain_ref.sh
# Download the E. coli TYPE STRAIN assembly (ATCC 11775 = DSM 30083 = U5/41),
# complete genome from Wadley et al. 2019 = GCF_003018035.1, for ANI speciation.
# Primary route: NCBI datasets CLI. Fallback: ENA by accession.
# Run from PROJECT ROOT.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
TYPING_ENV="${TYPING_ENV:-ecoli-typing}"
ACC="${1:-GCF_003018035.1}"
ENA_ACC="${2:-GCA_003018035.1}"

REFDIR="ref"
mkdir -p "$REFDIR" results/logs
OUT="${REFDIR}/Ecoli_typestrain_${ACC}.fna"

if [[ -s "$OUT" && "$(head -c1 "$OUT")" == ">" ]]; then
  echo "Reference already present: $OUT ($(grep -c '^>' "$OUT") contigs)"; exit 0
fi

got=""
# --- Primary: NCBI datasets (install into typing env if missing) ---
if ! micromamba run -n "$TYPING_ENV" datasets --version >/dev/null 2>&1; then
  echo "==> installing ncbi-datasets-cli into $TYPING_ENV"
  micromamba install -y -n "$TYPING_ENV" -c conda-forge ncbi-datasets-cli >/dev/null 2>&1 || true
fi
if micromamba run -n "$TYPING_ENV" datasets --version >/dev/null 2>&1; then
  echo "==> NCBI datasets: $ACC"
  if micromamba run -n "$TYPING_ENV" datasets download genome accession "$ACC" \
        --include genome --filename "${REFDIR}/ref.zip" 2>>results/logs/ani_ref.log; then
    ( cd "$REFDIR" && unzip -o -q ref.zip )
    fna=$(find "${REFDIR}/ncbi_dataset" -name "*.fna" 2>/dev/null | head -n1 || true)
    [[ -n "$fna" ]] && cp "$fna" "$OUT" && got="ncbi"
  fi
fi

# --- Fallback: ENA assembly FASTA by accession ---
if [[ -z "$got" ]]; then
  echo "==> datasets route failed; trying ENA $ENA_ACC"
  if curl -fsSL --retry 4 "https://www.ebi.ac.uk/ena/browser/api/fasta/${ENA_ACC}?download=true" -o "${OUT}.raw"; then
    gzip -dcf "${OUT}.raw" > "$OUT"; rm -f "${OUT}.raw"
    [[ "$(head -c1 "$OUT")" == ">" ]] && got="ena"
  fi
fi

if [[ -n "$got" && -s "$OUT" ]]; then
  echo "Reference saved via $got -> $OUT ($(grep -c '^>' "$OUT") contigs)"
  echo "type_strain_reference: $ACC / $ENA_ACC (E. coli ATCC 11775 = DSM 30083)" >> results/logs/versions.txt
else
  echo "ERROR: could not obtain the type-strain reference by either route." >&2; exit 1
fi
