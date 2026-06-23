#!/usr/bin/env bash
set -uo pipefail
#
# 25_check_reca45.sh
# Third, independent check on Zam_UTH_45 recA (the one candidate novel allele).
# (1) blastn the isolate's recA against the FULL recA allele set -> exact SNP
#     count vs the nearest allele (quantifies what ARIBA/mlst only summarised);
# (2) extract the clean recA sequence to FASTA for submission to PubMLST/
#     EnteroBase, the scheme curator, for the definitive known-vs-novel verdict.
# Run from PROJECT ROOT.

export MAMBA_ROOT_PREFIX="${MAMBA_ROOT_PREFIX:-$HOME/micromamba}"
BLAST_ENV="${BLAST_ENV:-kp-typing-v3}"
DB="ariba_ecoli_db"
ASM="genomes/Zam_UTH_45.fna"
OUT="results/mlst_reads/allele_check"; mkdir -p "$OUT"
run(){ micromamba run -n "$BLAST_ENV" "$@"; }

[[ -s "$ASM" ]] || { echo "ERROR: $ASM missing" >&2; exit 1; }

# locate a recA allele reference (handle per-locus or combined layouts)
recref=$(find "$DB" -type f \( -iname 'recA*.tfa' -o -iname 'recA*.fa' -o -iname 'recA*.fasta' -o -iname 'recA*.fas' -o -iname 'recA*.mfa' \) 2>/dev/null | head -1)
if [[ -z "$recref" ]]; then
  for f in $(find "$DB" -type f \( -name '*.fa' -o -name '*.tfa' -o -name '*.fasta' -o -name '*.fas' \) 2>/dev/null); do
    if grep -qi '>recA' "$f" 2>/dev/null; then recref="$f"; break; fi
  done
fi
if [[ -z "$recref" ]]; then
  echo "Could not find a recA allele reference. ariba_ecoli_db layout:" >&2
  find "$DB" -maxdepth 3 -type f 2>/dev/null | head -40 >&2
  exit 1
fi
echo "recA reference: $recref ($(grep -c '^>' "$recref") alleles)"
echo

echo "### Top recA alleles matching the Zam_UTH_45 assembly ###"
printf 'allele\tpident\taln_len\tmism\tgap\tallele_len\n'
run blastn -query "$recref" -subject "$ASM" \
   -outfmt '6 qseqid pident length mismatch gapopen qlen' 2>/dev/null \
   | sort -k2,2nr | head -5
echo

# nearest allele + clean extracted sequence (aligned subject seq, gaps removed)
best=$(run blastn -query "$recref" -subject "$ASM" \
   -outfmt '6 qseqid pident length mismatch gapopen sseq' 2>/dev/null \
   | sort -k2,2nr | head -1)
nearest=$(printf '%s' "$best" | cut -f1)
pid=$(printf '%s' "$best" | cut -f2)
mm=$(printf '%s' "$best" | cut -f4)
gap=$(printf '%s' "$best" | cut -f5)
seq=$(printf '%s' "$best" | cut -f6 | tr -d '-')
fa="$OUT/recA_Zam_UTH_45.fa"
{ printf '>recA_Zam_UTH_45 nearest=%s pident=%s mismatches=%s gaps=%s\n' "$nearest" "$pid" "$mm" "$gap"; printf '%s\n' "$seq"; } > "$fa"

echo "### Verdict (local) ###"
echo "Nearest known recA allele : $nearest"
echo "Percent identity          : $pid %"
echo "Mismatches / gaps         : $mm / $gap"
echo "Extracted recA length     : ${#seq} bp"
echo "Sequence written to       : $fa"
echo
echo "### Independent curator check (do this for the definitive call) ###"
echo "Submit $fa to either:"
echo "  - EnteroBase E. coli (Achtman scheme home): https://enterobase.warwick.ac.uk  (Tools > assign alleles / locus search)"
echo "  - PubMLST single-sequence query: https://pubmlst.org/  (or REST: POST the sequence to the recA locus endpoint)"
echo "A clean low mismatch count (a few SNPs, 0 gaps, full length) = genuine novel allele;"
echo "a known-allele exact match = both in-house tools mis-flagged it; many gaps/partial = artefact."
