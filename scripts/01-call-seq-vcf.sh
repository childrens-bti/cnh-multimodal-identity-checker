#!/usr/bin/env bash
# Call the array rs identity panel from a CRAM, producing a VCF in the same
# form as the cohort VCFs.
#
# One `bcftools mpileup -R <bed>` pass over the ~65 array sites, piped into
# `bcftools call -c`. The caller and the mpileup annotations are deliberately
# left at their defaults so the output matches the existing *.bcf.called.vcf
# files -- `call -c` writes DP4 into INFO, and FORMAT is GT:PL:AD with no DP,
# which is why 03 reads depth from AD.
#
# -R seeks to each site through the .crai rather than reading the CRAM end to
# end. That is the whole point: the panel is 65 positions, so a run takes
# minutes instead of the hours an -r/-T sweep spent reading every read in a
# ~50 GB CRAM to keep 65 of them. It also means there is nothing to
# parallelise and no per-chromosome parts to stage, resume or invalidate.
#
# -I (--skip-indels) because this panel is 65 SNVs and an indel record only
# ever gets in their way. mpileup otherwise emits a separate record at an
# indel candidate, and `call -c` keeps it even when it calls no indel: at a
# panel position that second record is written REF/./0/0, which reads as a
# hom-ref SNV call and overwrites the real genotype. The reader in
# scripts/lib/vcf-genotypes.R drops such records for VCFs called elsewhere,
# but the ones this script writes should not contain them in the first place.
#
# The BED must be the array panel, not the 20,920-site NGSCheckMate panel:
# 03 compares the array sites and nothing else. If you need VCFs that also
# feed NGSCheckMate, call that panel separately -- do not widen this one.
#
# Every path is required and comes from 00-run-identity-check.sh; nothing is
# hardcoded here.
#
# Usage:
#   01-call-seq-vcf.sh --cram FILE --bed FILE --ref FILE --out FILE
#                      [--dry-run]
set -euo pipefail

CRAM=""; BED=""; REF=""; OUT=""
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cram)       CRAM="$2"; shift 2 ;;
    --bed)        BED="$2"; shift 2 ;;
    --ref)        REF="$2"; shift 2 ;;
    --out)        OUT="$2"; shift 2 ;;
    --dry-run)    DRY_RUN=1; shift ;;
    -h|--help)    sed -n '2,26p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

for v in CRAM BED REF OUT; do
  [[ -n "${!v}" ]] || { echo "missing required --${v,,}" | tr '_' '-' >&2; exit 2; }
done
command -v bcftools >/dev/null || { echo "bcftools not found" >&2; exit 1; }
command -v samtools >/dev/null || { echo "samtools not found" >&2; exit 1; }

for f in "$CRAM" "$BED" "$REF"; do
  [[ -s "$f" ]] || { echo "missing or empty: $f" >&2; exit 1; }
done
# bcftools reads a region file without a .bed suffix as 1-based, which would
# shift every site by a base.
[[ "$BED" == *.bed ]] || { echo "ERROR: $BED must keep a .bed suffix" >&2; exit 1; }
[[ -s "${CRAM}.crai" ]] || {
  echo "missing index: ${CRAM}.crai (needed to seek with -R)" >&2; exit 1; }

sample="$(basename "$CRAM" .cram)"

if [[ ! -s "${REF}.fai" ]]; then
  echo "==> indexing reference (one-off, ~1 min)"
  [[ $DRY_RUN -eq 1 ]] && echo "  samtools faidx ${REF}" || samtools faidx "$REF"
fi

echo "==> sample:  ${sample}"
echo "    bed:     $(basename "$BED") ($(grep -c . "$BED") sites)"
echo "    out:     ${OUT}"

mkdir -p "$(dirname "$OUT")"

if [[ $DRY_RUN -eq 1 ]]; then
  echo "dry run; would run:"
  echo "  bcftools mpileup -I --fasta-ref ${REF} -R ${BED} ${CRAM} |"
  echo "    bcftools call -c > ${OUT}.tmp && mv ${OUT}.tmp ${OUT}"
  exit 0
fi

# Written aside and moved into place. A redirect writes $OUT the moment the
# call starts, so a run that dies partway leaves a non-empty, truncated VCF --
# and 00 skips a CRAM whose VCF is non-empty, so that truncated file would be
# silently reused from then on.
#
# pipefail is set, so a failure in mpileup fails the pipeline and the .tmp is
# never moved into place.
echo "==> pileup at $(grep -c . "$BED") sites, then call"
bcftools mpileup -I --fasta-ref "$REF" -R "$BED" "$CRAM" |
  bcftools call -c > "${OUT}.tmp"
# -f because an existing VCF may be owned by another user or read-only -- a
# run inside the container writes as root, a run outside as you. Without it
# `mv` stops to ask, and a recall over an earlier run's output hangs on a
# prompt that nothing is there to answer.
mv -f "${OUT}.tmp" "$OUT"

echo
echo "wrote ${OUT}"
echo "  records:   $(grep -vc '^#' "$OUT")"
echo "  panel:     $(grep -c . "$BED") sites in the bed"
grep -q DP4 "$OUT" && echo "  DP4:       present" || echo "  DP4:       ABSENT"
