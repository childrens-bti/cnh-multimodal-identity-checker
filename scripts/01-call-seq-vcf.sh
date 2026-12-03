#!/usr/bin/env bash
# Call a SNP panel from a CRAM, producing a VCF in the same form as the
# cohort VCFs.
#
# This mirrors the CAVATICA command that produced those VCFs: per-chromosome
# `bcftools mpileup -T <bed>` in parallel, concatenated, then `bcftools call -c`.
# The caller and the mpileup annotations are deliberately left at their
# settings so the output matches the existing *.bcf.called.vcf files -- `call -c`
# writes DP4 into INFO, which is the branch NGSCheckMate's ncm.py takes.
# FORMAT is GT:PL:AD with no DP, which is why 03 reads depth from AD.
#
# Two deviations from the CAVATICA command, both forced:
#   * `bcftools concat` replaces `vcf-concat`; vcftools is not in the image.
#   * the per-chromosome parts are concatenated in chr_list order rather than
#     `find` order, so the merged VCF is coordinate-sorted and can be indexed.
#
# Every path is required and comes from 00-run-identity-check.sh; nothing is
# hardcoded here.
#
# Usage:
#   01-call-seq-vcf.sh --cram FILE --bed FILE --ref FILE --chr-list FILE
#                      --out FILE --parts-dir DIR [--jobs N] [--keep-parts]
#                      [--dry-run]
set -euo pipefail

CRAM=""; BED=""; REF=""; CHR_LIST=""; OUT=""; PARTS=""
JOBS=8
KEEP_PARTS=0
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cram)       CRAM="$2"; shift 2 ;;
    --bed)        BED="$2"; shift 2 ;;
    --ref)        REF="$2"; shift 2 ;;
    --chr-list)   CHR_LIST="$2"; shift 2 ;;
    --out)        OUT="$2"; shift 2 ;;
    --parts-dir)  PARTS="$2"; shift 2 ;;
    --jobs)       JOBS="$2"; shift 2 ;;
    --keep-parts) KEEP_PARTS=1; shift ;;
    --dry-run)    DRY_RUN=1; shift ;;
    -h|--help)    sed -n '2,25p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

for v in CRAM BED REF CHR_LIST OUT PARTS; do
  [[ -n "${!v}" ]] || { echo "missing required --${v,,}" | tr '_' '-' >&2; exit 2; }
done
command -v bcftools >/dev/null || { echo "bcftools not found" >&2; exit 1; }
command -v samtools >/dev/null || { echo "samtools not found" >&2; exit 1; }

for f in "$CRAM" "$BED" "$REF" "$CHR_LIST"; do
  [[ -s "$f" ]] || { echo "missing or empty: $f" >&2; exit 1; }
done
# bcftools reads a region file without a .bed suffix as 1-based, which would
# shift every site by a base.
[[ "$BED" == *.bed ]] || { echo "ERROR: $BED must keep a .bed suffix" >&2; exit 1; }
[[ -s "${CRAM}.crai" ]] || {
  echo "missing index: ${CRAM}.crai (needed for per-chromosome -r)" >&2; exit 1; }

sample="$(basename "$CRAM" .cram)"

if [[ ! -s "${REF}.fai" ]]; then
  echo "==> indexing reference (one-off, ~1 min)"
  [[ $DRY_RUN -eq 1 ]] && echo "  samtools faidx ${REF}" || samtools faidx "$REF"
fi

echo "==> sample:  ${sample}"
echo "    bed:     $(basename "$BED") ($(grep -c . "$BED") sites)"
echo "    chrs:    $(grep -c . "$CHR_LIST") from $(basename "$CHR_LIST")"
echo "    jobs:    ${JOBS}"
echo "    out:     ${OUT}"

mkdir -p "$PARTS" "$(dirname "$OUT")"

# ---- 0. discard parts built from different inputs ------------------------
# pileup_one skips a part that already exists, which is what makes a killed
# run resumable -- but a part is only valid for the inputs that produced it.
# Parts left behind by a run against an older BED (or an older CRAM) would
# otherwise be concatenated into what looks like a fresh call, and the result
# would carry whichever sites that older panel happened to hold. --with-call
# does not help: it forces the call, not the pileup.
#
# So the parts are stamped with what they were built from, and anything that
# does not match the current inputs is cleared. The CRAM is stamped by size
# and mtime rather than checksummed -- these are tens of gigabytes.
stamp="bed=$(md5sum "$BED" | cut -d' ' -f1)"
stamp+=" chrs=$(md5sum "$CHR_LIST" | cut -d' ' -f1)"
stamp+=" ref=${REF}"
stamp+=" cram=${CRAM}:$(stat -c '%s:%Y' "$CRAM")"
stamp_file="${PARTS}/.inputs"

shopt -s nullglob
stale=("${PARTS}"/*.pileup.vcf "${PARTS}"/*.pileup.vcf.tmp "${PARTS}"/*.merged.vcf)
shopt -u nullglob
if [[ ${#stale[@]} -gt 0 ]] &&
   { [[ ! -f "$stamp_file" ]] || [[ "$(cat "$stamp_file")" != "$stamp" ]]; }; then
  if [[ $DRY_RUN -eq 1 ]]; then
    echo "    would clear ${#stale[@]} stale file(s) in ${PARTS}"
    echo "    (built from a different bed, chr list, reference or cram)"
  else
    echo "==> clearing ${#stale[@]} stale file(s) in ${PARTS}"
    echo "    (built from a different bed, chr list, reference or cram)"
    rm -f "${stale[@]}" "${PARTS}/pileup_list.txt"
  fi
elif [[ ${#stale[@]} -gt 0 ]]; then
  echo "    reusing $(printf '%s\n' "${stale[@]}" | grep -c '\.pileup\.vcf$') part(s) from an earlier run on these inputs"
fi
[[ $DRY_RUN -eq 1 ]] || printf '%s\n' "$stamp" > "$stamp_file"

# ---- 1. per-chromosome pileup -------------------------------------------
# -r jumps to the chromosome using the .crai, -T restricts to the panel.
pileup_one() {
  chr="$1"
  out="${PARTS}/${sample}.${chr}.pileup.vcf"
  if [[ -s "$out" ]]; then
    echo "    skip ${chr} (part exists)"
    return 0
  fi
  bcftools mpileup --output "${out}.tmp" --fasta-ref "$REF" \
    -r "$chr" -T "$BED" "$CRAM"
  mv "${out}.tmp" "$out"
  echo "    done ${chr} ($(grep -vc '^#' "$out") records)"
}
export -f pileup_one
export PARTS sample REF BED CRAM

if [[ $DRY_RUN -eq 1 ]]; then
  echo "dry run; would run, for each chromosome in ${CHR_LIST}:"
  chr="$(head -1 "$CHR_LIST")"
  echo "  bcftools mpileup --output ${PARTS}/${sample}.${chr}.pileup.vcf \\"
  echo "    --fasta-ref ${REF} -r ${chr} -T ${BED} ${CRAM}"
  echo "then concatenate the parts in chr_list order and:"
  echo "  bcftools call -c <merged> > ${OUT}.tmp && mv ${OUT}.tmp ${OUT}"
  exit 0
fi

echo "==> pileup over $(grep -c . "$CHR_LIST") chromosomes, ${JOBS} at a time"
grep . "$CHR_LIST" | xargs -I{} -P "$JOBS" bash -c 'pileup_one "$@"' _ {}

# ---- 2. concatenate in chr_list order ------------------------------------
list="${PARTS}/pileup_list.txt"
: > "$list"
while read -r chr; do
  [[ -n "$chr" ]] || continue
  part="${PARTS}/${sample}.${chr}.pileup.vcf"
  [[ -s "$part" ]] || { echo "missing part for ${chr}" >&2; exit 1; }
  echo "$part" >> "$list"
done < "$CHR_LIST"

merged="${PARTS}/${sample}.merged.vcf"
echo "==> concatenating $(grep -c . "$list") parts"
bcftools concat --file-list "$list" -Ov -o "$merged"

# ---- 3. call -------------------------------------------------------------
echo "==> calling"
# Written aside and moved into place, the same way pileup_one handles its
# parts. A redirect writes $OUT the moment the call starts, so a run that dies
# partway leaves a non-empty, truncated VCF -- and 00 skips a CRAM whose VCF is
# non-empty, so that truncated file would be silently reused from then on.
bcftools call -c "$merged" > "${OUT}.tmp"
mv "${OUT}.tmp" "$OUT"

echo
echo "wrote ${OUT}"
echo "  records:   $(grep -vc '^#' "$OUT")"
echo "  panel:     $(grep -c . "$BED") sites in the bed"
grep -q DP4 "$OUT" && echo "  DP4:       present" || echo "  DP4:       ABSENT"

if [[ $KEEP_PARTS -eq 0 ]]; then
  rm -rf "$PARTS"
else
  echo "  parts:     ${PARTS}"
fi
