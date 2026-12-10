#!/usr/bin/env bash
# Download CRAMs and their indexes from S3, for testing the sequencing side of
# the identity check.
#
# The default set is RR199's tumour and normal as a control, plus every
# RR90/RR91-labelled sequencing sample that has a CRAM -- the RR90/RR91
# tumour labels are what the identity check is being run to settle, so the
# label a file carries is not used to decide whether to fetch it. Any already
# complete on disk are skipped, so re-running is cheap.
#
# NOT every sample has a .crai in S3, and a bioassay can have several CRAM
# objects, sometimes spread across prefixes -- an earlier alignment in one and
# a re-alignment in another. Every prefix in PREFIXES is searched for every
# bioassay, the newest object wins, and the .crai is taken from beside it. It
# does NOT build the missing ones -- step 01 needs them, but indexing can be
# done later, in the container:
#   for c in data/cram/*.cram; do [ -s "$c.crai" ] || samtools index -@ 8 "$c"; done
#
# Usage:
#   fetch_crams.sh [--bioassay BA_XXXX]... [--dest DIR] [--dry-run]
#   --bioassay may be repeated; it replaces the default set.
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"

# Harmonized CRAMs are split across more than one prefix, and the same
# bioassay can appear under several of them -- an earlier alignment in one, a
# re-alignment in another. Every prefix is searched for every bioassay and the
# newest object wins, so nothing here is keyed to a particular sample.
#
# Taking the newest matters beyond tidiness: a superseded alignment can carry
# an @RG SM tag naming a different donor, and bcftools mpileup copies SM into
# the VCF, which would report one donor's genotypes under another's name.
PREFIXES=(
  "s3://bti-private-us-east-1-prd-fonseca-lab/rare-brain-tumor-program/harmonized"
  "s3://bti-private-us-east-1-prd-fonseca-lab/harmonized"
)
PROFILE="${AWS_PROFILE_OVERRIDE:-cnh-sso}"
DEST="${REPO}/data/cram"
DRY_RUN=0
SAMPLES=()

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bioassay) SAMPLES+=("$2"); shift 2 ;;
    --dest)     DEST="$2"; shift 2 ;;
    --dry-run)  DRY_RUN=1; shift ;;
    -h|--help)  sed -n '2,17p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

if [[ ${#SAMPLES[@]} -eq 0 ]]; then
  # RR199, whose tumour/normal pairing is consistent across every source and
  # so serves as the control, plus every RR90/RR91-labelled sequencing sample
  # that has a CRAM.
  #
  # The RR90 vs RR91 labels on the tumours are exactly what is in question:
  # the histologies and manifests disagree, so all of them are fetched and the
  # identity check decides. The donor shown is only the label each file
  # currently carries.
  SAMPLES=(
    BA_Y7YGHM4N   # RR199  Tumor   WGS       control; already fetched
    BA_3QEZG9N8   # RR199  Normal  WGS       control

    BA_P5G8YSWE   # RR91   Tumor   WGS
    BA_DM2WHGM0   # RR91   Tumor   WXS       manifest only, not in histologies
    BA_YEDE31BD   # RR91   Tumor   RNA-Seq
    BA_01CEJ746   # RR90   Tumor   WXS       RR91 per the manifest
    BA_T9FZKZQ1   # RR90   Tumor   RNA-Seq

    BA_JE14QK92   # RR90   Normal  WGS
  )
fi

# GNU coreutils, not the BSD versions macOS ships: `stat -c` and
# `df --block-size` are both used below, and on macOS they fail with a usage
# error part way through -- after the listing, and in the download loop after
# the first file is already on disk. Checked here so the script says what is
# wrong instead.
stat -c %s "${BASH_SOURCE[0]}" >/dev/null 2>&1 || {
  echo "this needs GNU coreutils (stat -c, df --block-size)." >&2
  echo "Run it on a Linux host such as the EC2 instance, not on macOS." >&2
  exit 1; }

command -v aws >/dev/null || { echo "aws cli not found" >&2; exit 1; }
aws sts get-caller-identity --profile "$PROFILE" >/dev/null 2>&1 || {
  echo "SSO session not valid. Run: aws sso login --profile ${PROFILE}" >&2
  exit 1
}

# ---- resolve ------------------------------------------------------------
echo "==> resolving ${#SAMPLES[@]} bioassay(s)"
plan=""        # bioassay<TAB>cram<TAB>size<TAB>crai_or_dash<TAB>crai_size<TAB>s3_prefix
total=0
missing=()
for ba in "${SAMPLES[@]}"; do
  # Pool every prefix, then take the newest .cram across all of them. "Newest"
  # is the _YYYYMMDD stamp in the object name where there is one, because that
  # is when the sample was aligned; S3 LastModified only says when the object
  # was written to this bucket, which a copy or a restore resets. Objects with
  # no stamp fall back to LastModified and so sort below any that have one.
  cands=""
  for src in "${PREFIXES[@]}"; do
    # A prefix that holds nothing for this bioassay makes `aws s3 ls` exit 1,
    # which is a normal result here, not a failure -- hence the `|| true`.
    cands+="$( { aws s3 ls "${src}/${ba}" --profile "$PROFILE" 2>/dev/null || true; } |
      awk -v src="$src" '$NF ~ /\.cram$/ {
        d = 0
        if (match($NF, /_(19|20)[0-9]{6}([^0-9]|$)/)) d = substr($NF, RSTART+1, 8) + 0
        printf "%d\t%s %s\t%s\t%s\t%s\n", d, $1, $2, $3, $NF, src
      }')"$'\n'
  done
  cram_line="$(grep -v '^[[:space:]]*$' <<<"$cands" | sort -k1,1n -k2,2 | tail -1)"
  if [[ -z "$cram_line" ]]; then
    missing+=("$ba")
    continue
  fi
  IFS=$'\t' read -r _ _ cram_size cram_name src <<<"$cram_line"
  crai_line="$( { aws s3 ls "${src}/${cram_name}.crai" --profile "$PROFILE" 2>/dev/null || true; } |
    awk -v n="${cram_name}.crai" '$NF == n')"
  if [[ -n "$crai_line" ]]; then
    crai_name="${cram_name}.crai"
    crai_size="$(awk '{print $3}' <<<"$crai_line")"
  else
    crai_name="-"
    crai_size=0
  fi
  plan+="${ba}	${cram_name}	${cram_size}	${crai_name}	${crai_size}	${src}"$'\n'
  total=$(( total + cram_size + crai_size ))
done

printf '\n%-14s %-48s %10s  %s\n' BIOASSAY CRAM SIZE INDEX
while IFS=$'\t' read -r ba cram size crai _; do
  [[ -n "$ba" ]] || continue
  have=""
  [[ -s "${DEST}/${cram}" && "$(stat -c %s "${DEST}/${cram}" 2>/dev/null)" == "$size" ]] \
    && have="  (already complete)"
  printf '%-14s %-48s %7.1f GB  %s%s\n' "$ba" "$cram" \
    "$(awk -v s="$size" 'BEGIN{print s/1024/1024/1024}')" \
    "$([[ "$crai" == "-" ]] && echo "index later" || echo "from S3")" "$have"
done <<<"$plan"
printf '%-14s %-48s %7.1f GB\n' TOTAL "" \
  "$(awk -v s="$total" 'BEGIN{print s/1024/1024/1024}')"

if [[ ${#missing[@]} -gt 0 ]]; then
  echo
  echo "NO CRAM IN S3 for: ${missing[*]}"
  echo "  (their called VCFs and annotations are there, but no alignment file;"
  echo "   nothing to download, so these are skipped)"
fi

avail="$(df -P --block-size=1 "$(dirname "$DEST")" | awk 'NR==2{print $4}')"
if (( avail < total )); then
  echo "not enough free space: need ${total}, have ${avail}" >&2
  exit 1
fi

if [[ $DRY_RUN -eq 1 ]]; then
  echo
  echo "dry run: would download to ${DEST}/"
  exit 0
fi

# ---- download -----------------------------------------------------------
mkdir -p "$DEST"
while IFS=$'\t' read -r ba cram size crai crai_size src; do
  [[ -n "$ba" ]] || continue
  out="${DEST}/${cram}"
  if [[ -s "$out" && "$(stat -c %s "$out")" == "$size" ]]; then
    echo "==> skip ${cram} (already complete)"
  else
    echo "==> downloading ${cram}"
    aws s3 cp "${src}/${cram}" "$out" --profile "$PROFILE" --only-show-errors
    local_size="$(stat -c %s "$out")"
    [[ "$local_size" == "$size" ]] || {
      echo "size mismatch for ${cram}: local ${local_size}, S3 ${size}" >&2; exit 1; }
  fi

  if [[ -s "${out}.crai" ]]; then
    echo "    index present"
  elif [[ "$crai" != "-" ]]; then
    echo "    fetching ${crai}"
    aws s3 cp "${src}/${crai}" "${out}.crai" --profile "$PROFILE" --only-show-errors
  else
    echo "    no .crai in S3; index it later"
  fi
done <<<"$plan"

echo
echo "CRAMs in ${DEST}:"
ls -1 "${DEST}"/*.cram 2>/dev/null | while read -r f; do
  printf '  %-50s %s\n' "$(basename "$f")" \
    "$([[ -s "${f}.crai" ]] && echo "indexed" || echo "NO INDEX")"
done
