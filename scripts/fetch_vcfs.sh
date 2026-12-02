#!/usr/bin/env bash
# Retrieve RBT cohort bcf.called VCFs from S3 and prepare them for
# NGSCheckMate / somalier.
#
# The source objects are PLAIN, UNCOMPRESSED .vcf -- there are no .gz or .tbi
# companions in S3 (verified: all 114 *.bcf.called.* objects under the
# harmonized/ prefix end in .vcf). somalier extract needs a bgzipped+indexed
# VCF, so this script creates the .vcf.gz / .vcf.gz.tbi locally.
#
# Usage:
#   scripts/fetch_vcfs.sh [--keep-plain] [--no-index] [--jobs N]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
URI_TSV="${REPO}/inputs/rbt_cohort_bcf_called_vcf_s3_uris.txt"
DEST="${REPO}/inputs/vcfs"
MANIFEST_DIR="${REPO}/manifests"
PROFILE="${AWS_PROFILE_OVERRIDE:-cnh-sso}"

KEEP_PLAIN=0
DO_INDEX=1
JOBS=8

while [[ $# -gt 0 ]]; do
  case "$1" in
    --keep-plain) KEEP_PLAIN=1; shift ;;
    --no-index)   DO_INDEX=0; shift ;;
    --jobs)       JOBS="$2"; shift 2 ;;
    -h|--help)    sed -n '2,12p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

[[ -f "$URI_TSV" ]] || { echo "missing URI list: $URI_TSV" >&2; exit 1; }

echo "==> checking prerequisites"
command -v aws >/dev/null || { echo "aws cli not found" >&2; exit 1; }
if [[ $DO_INDEX -eq 1 ]]; then
  for t in bgzip tabix; do
    command -v "$t" >/dev/null || {
      echo "ERROR: '$t' not found. Install with:" >&2
      echo "  mamba env create -f ${REPO}/envs/identity_env.yml && conda activate identity_env" >&2
      echo "Or re-run with --no-index to download only." >&2
      exit 1
    }
  done
fi

echo "==> verifying SSO session for profile '${PROFILE}'"
aws sts get-caller-identity --profile "$PROFILE" >/dev/null 2>&1 || {
  echo "SSO session not valid. Run: aws sso login --profile ${PROFILE}" >&2
  exit 1
}

mkdir -p "$DEST" "$MANIFEST_DIR"

# ---- 1. download ---------------------------------------------------------
# Column 5 of the TSV is the s3_uri; row 1 is a header.
tail -n +2 "$URI_TSV" | awk -F'\t' 'NF>=5 && $5 ~ /^s3:\/\// {print $5}' | sort -u \
  > "${DEST}/.uris.txt"

N=$(wc -l < "${DEST}/.uris.txt")
echo "==> downloading ${N} VCFs to ${DEST} (${JOBS} parallel)"

export AWS_PROFILE_FOR_PULL="$PROFILE" DEST_FOR_PULL="$DEST"
pull_one() {
  uri="$1"
  base="$(basename "$uri")"
  out="${DEST_FOR_PULL}/${base}"
  if [[ -s "$out" ]]; then
    remote=$(aws s3api head-object --profile "$AWS_PROFILE_FOR_PULL" \
               --bucket "$(echo "$uri" | cut -d/ -f3)" \
               --key "$(echo "$uri" | cut -d/ -f4-)" \
               --query ContentLength --output text 2>/dev/null || echo -1)
    local_sz=$(stat -c%s "$out")
    if [[ "$remote" == "$local_sz" ]]; then
      echo "    skip (complete): $base"; return 0
    fi
  fi
  aws s3 cp "$uri" "$out" --profile "$AWS_PROFILE_FOR_PULL" --only-show-errors \
    && echo "    ok: $base"
}
export -f pull_one

xargs -a "${DEST}/.uris.txt" -P "$JOBS" -I{} bash -c 'pull_one "$@"' _ {}

# ---- 2. verify every requested file landed, at full size -----------------
echo "==> verifying sizes against S3"
fail=0
while read -r uri; do
  base="$(basename "$uri")"; out="${DEST}/${base}"
  remote=$(aws s3api head-object --profile "$PROFILE" \
             --bucket "$(echo "$uri" | cut -d/ -f3)" \
             --key "$(echo "$uri" | cut -d/ -f4-)" \
             --query ContentLength --output text)
  if [[ ! -s "$out" ]]; then echo "  MISSING: $base" >&2; fail=1; continue; fi
  local_sz=$(stat -c%s "$out")
  [[ "$remote" == "$local_sz" ]] || { echo "  SIZE MISMATCH: $base ($local_sz vs $remote)" >&2; fail=1; }
done < "${DEST}/.uris.txt"
[[ $fail -eq 0 ]] || { echo "verification failed" >&2; exit 1; }
echo "    all ${N} files verified"

# ---- 3. md5sums ----------------------------------------------------------
echo "==> writing md5sums"
( cd "$DEST" && md5sum ./*.bcf.called.vcf > md5sums.txt )

# ---- 4. bgzip + tabix ----------------------------------------------------
if [[ $DO_INDEX -eq 1 ]]; then
  echo "==> bgzip + tabix (required by somalier extract)"
  for f in "${DEST}"/*.bcf.called.vcf; do
    gz="${f}.gz"
    if [[ -s "${gz}.tbi" && "${gz}.tbi" -nt "$f" ]]; then
      echo "    skip (indexed): $(basename "$gz")"; continue
    fi
    bgzip -@ 4 -c "$f" > "$gz"
    if ! tabix -f -p vcf "$gz" 2>/dev/null; then
      echo "    unsorted, running bcftools sort: $(basename "$f")"
      command -v bcftools >/dev/null || { echo "bcftools needed to sort" >&2; exit 1; }
      bcftools sort -Oz -o "${gz}.tmp" "$gz" && mv "${gz}.tmp" "$gz"
      tabix -f -p vcf "$gz"
    fi
    echo "    indexed: $(basename "$gz")"
    [[ $KEEP_PLAIN -eq 1 ]] || rm -f "$f"
  done
fi

# ---- 5. manifests --------------------------------------------------------
echo "==> writing manifests"
SUFFIX=".bcf.called.vcf"; [[ $DO_INDEX -eq 1 ]] && SUFFIX=".bcf.called.vcf.gz"

# Map subject -> bioassay -> file. The VCF's INTERNAL sample name (what
# somalier/NGSCheckMate report) is usually the CRAM basename, NOT the RR*
# subject ID, so keep this crosswalk for interpreting results.
{
  printf 'sample_name\tBioassay_ID\tsample_type\texperimental_strategy\tlocal_path\tvcf_sample_name\n'
  tail -n +2 "$URI_TSV" | awk -F'\t' -v d="$DEST" -v sfx="$SUFFIX" 'NF>=5 {
      n=split($5,a,"/"); b=a[n]; sub(/\.bcf\.called\.vcf$/,"",b);
      printf "%s\t%s\t%s\t%s\t%s/%s%s\n", $1,$2,$3,$4,d,b,sfx }' \
  | while IFS=$'\t' read -r sn ba st es path; do
      vsn=""
      if command -v bcftools >/dev/null && [[ -s "$path" ]]; then
        vsn=$(bcftools query -l "$path" 2>/dev/null | paste -sd, -)
      fi
      printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$sn" "$ba" "$st" "$es" "$path" "$vsn"
    done
} > "${MANIFEST_DIR}/vcf_sample_map.tsv"

# NGSCheckMate VCF-mode input list (one path per line)
awk -F'\t' 'NR>1 {print $5}' "${MANIFEST_DIR}/vcf_sample_map.tsv" \
  > "${MANIFEST_DIR}/ngscheckmate_vcf_list.txt"

rm -f "${DEST}/.uris.txt"

echo
echo "==> done"
echo "    VCFs:      ${DEST}"
echo "    md5sums:   ${DEST}/md5sums.txt"
echo "    crosswalk: ${MANIFEST_DIR}/vcf_sample_map.tsv"
echo "    NCM list:  ${MANIFEST_DIR}/ngscheckmate_vcf_list.txt"
ls -1 "${DEST}" | sed 's/^/      /'
