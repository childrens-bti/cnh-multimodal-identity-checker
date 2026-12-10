#!/usr/bin/env bash
# Slice CRAMs at the array rs-probe sites, reading them in place in S3.
#
# The identity check only ever pileups at the sites in the panel BED, so there
# is no reason to hold whole WGS CRAMs on disk: the Fisher NF1 set is 38 CRAMs
# at 40-58 GB each, 1.84 TiB, on a 1.5 TB volume. Each slice is a few hundred
# KB, so the whole set costs ~10 MB.
#
# `samtools view -L` ALONE STREAMS THE WHOLE FILE and filters as it goes --
# 10m23s and 46 GB of egress for one sample here. `-M` takes the multi-region
# iterator, which seeks via the .crai: same 5,354 reads out, 25s. Do not drop
# the -M.
#
# samtools lives in the project image, not on the host, so the work runs in a
# container; the host side does the S3 calls, because htslib cannot read the
# SSO credential cache. The CRAM is handed in as a presigned URL and its index
# separately with -X, since a presigned URL's query string means samtools
# cannot find <url>.crai by itself.
#
# Usage:
#   slice_crams.sh [--manifest FILE] [--bed FILE] [--dest DIR]
#                  [--jobs N] [--dry-run]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
PREFIX="s3://bti-private-us-east-1-prd-gilbert-lab/harmonized"
PROFILE="${AWS_PROFILE_OVERRIDE:-cnh-sso}"
IMAGE="pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest"
REF_NAME="Homo_sapiens_assembly38.fasta"

MANIFEST="${REPO}/manifests/fisher-nf1-seq-manifest.tsv"
BED="${REPO}/panel/array_rs_sites.bed"
DEST="${REPO}/data/cram-slices"
JOBS=6
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --manifest) MANIFEST="$2"; shift 2 ;;
    --bed)      BED="$2"; shift 2 ;;
    --dest)     DEST="$2"; shift 2 ;;
    --jobs)     JOBS="$2"; shift 2 ;;
    --dry-run)  DRY_RUN=1; shift ;;
    -h|--help)  sed -n '2,22p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

for f in "$MANIFEST" "$BED" "${REPO}/data/${REF_NAME}"; do
  [[ -s "$f" ]] || { echo "missing or empty: $f" >&2; exit 1; }
done
command -v aws >/dev/null || { echo "aws cli not found" >&2; exit 1; }
command -v docker >/dev/null || { echo "docker not found" >&2; exit 1; }
aws sts get-caller-identity --profile "$PROFILE" >/dev/null 2>&1 || {
  echo "SSO session not valid. Run: aws sso login --profile ${PROFILE}" >&2
  exit 1; }

# Bioassay_ID is column 39 of the sequencing manifest; take it by name so a
# reordered manifest does not silently slice the wrong column.
ba_col="$(head -1 "$MANIFEST" | tr '\t' '\n' | grep -nx "Bioassay_ID" | cut -d: -f1)"
[[ -n "$ba_col" ]] || { echo "no Bioassay_ID column in $MANIFEST" >&2; exit 1; }
mapfile -t SAMPLES < <(awk -F'\t' -v c="$ba_col" 'NR>1 && $c != "" {print $c}' "$MANIFEST" | sort -u)
echo "==> ${#SAMPLES[@]} bioassay(s) from $(basename "$MANIFEST")"
echo "    sites: $(grep -c . "$BED") from $(basename "$BED")"
echo "    dest:  ${DEST}"

mkdir -p "$DEST"

# ---- resolve ------------------------------------------------------------
# Newest .cram object per bioassay, matching fetch_crams.sh. A bioassay with
# no CRAM in S3 is reported rather than silently skipped.
plan=""
missing=()
for ba in "${SAMPLES[@]}"; do
  listing="$(aws s3 ls "${PREFIX}/${ba}" --profile "$PROFILE" || true)"
  cram_line="$(awk '$NF ~ /\.cram$/' <<<"$listing" | sort -k1,1 -k2,2 | tail -1)"
  if [[ -z "$cram_line" ]]; then missing+=("$ba"); continue; fi
  cram_name="$(awk '{print $NF}' <<<"$cram_line")"
  if ! grep -q "${cram_name}.crai" <<<"$listing"; then
    echo "    no .crai for ${ba}; cannot seek without one, skipping" >&2
    missing+=("$ba"); continue
  fi
  plan+="${ba}	${cram_name}"$'\n'
done

if [[ ${#missing[@]} -gt 0 ]]; then
  echo
  echo "NO USABLE CRAM for: ${missing[*]}"
fi

if [[ $DRY_RUN -eq 1 ]]; then
  echo
  echo "dry run: would slice $(grep -c . <<<"$plan") CRAM(s) into ${DEST}/"
  exit 0
fi

# ---- slice --------------------------------------------------------------
slice_one () {
  local ba="$1" cram_name="$2"
  local out="${DEST}/${cram_name}"
  local tmp; tmp="$(mktemp -d)"
  trap 'rm -rf "$tmp"' RETURN

  if [[ -s "$out" && -s "${out}.crai" ]]; then
    echo "==> skip ${ba} (slice present)"
    return 0
  fi

  echo "==> slicing ${ba}"
  aws s3 cp "${PREFIX}/${cram_name}.crai" "${tmp}/in.cram.crai" \
    --profile "$PROFILE" --only-show-errors
  # Presigned here, not earlier: the URL is good for an hour, and with --jobs
  # the later samples may not start until well after the run begins.
  aws s3 presign "${PREFIX}/${cram_name}" --profile "$PROFILE" \
    --expires-in 3600 > "${tmp}/url.txt"

  docker run --rm --platform linux/amd64 \
    -v "${REPO}/data:/ref:ro" -v "${BED}:/panel.bed:ro" -v "${tmp}:/work" \
    "$IMAGE" bash -lc '
      set -euo pipefail
      URL="$(cat /work/url.txt)"
      samtools view -@ 4 -M -T "/ref/'"${REF_NAME}"'" -L /panel.bed \
        -C -o /work/out.cram -X "$URL" /work/in.cram.crai
      samtools index /work/out.cram
    '

  mv "${tmp}/out.cram" "$out"
  mv "${tmp}/out.cram.crai" "${out}.crai"
  printf '    %s  %s  %s reads\n' "$ba" \
    "$(du -h "$out" | cut -f1)" \
    "$(docker run --rm --platform linux/amd64 -v "${REPO}/data:/ref:ro" \
        -v "${DEST}:/out:ro" "$IMAGE" \
        samtools view -c -T "/ref/${REF_NAME}" "/out/${cram_name}")"
}
export -f slice_one
export DEST PREFIX PROFILE IMAGE REF_NAME REPO BED

echo
printf '%s' "$plan" | xargs -P "$JOBS" -I{} bash -c 'IFS=$'"'"'\t'"'"' read -r ba cram <<<"{}"; slice_one "$ba" "$cram"'

echo
echo "slices in ${DEST}:"
du -sh "$DEST"
ls -1 "${DEST}"/*.cram 2>/dev/null | while read -r f; do
  printf '  %-62s %8s %s\n' "$(basename "$f")" "$(du -h "$f" | cut -f1)" \
    "$([[ -s "${f}.crai" ]] && echo "indexed" || echo "NO INDEX")"
done
