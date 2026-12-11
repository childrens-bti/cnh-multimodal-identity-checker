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
# EVERY CRAM that can be sliced is sliced: every prefix given is listed, and
# each bioassay found there is sliced from its newest CRAM that has a .crai
# beside it. A superseded alignment is not sliced -- the newest is the one
# meant, and an older one can carry another donor's @RG SM tag. --manifest
# narrows the set to the bioassays listed in a TSV; without it, the whole
# prefix is sliced.
#
# Which CRAM belongs to a bioassay is decided in scripts/data/lib/s3-crams.sh,
# shared with fetch_crams.sh, so slicing and downloading cannot pick different
# files for one sample.
#
# Usage:
#   slice_crams.sh [--prefix S3URI]... [--manifest FILE] [--bed FILE]
#                  [--dest DIR] [--jobs N] [--dry-run]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO}/scripts/data/lib/s3-crams.sh"
# The prefix list lives in lib/s3-crams.sh, shared with fetch_crams.sh, so a
# prefix added for downloading is searched for slicing too. --prefix replaces
# it.
PREFIXES=()
PROFILE="${AWS_PROFILE_OVERRIDE:-cnh-sso}"
IMAGE="pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest"
REF_NAME="Homo_sapiens_assembly38.fasta"

# Optional: a TSV with a Bioassay_ID column, to slice only those bioassays.
# Empty means every bioassay in the prefixes.
MANIFEST=""
BED="${REPO}/panel/array_rs_sites.bed"
DEST="${REPO}/data/cram-slices"
JOBS=6
DRY_RUN=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --prefix)   PREFIXES+=("$2"); shift 2 ;;
    --manifest) MANIFEST="$2"; shift 2 ;;
    --bed)      BED="$2"; shift 2 ;;
    --dest)     DEST="$2"; shift 2 ;;
    --jobs)     JOBS="$2"; shift 2 ;;
    --dry-run)  DRY_RUN=1; shift ;;
    -h|--help)  sed -n '2,33p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

[[ ${#PREFIXES[@]} -gt 0 ]] || PREFIXES=("${S3_CRAM_PREFIXES[@]}")
for f in "$BED" "${REPO}/data/${REF_NAME}"; do
  [[ -s "$f" ]] || { echo "missing or empty: $f" >&2; exit 1; }
done
[[ -z "$MANIFEST" || -s "$MANIFEST" ]] || {
  echo "missing or empty: $MANIFEST" >&2; exit 1; }
command -v aws >/dev/null || { echo "aws cli not found" >&2; exit 1; }
command -v docker >/dev/null || { echo "docker not found" >&2; exit 1; }
aws sts get-caller-identity --profile "$PROFILE" >/dev/null 2>&1 || {
  echo "SSO session not valid. Run: aws sso login --profile ${PROFILE}" >&2
  exit 1; }

# A manifest is optional, and is only ever a filter. Bioassay_ID is taken by
# name rather than by position, so a reordered manifest does not silently
# select the wrong column.
filter="-"
if [[ -n "$MANIFEST" ]]; then
  ba_col="$(head -1 "$MANIFEST" | tr '\t' '\n' | grep -nx "Bioassay_ID" | cut -d: -f1)"
  [[ -n "$ba_col" ]] || { echo "no Bioassay_ID column in $MANIFEST" >&2; exit 1; }
  filter="$(mktemp)"
  awk -F'\t' -v c="$ba_col" 'NR>1 && $c != "" {print $c}' "$MANIFEST" | sort -u > "$filter"
  echo "==> $(grep -c . "$filter") bioassay(s) from $(basename "$MANIFEST")"
else
  echo "==> every bioassay found under ${#PREFIXES[@]} prefix(es)"
fi
trap '[[ "$filter" == "-" ]] || rm -f "$filter"' EXIT
echo "    sites: $(grep -c . "$BED") from $(basename "$BED")"
echo "    dest:  ${DEST}"

mkdir -p "$DEST"

# ---- resolve ------------------------------------------------------------
# The newest CRAM per bioassay that has a .crai beside it. Without an index
# samtools cannot seek, and -L alone would stream the whole object, so an
# unindexed CRAM is not sliceable at all -- but a bioassay whose NEWEST CRAM
# has no index is not skipped either: the newest INDEXED one is taken, and
# reported, so the set sliced is every CRAM that can be.
plan="$(s3_cram_plan "$PROFILE" 1 "$filter" "${PREFIXES[@]}")"
plan="${plan}"$'\n'
n_plan="$(grep -c . <<<"$plan" || true)"

missing=()
if [[ "$filter" != "-" ]]; then
  while read -r ba; do
    [[ -n "$ba" ]] || continue
    grep -q "^${ba}	" <<<"$plan" || missing+=("$ba")
  done < "$filter"
fi

printf '\n%-14s %-52s %10s\n' BIOASSAY CRAM SIZE
while IFS=$'\t' read -r ba cram size _ _ src; do
  [[ -n "$ba" ]] || continue
  printf '%-14s %-52s %7.1f GB\n' "$ba" "$cram" \
    "$(awk -v s="$size" 'BEGIN{print s/1024/1024/1024}')"
done <<<"$plan"

if [[ ${#missing[@]} -gt 0 ]]; then
  echo
  echo "NO CRAM IN S3 for: ${missing[*]}"
  echo "  (no .cram under any prefix searched, or none with a .crai beside"
  echo "   it -- slicing seeks through the index, so an unindexed CRAM cannot"
  echo "   be sliced in place. Fetch and index those with fetch_crams.sh and"
  echo "   index_crams.sh instead; the lines above say which was the case)"
fi

if [[ $DRY_RUN -eq 1 ]]; then
  echo
  echo "dry run: would slice ${n_plan} CRAM(s) into ${DEST}/"
  exit 0
fi

# ---- slice --------------------------------------------------------------
slice_one () {
  local ba="$1" cram_name="$2" src="$3"
  local out="${DEST}/${cram_name}"
  local tmp; tmp="$(mktemp -d)"
  trap 'rm -rf "$tmp"' RETURN

  if [[ -s "$out" && -s "${out}.crai" ]]; then
    echo "==> skip ${ba} (slice present)"
    return 0
  fi

  echo "==> slicing ${ba}"
  aws s3 cp "${src}/${cram_name}.crai" "${tmp}/in.cram.crai" \
    --profile "$PROFILE" --only-show-errors
  # Presigned here, not earlier: the URL is good for an hour, and with --jobs
  # the later samples may not start until well after the run begins.
  aws s3 presign "${src}/${cram_name}" --profile "$PROFILE" \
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

  # Both files or neither. samtools dying part way leaves a truncated
  # out.cram behind, and moving that into place published a CRAM with no
  # index that the rest of the pipeline would read as a whole sample. The
  # index goes first, so nothing ever sees a slice without one.
  [[ -s "${tmp}/out.cram" && -s "${tmp}/out.cram.crai" ]] || {
    echo "!! ${ba}: slicing produced no complete CRAM+index, nothing moved" >&2
    return 1; }
  mv "${tmp}/out.cram.crai" "${out}.crai"
  mv "${tmp}/out.cram" "$out"
  printf '    %s  %s  %s reads\n' "$ba" \
    "$(du -h "$out" | cut -f1)" \
    "$(docker run --rm --platform linux/amd64 -v "${REPO}/data:/ref:ro" \
        -v "${DEST}:/out:ro" "$IMAGE" \
        samtools view -c -T "/ref/${REF_NAME}" "/out/${cram_name}")"
}
export -f slice_one
export DEST PROFILE IMAGE REF_NAME REPO BED

echo
# set -euo pipefail inside the child: xargs starts a fresh shell, which does
# NOT inherit it, so a failed aws or docker step used to be stepped over and
# slice_one carried on to the mv. A sample that failed to slice was then
# simply absent from the final table, with the script exiting 0.
#
# xargs returns 123 if any child failed. That is caught rather than left to
# set -e, so the failures can be named before the script exits non-zero.
slice_status=0
printf '%s' "$plan" | xargs -P "$JOBS" -I{} bash -c '
  set -euo pipefail
  IFS=$'"'"'\t'"'"' read -r ba cram size crai crai_size src <<<"{}"
  slice_one "$ba" "$cram" "$src"' || slice_status=$?

if [[ $slice_status -ne 0 ]]; then
  echo
  echo "!! at least one slice FAILED (xargs exit ${slice_status}). The listing"
  echo "   below says which bioassays have a slice; the rest were not written."
  echo "   A missing slice is a sample that never reaches the comparison, so"
  echo "   rerun before reading the results -- slicing is resumable, a slice"
  echo "   already present is skipped."
fi

echo
echo "slices in ${DEST}:"
du -sh "$DEST"
# || true: an empty DEST is a result to report, not a reason to exit here --
# the exit status below is the one that says whether the slicing worked.
ls -1 "${DEST}"/*.cram 2>/dev/null | { while read -r f; do
  printf '  %-62s %8s %s\n' "$(basename "$f")" "$(du -h "$f" | cut -f1)" \
    "$([[ -s "${f}.crai" ]] && echo "indexed" || echo "NO INDEX")"
done; } || true

exit $slice_status
