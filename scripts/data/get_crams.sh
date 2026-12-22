#!/usr/bin/env bash
# Put every bioassay's CRAM where the pipeline can read it, the cheap way
# where that is possible.
#
# For each bioassay this resolves the newest CRAM in S3 and then takes one of
# two routes, decided by whether S3 has a .crai beside it:
#
#   .crai in S3   SLICE IN PLACE. Only the reads over the panel sites come
#                 down -- a few hundred KB against 40-58 GB. Nothing is
#                 downloaded whole and nothing is left on the disk but the
#                 slice and its index.
#   no .crai      DOWNLOAD WHOLE, then index locally. Slicing seeks through
#                 the index, so without one in S3 there is no way to read
#                 just the panel sites: the object has to come down and be
#                 indexed here.
#
# A slice is an ordinary CRAM to the rest of the pipeline, so both routes
# land in the same --dest and 00-run-identity-check.sh reads it with a single
# --cram-dir.
#
# WHY THE NEWEST OBJECT. A bioassay can have several CRAMs, sometimes spread
# across prefixes -- an earlier alignment in one and a re-alignment in
# another. The newest wins, by the _YYYYMMDD stamp in the object name rather
# than S3's LastModified, which a copy or a restore resets. A superseded
# alignment can carry an @RG SM tag naming a DIFFERENT donor, and bcftools
# mpileup copies SM into the VCF: BA_P5G8YSWE's 2025-05-03 alignment is
# tagged BA_3QEZG9N8 (RR199 normal). The rule lives in lib/s3-crams.sh.
#
# The newest object is taken whether or not it has an index. An older,
# indexed CRAM is never preferred to a newer, unindexed one -- that would
# trade a 10 MB download for exactly the stale-alignment bug above.
#
# `samtools view -L` ALONE STREAMS THE WHOLE FILE and filters as it goes --
# 10m23s and 46 GB of egress for one sample here. `-M` takes the multi-region
# iterator, which seeks via the .crai: same 5,354 reads out, 25s. Do not drop
# the -M.
#
# samtools lives in the project image, not on the host, so the slicing and
# the indexing run in a container; the host side does the S3 calls, because
# htslib cannot read the SSO credential cache. A sliced CRAM is handed in as
# a presigned URL with its index separately via -X, since a presigned URL's
# query string means samtools cannot find <url>.crai by itself.
#
# By default every bioassay found under the prefixes is taken. --bioassay and
# --manifest narrow that; neither is required. The test set used in the
# README is eight bioassays, passed with repeated --bioassay flags.
#
# Usage:
#   get_crams.sh [--bioassay BA_XXXX]... [--manifest FILE] [--prefix S3URI]...
#                [--bed FILE] [--dest DIR] [--jobs N] [--slices-only]
#                [--dry-run]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
source "${REPO}/scripts/data/lib/s3-crams.sh"

# The prefix list lives in lib/s3-crams.sh with the selection rule, so a
# prefix added here is searched by anything else that resolves a CRAM.
# --prefix replaces it.
PREFIXES=()
PROFILE="${AWS_PROFILE_OVERRIDE:-cnh-sso}"
IMAGE="pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0"
REF_NAME="Homo_sapiens_assembly38.fasta"

BED="${REPO}/panel/array_rs_sites.bed"
# The same directory 00-run-identity-check.sh defaults --cram-dir to, so
# what this writes is what the next step reads with no arguments at all.
DEST="${REPO}/data/cram"
MANIFEST=""
SAMPLES=()
JOBS=6
DRY_RUN=0
SLICES_ONLY=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bioassay)   SAMPLES+=("$2"); shift 2 ;;
    --manifest)   MANIFEST="$2"; shift 2 ;;
    --prefix)     PREFIXES+=("$2"); shift 2 ;;
    --bed)        BED="$2"; shift 2 ;;
    --dest)       DEST="$2"; shift 2 ;;
    --jobs)       JOBS="$2"; shift 2 ;;
    --slices-only) SLICES_ONLY=1; shift ;;
    --dry-run)    DRY_RUN=1; shift ;;
    -h|--help)    sed -n '2,51p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

[[ ${#PREFIXES[@]} -gt 0 ]] || PREFIXES=("${S3_CRAM_PREFIXES[@]}")
[[ -n "$DEST" ]] || { echo "--dest cannot be empty" >&2; exit 2; }
for f in "$BED" "${REPO}/data/${REF_NAME}"; do
  [[ -s "$f" ]] || { echo "missing or empty: $f" >&2; exit 1; }
done
[[ -z "$MANIFEST" || -s "$MANIFEST" ]] || {
  echo "missing or empty: $MANIFEST" >&2; exit 1; }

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
command -v docker >/dev/null || { echo "docker not found" >&2; exit 1; }
aws sts get-caller-identity --profile "$PROFILE" >/dev/null 2>&1 || {
  echo "SSO session not valid. Run: aws sso login --profile ${PROFILE}" >&2
  exit 1; }

# ---- which bioassays ----------------------------------------------------
# --bioassay and --manifest both narrow the set and may be combined; with
# neither, every bioassay under the prefixes is taken. Bioassay_ID is read by
# column name, so a reordered manifest cannot select the wrong column.
filter="-"
if [[ ${#SAMPLES[@]} -gt 0 || -n "$MANIFEST" ]]; then
  filter="$(mktemp)"
  if [[ ${#SAMPLES[@]} -gt 0 ]]; then printf '%s\n' "${SAMPLES[@]}" >> "$filter"; fi
  if [[ -n "$MANIFEST" ]]; then
    ba_col="$(head -1 "$MANIFEST" | tr '\t' '\n' | grep -nx "Bioassay_ID" | cut -d: -f1)"
    [[ -n "$ba_col" ]] || { echo "no Bioassay_ID column in $MANIFEST" >&2; exit 1; }
    awk -F'\t' -v c="$ba_col" 'NR>1 && $c != "" {print $c}' "$MANIFEST" >> "$filter"
  fi
  sort -u -o "$filter" "$filter"
  echo "==> $(grep -c . "$filter") bioassay(s) requested"
else
  echo "==> every bioassay found under ${#PREFIXES[@]} prefix(es)"
fi
trap '[[ "$filter" == "-" ]] || rm -f "$filter"' EXIT
echo "    sites: $(grep -c . "$BED") from $(basename "$BED")"
echo "    dest:  ${DEST}"

# ---- resolve ------------------------------------------------------------
# require_index 0: the newest CRAM wins whether or not it has an index. The
# index decides the ROUTE below, never which object is the right one.
plan="$(s3_cram_plan "$PROFILE" 0 "$filter" "${PREFIXES[@]}")"
plan="${plan}"$'\n'

missing=()
if [[ "$filter" != "-" ]]; then
  while read -r ba; do
    [[ -n "$ba" ]] || continue
    grep -q "^${ba}	" <<<"$plan" || missing+=("$ba")
  done < "$filter"
fi

download_bytes=0
n_slice=0
n_whole=0
printf '\n%-14s %-52s %10s  %s\n' BIOASSAY CRAM SIZE ROUTE
while IFS=$'\t' read -r ba cram size crai crai_size src; do
  [[ -n "$ba" ]] || continue
  out="${DEST}/${cram}"
  gb="$(awk -v s="$size" 'BEGIN{printf "%.1f", s/1024/1024/1024}')"
  if [[ "$crai" != "-" ]]; then
    n_slice=$((n_slice + 1))
    route="slice in place"
  else
    n_whole=$((n_whole + 1))
    route="DOWNLOAD WHOLE + index (no .crai in S3)"
    [[ -s "$out" && "$(stat -c %s "$out" 2>/dev/null)" == "$size" ]] ||
      download_bytes=$((download_bytes + size))
  fi
  [[ -s "$out" && -s "${out}.crai" ]] && route="${route}  (present, skipped)"
  printf '%-14s %-52s %7s GB  %s\n' "$ba" "$cram" "$gb" "$route"
done <<<"$plan"

echo
echo "    ${n_slice} to slice in place, ${n_whole} to download whole"
printf '    whole downloads still to make: %.1f GB\n' \
  "$(awk -v s="$download_bytes" 'BEGIN{print s/1024/1024/1024}')"

if [[ ${#missing[@]} -gt 0 ]]; then
  echo
  echo "NO CRAM IN S3 for: ${missing[*]}"
  echo "  (no .cram under any prefix searched; their called VCFs may be there,"
  echo "   but there is no alignment file to read, so these are skipped)"
fi

# Only the whole downloads need room; a slice is a few hundred KB.
if (( download_bytes > 0 )); then
  mkdir -p "$(dirname "$DEST")"
  avail="$(df -P --block-size=1 "$(dirname "$DEST")" | awk 'NR==2{print $4}')"
  if (( avail < download_bytes )); then
    echo "not enough free space for the whole downloads: need ${download_bytes}, have ${avail}" >&2
    echo "  --slices-only takes the cheap route for everything that has an index" >&2
    echo "  and skips the rest, which may be enough for what you need." >&2
    exit 1
  fi
fi

if [[ $DRY_RUN -eq 1 ]]; then
  echo
  echo "dry run: would write to ${DEST}/"
  exit 0
fi

mkdir -p "$DEST"

# ---- route 1: slice in place --------------------------------------------
slice_one () {
  local ba="$1" cram_name="$2" src="$3"
  local out="${DEST}/${cram_name}"
  local tmp; tmp="$(mktemp -d)"
  trap 'rm -rf "${tmp:?}"' RETURN

  if [[ -s "$out" && -s "${out}.crai" ]]; then
    echo "==> skip ${ba} (present)"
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
  # out.cram behind, and moving that into place would publish a CRAM with no
  # index that the rest of the pipeline reads as a whole sample. The index
  # goes first, so nothing ever sees a slice without one.
  [[ -s "${tmp}/out.cram" && -s "${tmp}/out.cram.crai" ]] || {
    echo "!! ${ba}: slicing produced no complete CRAM+index, nothing moved" >&2
    return 1; }
  mv "${tmp}/out.cram.crai" "${out}.crai"
  mv "${tmp}/out.cram" "$out"
  printf '    %s  %s\n' "$ba" "$(du -h "$out" | cut -f1)"
}
export -f slice_one
export DEST PROFILE IMAGE REF_NAME REPO BED

status=0
if (( n_slice > 0 )); then
  echo
  echo "### slicing ${n_slice} CRAM(s) in place"
  # set -euo pipefail inside the child: xargs starts a fresh shell, which does
  # NOT inherit it, so a failed aws or docker step would be stepped over and
  # slice_one would carry on to the mv. A sample that failed to slice would
  # then simply be absent, with the script exiting 0.
  #
  # xargs returns 123 if any child failed. That is caught rather than left to
  # set -e, so the failures can be named before the script exits non-zero.
  awk -F'\t' '$4 != "-" && NF >= 6' <<<"$plan" |
    xargs -P "$JOBS" -I{} bash -c '
      set -euo pipefail
      IFS=$'"'"'\t'"'"' read -r ba cram size crai crai_size src <<<"{}"
      slice_one "$ba" "$cram" "$src"' || status=$?
fi

# ---- route 2: download whole, then index --------------------------------
# Serial: these are tens of GB each and aws s3 cp is already multi-threaded,
# so running several at once buys nothing and makes the disk check a race.
if (( n_whole > 0 )) && [[ $SLICES_ONLY -eq 0 ]]; then
  echo
  echo "### downloading ${n_whole} CRAM(s) whole (no .crai in S3)"
  while IFS=$'\t' read -r ba cram size crai crai_size src; do
    [[ -n "$ba" && "$crai" == "-" ]] || continue
    out="${DEST}/${cram}"
    if [[ -s "$out" && "$(stat -c %s "$out")" == "$size" ]]; then
      echo "==> skip ${cram} (already complete)"
    else
      echo "==> downloading ${cram}"
      if ! aws s3 cp "${src}/${cram}" "$out" --profile "$PROFILE" --only-show-errors; then
        echo "!! ${ba}: download failed" >&2; status=1; continue
      fi
      local_size="$(stat -c %s "$out")"
      if [[ "$local_size" != "$size" ]]; then
        echo "!! ${ba}: size mismatch, local ${local_size} against S3 ${size}; removing" >&2
        rm -f "${out:?}"; status=1; continue
      fi
    fi
    # 01 seeks to the panel sites through the index, so an unindexed CRAM is
    # not usable -- and without this step the download would have bought
    # nothing. Written aside and moved in, so an interrupted index cannot be
    # mistaken for a complete one.
    if [[ -s "${out}.crai" ]]; then
      echo "    index present"
    else
      echo "    indexing ${cram}"
      if docker run --rm --platform linux/amd64 -v "${DEST}:/d" "$IMAGE" \
           bash -lc "set -euo pipefail; samtools index -@ 4 '/d/${cram}' '/d/${cram}.crai.tmp'"; then
        mv "${DEST}/${cram}.crai.tmp" "${out}.crai"
      else
        echo "!! ${ba}: indexing failed" >&2
        rm -f "${DEST:?}/${cram:?}.crai.tmp"; status=1
      fi
    fi
  done <<<"$plan"
elif (( n_whole > 0 )); then
  echo
  echo "### --slices-only: skipping ${n_whole} CRAM(s) that have no .crai in S3"
  echo "    They are NOT in ${DEST}, so they will be absent from the results."
fi

# ---- what is there now --------------------------------------------------
if [[ $status -ne 0 ]]; then
  echo
  echo "!! at least one CRAM FAILED (exit ${status}). The listing below says"
  echo "   which bioassays are in place; the rest are not. A missing CRAM is a"
  echo "   sample that never reaches the comparison, so rerun before reading"
  echo "   the results -- anything already complete is skipped."
fi

echo
echo "CRAMs in ${DEST}:"
du -sh "$DEST"
ls -1 "${DEST}"/*.cram 2>/dev/null | { while read -r f; do
  printf '  %-62s %8s %s\n' "$(basename "$f")" "$(du -h "$f" | cut -f1)" \
    "$([[ -s "${f}.crai" ]] && echo "indexed" || echo "NO INDEX")"
done; } || true

exit $status
