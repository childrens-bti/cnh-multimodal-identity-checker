#!/usr/bin/env bash
# Compress the downloaded VCFs in inputs/vcfs/.
#
# DEFAULT is bgzip (BGZF), not plain gzip. BGZF *is* a valid gzip stream --
# gzip/zcat/zless read it normally -- but the reverse is not true: a plain
# gzip'd VCF CANNOT be tabix-indexed, and somalier needs an index (it does a
# random-access query per site). So bgzip costs nothing extra and keeps the
# somalier path open. Use --gzip only if you want space and nothing else.
#
# Usage:
#   scripts/compress_vcfs.sh              # bgzip
#   scripts/compress_vcfs.sh --index      # bgzip + tabix .tbi
#   scripts/compress_vcfs.sh --gzip       # plain gzip (NOT indexable)
#   scripts/compress_vcfs.sh --replace    # delete the .vcf after verifying
set -euo pipefail

DEST=inputs/vcfs
MODE=bgzip
DO_INDEX=0
REPLACE=0
JOBS=4

while [[ $# -gt 0 ]]; do
  case "$1" in
    --gzip)    MODE=gzip; shift ;;
    --index)   DO_INDEX=1; shift ;;
    --replace) REPLACE=1; shift ;;
    --jobs)    JOBS="$2"; shift 2 ;;
    -h|--help) sed -n '2,16p' "$0"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

shopt -s nullglob
files=( "$DEST"/*.bcf.called.vcf )
if [[ ${#files[@]} -eq 0 ]]; then
  echo "No uncompressed VCFs in ${DEST}/ -- run scripts/download_vcfs.sh first." >&2
  exit 1
fi

if [[ $MODE == bgzip ]]; then
  if ! command -v bgzip >/dev/null; then
    echo "bgzip not found. Install it with:" >&2
    echo "    sudo apt-get install -y tabix" >&2
    echo "(that package provides both bgzip and tabix)" >&2
    echo "Or re-run with --gzip for plain gzip (cannot be tabix-indexed)." >&2
    exit 1
  fi
  if [[ $DO_INDEX -eq 1 ]] && ! command -v tabix >/dev/null; then
    echo "tabix not found: sudo apt-get install -y tabix" >&2; exit 1
  fi
fi

echo "==> compressing ${#files[@]} VCFs with ${MODE}"
for f in "${files[@]}"; do
  gz="${f}.gz"
  base="$(basename "$f")"

  if [[ -s "$gz" ]]; then echo "    skip (exists): ${base}.gz"; continue; fi

  if [[ $MODE == bgzip ]]; then
    bgzip -@ "$JOBS" -c "$f" > "$gz"
  else
    # pigz is present and gzip-compatible; fall back to gzip.
    if command -v pigz >/dev/null; then pigz -p "$JOBS" -c "$f" > "$gz"
    else gzip -c "$f" > "$gz"; fi
  fi

  # integrity check before we consider touching the original
  if ! gzip -t "$gz" 2>/dev/null; then
    echo "    FAILED integrity check: ${base}.gz" >&2; rm -f "$gz"; exit 1
  fi

  if [[ $DO_INDEX -eq 1 && $MODE == bgzip ]]; then
    if ! tabix -f -p vcf "$gz" 2>/dev/null; then
      echo "    not position-sorted, needs 'bcftools sort': ${base}" >&2
      echo "    (install: sudo apt-get install -y bcftools)" >&2
      exit 1
    fi
  fi

  [[ $REPLACE -eq 1 ]] && rm -f "$f"
  echo "    ok: ${base}.gz"
done

echo
echo "==> done ($(ls -1 "$DEST"/*.vcf.gz 2>/dev/null | wc -l) compressed)"
[[ $REPLACE -eq 0 ]] && echo "    originals kept; pass --replace to remove them"
du -sh "$DEST"
