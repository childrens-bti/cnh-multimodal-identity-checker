#!/usr/bin/env bash
# Build the missing .crai indexes for downloaded CRAMs.
#
# fetch_crams.sh takes the .crai from S3 where there is one, but most samples
# have none. Step 01 runs one `bcftools mpileup -R <bed>` pass and seeks to
# each panel site through the index, so this has to happen before the
# pipeline will run -- and without it mpileup reads the whole CRAM.
#
# Indexing reads the CRAM once and writes a few MB; it needs no reference.
# Run it inside the project container, which has samtools.
#
# Usage:
#   index_crams.sh [--dir DIR] [--jobs N] [--force]
set -euo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DIR="${REPO}/data/cram"
JOBS=8
FORCE=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --dir)   DIR="$2"; shift 2 ;;
    --jobs)  JOBS="$2"; shift 2 ;;
    --force) FORCE=1; shift ;;
    -h|--help) sed -n '2,13p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

command -v samtools >/dev/null || {
  echo "samtools not found -- run this from inside the project container" >&2
  exit 1; }

shopt -s nullglob
crams=( "$DIR"/*.cram )
[[ ${#crams[@]} -gt 0 ]] || { echo "no CRAMs in ${DIR}" >&2; exit 1; }

built=0
for cram in "${crams[@]}"; do
  if [[ -s "${cram}.crai" && $FORCE -eq 0 ]]; then
    echo "skip  $(basename "$cram") (indexed)"
    continue
  fi
  echo "index $(basename "$cram")"
  samtools index -@ "$JOBS" "$cram"
  built=$(( built + 1 ))
done

echo
echo "indexed ${built} of ${#crams[@]}"
for cram in "${crams[@]}"; do
  printf '  %-50s %s\n' "$(basename "$cram")" \
    "$([[ -s "${cram}.crai" ]] && echo "ok" || echo "STILL MISSING")"
done
