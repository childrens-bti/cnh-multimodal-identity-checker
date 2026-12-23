#!/usr/bin/env bash
set -euo pipefail
prefix="$1"
shift
if [[ "$prefix" == *[!a-zA-Z0-9._-]* ]]; then
  echo 'output_basename may contain only letters, digits, dot, underscore and hyphen' >&2
  exit 1
fi
if [ -n "$prefix" ]; then prefix="${prefix}_"; fi
for source in "$@"; do
  # CWL runners may supply Directory paths with trailing slashes.
  while [[ "$source" == */ && "$source" != / ]]; do
    source="${source%/}"
  done
  target="${prefix}${source##*/}"
  # Sequencing readers recover BA_/BS_ IDs from the start of the VCF basename.
  # Keep exported sequencing VCF names reusable via existing_seq_vcfs.
  case "$source" in *.vcf|*.vcf.gz) target="${source##*/}" ;; esac
  if [ -e "$target" ]; then
    echo "Duplicate output basename: $target" >&2
    exit 1
  fi
  if [ -d "$source" ]; then
    while IFS= read -r -d '' directory; do
      mkdir -p -- "$target${directory#"$source"}"
    done < <(find -L "$source" -type d -print0)
    while IFS= read -r -d '' file; do
      relative="${file#"$source"/}"
      destination="$target/${prefix}${relative}"
      if [[ "$relative" == */* ]]; then
        destination="$target/${relative%/*}/${prefix}${relative##*/}"
      fi
      cp -L -- "$file" "$destination"
    done < <(find -L "$source" -type f -print0)
  else
    cp -L -- "$source" "$target"
  fi
done
