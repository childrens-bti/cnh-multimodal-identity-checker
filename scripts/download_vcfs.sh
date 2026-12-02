#!/usr/bin/env bash
# Download the RBT cohort bcf.called VCFs from S3. Nothing else.
# (Compression/indexing for somalier: see scripts/fetch_vcfs.sh)
set -euo pipefail

PROFILE=cnh-sso
URI_TSV=inputs/rbt_cohort_bcf_called_vcf_s3_uris.txt
DEST=inputs/vcfs

mkdir -p "$DEST"

# Column 5 is the s3_uri; row 1 is a header.
tail -n +2 "$URI_TSV" | cut -f5 | grep '^s3://' | sort -u | while read -r uri; do
  out="${DEST}/$(basename "$uri")"
  if [[ -s "$out" ]]; then
    echo "skip: $(basename "$uri")"
  else
    aws s3 cp "$uri" "$out" --profile "$PROFILE" --only-show-errors \
      && echo "  ok: $(basename "$uri")"
  fi
done

echo
echo "downloaded $(ls -1 "$DEST"/*.vcf 2>/dev/null | wc -l) VCFs to ${DEST}/"
du -sh "$DEST"
