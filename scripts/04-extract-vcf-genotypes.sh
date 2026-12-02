#!/usr/bin/env bash
# Genotypes at the array rs sites, from each cohort VCF.
# Out: outputs/vcf_snp_genotypes.tsv  (file, rsid, chrom, pos, GT, DP)
set -euo pipefail

VCF_DIR=${VCF_DIR:-inputs/vcfs}
BED=outputs/rs_sites_hg38.bed
OUT=outputs/vcf_snp_genotypes.tsv

command -v bcftools >/dev/null || { echo "bcftools not found (run via scripts/docker-run.sh)" >&2; exit 1; }
[[ -s "$BED" ]] || { echo "missing $BED -- run 02-rs-positions-hg38.py first" >&2; exit 1; }

shopt -s nullglob
vcfs=( "$VCF_DIR"/*.vcf.gz "$VCF_DIR"/*.vcf )
[[ ${#vcfs[@]} -gt 0 ]] || { echo "no VCFs in $VCF_DIR -- run scripts/download_vcfs.sh" >&2; exit 1; }

printf 'file\tsample\trsid\tchrom\tpos\tGT\tDP\n' > "$OUT"
for v in "${vcfs[@]}"; do
  base=$(basename "$v"); base=${base%.gz}; base=${base%.vcf}
  # -R needs an index; -T streams the whole file, which is fine at this size.
  if [[ "$v" == *.gz && -s "${v}.tbi" ]]; then sel=(-R "$BED"); else sel=(-T "$BED"); fi
  before=$(wc -l < "$OUT")
  bcftools query "${sel[@]}" -f '[%CHROM\t%POS\t%SAMPLE\t%GT\t%DP\n]' "$v" 2>/dev/null \
    | awk -v f="$base" -v OFS='\t' '{ print f, $3, ".", $1, $2, $4, $5 }' >> "$OUT" || true
  echo "    ${base}: $(( $(wc -l < "$OUT") - before )) sites"
done

# attach rsid by chrom:pos
awk -F'\t' -v OFS='\t' '
  NR==FNR { rs[$1":"$3]=$4; next }
  FNR==1  { print; next }
  { k=$4":"$5; $3=(k in rs ? rs[k] : "."); print }' "$BED" "$OUT" > "${OUT}.tmp"
mv "${OUT}.tmp" "$OUT"
echo "==> wrote $OUT ($(( $(wc -l < "$OUT") - 1 )) records)"
