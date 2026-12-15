#!/usr/bin/env bash
# Does RNA-Seq cover the 65 array `rs` sites well enough to identity-check on?
#
# This is a scoping experiment, not part of the pipeline. It calls the same
# panel with the same command `01-call-seq-vcf.sh` uses for WGS, then counts
# how many sites survive each screen `03-compare-vcfs.R` applies. The question
# is only ever the last column: 03 needs --min_sites 30 usable autosomal
# sites, and RNA-Seq covers an rs probe only where it happens to fall in an
# expressed exon.
#
# See README.md in this directory for the answer and the numbers.
#
# Inputs: one CRAM per sample in --cram-dir, named <bioassay>.cram with a
# .crai beside it. Symlinks are fine, which is how the five samples in
# manifests/rna-test5-seq-manifest.tsv were run -- they stayed on the CAVATICA
# mount and were never copied:
#
#   while IFS=$'\t' read -r ba _ _ _ _ _ _ _ cram crai; do
#     [[ $ba == Bioassay_ID ]] && continue
#     ln -sf "$cram" "rna-crams/${ba}.cram"
#     ln -sf "$crai" "rna-crams/${ba}.cram.crai"
#   done < rna-scope/manifests/rna-test5-seq-manifest.tsv
#
# Run inside the container, from the repo root:
#   docker exec <CONTAINER_NAME> bash rna-scope/call-rna-crams.sh \
#     --cram-dir data/cram-rna5 --vcf-dir data/vcfs-rna5
#
# A sample whose VCF already exists is skipped; delete it to recall.
set -euo pipefail

BED=panel/array_rs_sites.bed
REF=data/Homo_sapiens_assembly38.fasta
CRAM_DIR=
VCF_DIR=
SUMMARY=rna-scope/results/rna5-panel-site-counts.tsv
MIN_DEPTH=6          # 03's --min_depth default
MIN_SITES=30         # 03's --min_sites default

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cram-dir) CRAM_DIR="$2"; shift 2 ;;
    --vcf-dir)  VCF_DIR="$2";  shift 2 ;;
    --summary)  SUMMARY="$2";  shift 2 ;;
    --bed)      BED="$2";      shift 2 ;;
    --ref)      REF="$2";      shift 2 ;;
    *) echo "unknown argument: $1" >&2; exit 2 ;;
  esac
done

[[ -n "$CRAM_DIR" && -n "$VCF_DIR" ]] || {
  echo "usage: $0 --cram-dir DIR --vcf-dir DIR [--summary TSV]" >&2; exit 2; }
[[ -s "$BED" ]] || { echo "missing panel BED: $BED" >&2; exit 1; }
[[ -s "$REF" ]] || { echo "missing reference: $REF" >&2; exit 1; }

mkdir -p "$VCF_DIR" "$(dirname "$SUMMARY")"

shopt -s nullglob
crams=( "$CRAM_DIR"/*.cram )
[[ ${#crams[@]} -gt 0 ]] || { echo "no CRAMs in $CRAM_DIR" >&2; exit 1; }

echo "### calling ${#crams[@]} CRAM(s) at $(grep -c . "$BED") panel sites"
for cram in "${crams[@]}"; do
  s="$(basename "$cram" .cram)"
  out="${VCF_DIR}/${s}.bcf.called.vcf"
  if [[ -s "$out" ]]; then
    echo "==> skip ${s} ($(basename "$out") exists)"
    continue
  fi
  bash scripts/01-call-seq-vcf.sh \
    --cram "$cram" --bed "$BED" --ref "$REF" --out "$out"
done

# ---- summary ------------------------------------------------------------
# records   lines mpileup/call emitted at all, hom-ref included
# called    GT is not ./. -- a genotype of some kind
# deep      of those, AD totals at least --min_depth
# autosomal of those, not chrX/chrY -- 03 leaves the sex chromosomes out.
#           This is the column to compare against --min_sites
# het       of the autosomal ones, GT is 0/1 -- the evidence het_agree runs on
#
# Counts only: no genotypes leave the VCFs.
{
  printf 'sample\trecords\tcalled\tdeep\tautosomal\thet\tusable\n'
  for v in "$VCF_DIR"/*.vcf; do
    [[ -s "$v" ]] || continue
    awk -F'\t' -v s="$(basename "$v" .bcf.called.vcf)" \
               -v md="$MIN_DEPTH" -v ms="$MIN_SITES" '
      /^#/ { next }
      {
        rec++
        nf = split($9, fmt, ":"); split($10, val, ":")
        gi = 0; ai = 0
        for (i = 1; i <= nf; i++) { if (fmt[i] == "GT") gi = i; if (fmt[i] == "AD") ai = i }
        if (gi == 0) next
        gt = val[gi]
        if (gt == "./." || gt == "." || gt == "") next
        called++
        dp = -1
        if (ai > 0 && val[ai] != "" && val[ai] != ".") {
          n = split(val[ai], ad, ","); dp = 0
          for (i = 1; i <= n; i++) if (ad[i] ~ /^[0-9]+$/) dp += ad[i]
        }
        if (dp >= 0 && dp < md) next        # no AD at all (-1) is kept, as 03 does
        deep++
        if ($1 == "chrX" || $1 == "chrY") next
        auto++
        if (gt == "0/1" || gt == "1/0") het++
      }
      END {
        printf "%s\t%d\t%d\t%d\t%d\t%d\t%s\n", s, rec, called, deep, auto, het,
               (auto >= ms ? "yes" : "no")
      }' "$v"
  done
} > "${SUMMARY}.tmp" && mv "${SUMMARY}.tmp" "$SUMMARY"

echo
column -t -s $'\t' "$SUMMARY"
echo
echo "VCFs in ${VCF_DIR}/ (not committed: germline genotypes)"
echo "summary written to ${SUMMARY}"
