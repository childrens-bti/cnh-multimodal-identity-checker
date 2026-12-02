#!/usr/bin/env bash
# Methylation array (IDAT) vs sequencing (VCF) sample identity check.
#
# Beta extraction is NOT done here. It comes from the methylation
# preprocessing tool (01-preprocess-illumina-arrays.R), which already writes
# the identity-SNP panel:
#   <base>-<dataset>-methyl-snps.parquet          minfi::getSnpBeta()
#   <base>-<dataset>-methyl-snp-p-values.parquet  detection p-values
# Point --betas at the first of those.
#
# WHY NOT NGSCheckMate / somalier
# -------------------------------
# Not a file-format problem, so an intermediate VCF does not fix it.
# NGSCheckMate matches samples on a fixed 20,920-SNP panel
# ($NCM_SNP_DIR/SNP_GRCh38_hg38_wChr.bed). EPIC arrays carry 59 'rs' identity
# probes. The intersection is ZERO -- verified by rsID against the panel
# shipped in this image. Rendering the array calls as a VCF still leaves zero
# shared sites. somalier has the same shape of problem (its own fixed panel).
# The comparison therefore runs on the 59 array probes directly, via
# omicsPrint, which exists for this cross-omics case and is in the image.
#
#   scripts/00-run-identity-check.sh --betas path/to/*-methyl-snps.parquet \
#                                    [--no-assume-homref]
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
D=scripts/docker-run.sh
mkdir -p outputs

BETAS=""; PASS=()
while [[ $# -gt 0 ]]; do
  case "$1" in
    --betas) BETAS="$2"; shift 2 ;;
    *) PASS+=("$1"); shift ;;
  esac
done
[[ -n "$BETAS" ]] || { echo "usage: $0 --betas <*-methyl-snps.parquet>" >&2; exit 2; }

echo "### 1/4  array genotype calls (+ genotype VCF)"
$D Rscript scripts/03-call-snp-genotypes.R --betas "$BETAS"

echo "### 2/4  rs probe -> GRCh38 coordinates"
$D python3 -I scripts/02-rs-positions-hg38.py outputs/rs_probe_ids.txt

echo "### 3/4  re-emit genotype VCF now that coordinates exist"
$D Rscript scripts/03-call-snp-genotypes.R --betas "$BETAS"

echo "### 4/4  sequencing genotypes + concordance"
$D bash scripts/04-extract-vcf-genotypes.sh
$D Rscript scripts/05-compare-identity.R "${PASS[@]:-}"
