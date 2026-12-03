#!/usr/bin/env bash
# Methylation array vs sequencing sample identity check, end to end.
#
#   01  CRAM            -> sequencing VCF at the SNP panel      (bcftools)
#   02  rs-probe betas  -> array VCF on GRCh38, oriented by the probe
#                          chemistry in PROBE_CHEMISTRY                (R)
#   03  the two VCFs    -> concordance and best match           (R)
#
# EVERY path the pipeline touches is declared in the block below and passed
# to the steps explicitly. The steps themselves have no built-in locations,
# so this file is the only one to edit when inputs move.
#
# Run it from the repo root inside the project container, which has bcftools,
# samtools and R. This script does not wrap itself in docker.
#
# Step 01 is slow, so a CRAM whose VCF is already in --vcf-dir is skipped
# unless --with-call is given. Add a CRAM to data/cram (see
# scripts/data/fetch_crams.sh) and it is picked up on the next run.
#
# Beta extraction is NOT done here. It comes from the methylation
# preprocessing tool (01-preprocess-illumina-arrays.R), which writes the
# identity-SNP panel as a parquet pair per array type:
#   <prefix>-<array>-methyl-snps.parquet          minfi::getSnpBeta()
#   <prefix>-<array>-methyl-snp-p-values.parquet  detection p-values
#
# WHY NOT NGSCheckMate / somalier
# -------------------------------
# Both match on their own fixed panels. NGSCheckMate's 20,920-SNP GRCh38
# panel shares exactly ONE site (rs3818562) with the 65 'rs' identity probes
# the arrays carry, and somalier has the same shape of problem. The fix is
# upstream, in what gets called: the panel BED below is the NGSCheckMate panel
# with the 64 missing array sites appended, so the sequencing VCFs now carry
# the array's sites and the two can be compared directly. The comparison
# itself runs here rather than through either tool, because 65 sites is far
# below what their thresholds were calibrated on.
#
#   scripts/00-run-identity-check.sh [--cram FILE] [--cram-dir DIR]
#       [--snp-dir DIR] [--prefix P] [--vcf-dir DIR] [--out-dir DIR]
#       [--probe-chemistry TSV]
#       [--with-call] [--assume-homref] [--array-vs-array] [--jobs N]
#       [--min-depth N] [--allow-empty-seq-samples]
#       [--allow-empty-array-samples]
#
# Step 03 exits non-zero if any sample, sequencing or array, produced no
# usable genotype at the panel sites. That is a failure, not a result: such a
# sample has not been identity-checked, and no MISMATCH elsewhere in the table
# rules it out as the true partner. Investigate the VCF or the probe betas, or
# pass --allow-empty-seq-samples / --allow-empty-array-samples once you know
# why it is empty.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

# ===================== paths: the one place to edit ======================
# Sequencing side. Every CRAM in CRAM_DIR is called; --cram restricts to one.
CRAM_DIR=data/cram
CRAM=""
REF=data/Homo_sapiens_assembly38.fasta
CHR_LIST=data/chr_list.txt
PANEL_BED=data/SNP_hg38_liftover_wChr_plus_methyl.bed
VCF_DIR=data/vcfs

# Methylation side
SNP_DIR=data/methylation-snps
PREFIX=test
# What each rs probe's beta counts, derived once per platform by
# scripts/lib/make_probe_chemistry.R. 02 orients on this. It is a property of
# the array chemistry, not of any cohort, so it is NOT rebuilt per run --
# only when the platform, manifest, build or beta definition changes.
# Defaults to OUT_DIR below; --probe-chemistry overrides it.
PROBE_CHEMISTRY=

# Supplies the seq_assay column (experimental_strategy) only -- the
# MATCH/MISMATCH call is made from the data. Set to "" to run without it.
SEQ_MANIFEST=data/vcf_sample_map.tsv

# Outputs
OUT_DIR=outputs
JOBS=8
ARRAY_VS_ARRAY=FALSE
ASSUME_HOMREF=FALSE
MIN_DEPTH=6
ALLOW_EMPTY_SEQ=FALSE
ALLOW_EMPTY_ARR=FALSE
WITH_CALL=0
# =========================================================================

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cram)             CRAM="$2";    shift 2 ;;
    --cram-dir)         CRAM_DIR="$2"; shift 2 ;;
    --snp-dir)          SNP_DIR="$2"; shift 2 ;;
    --prefix)           PREFIX="$2";  shift 2 ;;
    --vcf-dir)          VCF_DIR="$2"; shift 2 ;;
    --out-dir)          OUT_DIR="$2"; shift 2 ;;
    --panel-bed)        PANEL_BED="$2"; shift 2 ;;
    --probe-chemistry)  PROBE_CHEMISTRY="$2"; shift 2 ;;
    --ref)              REF="$2";     shift 2 ;;
    --chr-list)         CHR_LIST="$2"; shift 2 ;;
    --jobs)             JOBS="$2";    shift 2 ;;
    --with-call)        WITH_CALL=1;  shift ;;
    --assume-homref)    ASSUME_HOMREF=TRUE;  shift ;;
    --no-assume-homref) ASSUME_HOMREF=FALSE; shift ;;
    --min-depth)        MIN_DEPTH="$2"; shift 2 ;;
    --allow-empty-seq-samples) ALLOW_EMPTY_SEQ=TRUE; shift ;;
    --allow-empty-array-samples) ALLOW_EMPTY_ARR=TRUE; shift ;;
    --array-vs-array)   ARRAY_VS_ARRAY=TRUE; shift ;;
    -h|--help)          sed -n '2,45p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

# Derived output paths, so each step is told exactly where to write.
PROBE_CHEMISTRY="${PROBE_CHEMISTRY:-${OUT_DIR}/array_rs_probe_chemistry.tsv}"
SITES_BED="${OUT_DIR}/array_rs_sites.bed"
TIDY_TSV="${OUT_DIR}/array_genotypes_hg38.tsv"
ALL_MATCHES_TSV="${OUT_DIR}/identity_all_matches.tsv"
OPP_HOM_TSV="${OUT_DIR}/identity_opposite_hom_sites.tsv"
ARRAY_PAIRS_TSV="${OUT_DIR}/identity_array_pairs.tsv"

for t in bcftools samtools Rscript; do
  command -v "$t" >/dev/null || {
    echo "$t not found -- run this from inside the project container" >&2
    exit 1; }
done
[[ -d "$SNP_DIR" ]] || { echo "no such --snp-dir: $SNP_DIR" >&2; exit 2; }
[[ -s "$PROBE_CHEMISTRY" ]] || {
  echo "no such --probe-chemistry: $PROBE_CHEMISTRY" >&2
  echo "Generate it once with:" >&2
  echo "  Rscript scripts/lib/make_probe_chemistry.R --sites $PANEL_BED \\" >&2
  echo "      --ref $REF --out $PROBE_CHEMISTRY" >&2
  exit 2; }
mkdir -p "$OUT_DIR" "$VCF_DIR"

shopt -s nullglob
if [[ -n "$CRAM" ]]; then
  crams=( "$CRAM" )
else
  crams=( "$CRAM_DIR"/*.cram )
fi

echo "### 1/3  sequencing VCFs from ${#crams[@]} CRAM(s)"
called=0
for cram in "${crams[@]}"; do
  sample="$(basename "$cram" .cram)"
  seq_vcf="${VCF_DIR}/${sample}.bcf.called.vcf"
  # A VCF already here may predate the combined panel, so --with-call forces
  # a recall rather than leaving a stale one in place.
  if [[ -s "$seq_vcf" && $WITH_CALL -eq 0 ]]; then
    echo "    skip ${sample} ($(basename "$seq_vcf") exists; --with-call to recall)"
    continue
  fi
  echo "    calling ${sample}"
  bash scripts/01-call-seq-vcf.sh \
    --cram "$cram" \
    --bed "$PANEL_BED" \
    --ref "$REF" \
    --chr-list "$CHR_LIST" \
    --out "$seq_vcf" \
    --parts-dir "${OUT_DIR}/pileup-parts/${sample}" \
    --jobs "$JOBS"
  called=$(( called + 1 ))
done
echo "    called ${called} of ${#crams[@]}"

echo "### 2/3  methylation rs probes -> GRCh38 array VCF"
Rscript scripts/02-methyl-snps-to-vcf.R \
  --snp_dir "$SNP_DIR" \
  --prefix "$PREFIX" \
  --sites "$PANEL_BED" \
  --probe_chemistry "$PROBE_CHEMISTRY" \
  --seq_vcf_dir "$VCF_DIR" \
  --vcf_out_dir "$OUT_DIR" \
  --sites_out "$SITES_BED" \
  --tidy_out "$TIDY_TSV"

echo "### 3/3  compare the VCFs"
Rscript scripts/03-compare-vcfs.R \
  --array_vcf_dir "$OUT_DIR" \
  --seq_vcf_dir "$VCF_DIR" \
  --sites "$SITES_BED" \
  --all_matches_out "$ALL_MATCHES_TSV" \
  --opposite_hom_out "$OPP_HOM_TSV" \
  --assume_homref "$ASSUME_HOMREF" \
  --min_depth "$MIN_DEPTH" \
  --allow_empty_seq_samples "$ALLOW_EMPTY_SEQ" \
  --allow_empty_array_samples "$ALLOW_EMPTY_ARR" \
  --array_vs_array "$ARRAY_VS_ARRAY" \
  --array_pairs_out "$ARRAY_PAIRS_TSV" \
  --seq_manifest "$SEQ_MANIFEST"
