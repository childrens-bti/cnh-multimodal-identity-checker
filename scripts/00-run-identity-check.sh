#!/usr/bin/env bash
# Methylation array vs sequencing sample identity check, end to end.
#
#   01  CRAM            -> sequencing VCF at the rs panel           (bcftools)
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
# A CRAM whose VCF is already in --vcf-dir is skipped unless --with-call is
# given. Add a CRAM to data/cram (see scripts/data/get_crams.sh) and it is
# picked up on the next run.
#
# Beta extraction is NOT done here. It comes from the OpenPedCan
# methylation-preprocessing module (01-preprocess-illumina-arrays.R), which
# writes the identity-SNP panel as a parquet pair per array type:
#   <prefix>-<array>-methyl-snps.parquet          minfi::getSnpBeta()
#   <prefix>-<array>-methyl-snp-p-values.parquet  detection p-values
# See "Running on your own samples" in the README.
#
# THE PANEL
# ---------
# 01 calls exactly the sites the arrays genotype -- the ~65 'rs' identity
# probes, in panel/array_rs_sites.bed -- because those are the only sites 03
# can compare. bcftools seeks to them through the .crai, so a CRAM is read at
# 65 positions rather than end to end.
#
# 8 of those 65 are on chrX. They are called like any other site, but 03
# leaves them out of the scores unless --include-sex-chrom is given: a male
# is homozygous at every one of them on both platforms, so two unrelated
# males agree there perfectly. They are reported instead as each sample's
# chrX het count, which is a sex check.
#
# WHY NOT NGSCheckMate / somalier
# -------------------------------
# Both can be given custom sites (NGSCheckMate via -bed, somalier via
# `extract --sites` / `find-sites`), so the panel is not the obstacle. Their
# match thresholds are: they are calibrated on ~20,000 sites and on read
# depths, and neither carries over to 65 array genotypes with no depth behind
# them. For the record, NGSCheckMate's 20,920-SNP GRCh38 panel shares exactly
# ONE site (rs3818562) with the array's rs probes, so neither tool would have
# anything to match on by default either. The comparison therefore runs here.
#
#   scripts/00-run-identity-check.sh [--cram FILE] [--cram-dir DIR]
#       [--snp-dir DIR] [--prefix P] [--vcf-dir DIR] [--out-dir DIR]
#       [--sites-bed BED] [--probe-chemistry TSV] [--ref FA]
#       [--seq-manifest TSV] [--with-call] [--array-vs-array] [--min-depth N]
#       [--concordance-at F] [--gzip-out] [--include-sex-chrom]
#       [--allow-empty-seq-samples] [--allow-empty-array-samples]
#
# --cram-dir and --prefix may each be repeated, which is how two cohorts are
# scored into one table.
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
# Sequencing side. Every CRAM in every CRAM_DIRS entry is called; --cram
# restricts to one. --cram-dir may be repeated, which is how a cohort of
# whole CRAMs and a cohort sliced to the panel sites are run together.
CRAM_DIRS=()
CRAM=""
REF=data/Homo_sapiens_assembly38.fasta
VCF_DIR=data/vcfs

# Methylation side. --prefix may be repeated: 02 runs once per prefix, all
# into the same --out-dir, and 03 then scores every array against every
# sequencing sample in one table. The array VCFs carry the prefix in their
# names, so two cohorts do not overwrite each other.
SNP_DIR=data/methylation-snps
PREFIXES=()

# ---- the panel: fixed reference inputs, NOT run outputs -----------------
# Both describe the arrays themselves, not any cohort, so they are committed,
# shared by every run, and deliberately independent of --out-dir: pointing
# --out-dir at a fresh directory must not make the run unable to start.
#
# SITES_BED      the ~65 rs identity sites on GRCh38. 01 calls these, 02
#                places the probes on them.
# PROBE_CHEMISTRY  what each rs probe's beta counts, per platform, derived
#                once by scripts/lib/make_probe_chemistry.R. 02 orients on
#                it. Rebuilt only when the platform, manifest, build or beta
#                definition changes -- never per run.
SITES_BED=panel/array_rs_sites.bed
PROBE_CHEMISTRY=panel/array_rs_probe_chemistry.tsv

# Supplies the seq_assay column (experimental_strategy) only -- the
# MATCH/MISMATCH call is made from the data. Set to "" to run without it.
SEQ_MANIFEST=data/combined_seq_manifest.tsv

# Outputs
OUT_DIR=outputs
ARRAY_VS_ARRAY=FALSE
MIN_DEPTH=6
CONCORDANCE_AT=0.8
ALLOW_EMPTY_SEQ=FALSE
ALLOW_EMPTY_ARR=FALSE
# Off by default, so an ordinary run and the committed outputs stay plain TSV.
# A cohort of thousands on each side is millions of pairs and about a
# gigabyte of table; that is when to turn it on.
GZIP_OUT=FALSE
# The chrX/chrY sites are called either way; this only decides whether 03
# scores them. Two male samples agree on het-vs-hom at every chrX site,
# related or not, so they are out of the scores unless asked for.
INCLUDE_SEX_CHROM=FALSE
WITH_CALL=0
# =========================================================================

while [[ $# -gt 0 ]]; do
  case "$1" in
    --cram)             CRAM="$2";    shift 2 ;;
    --cram-dir)         CRAM_DIRS+=("$2"); shift 2 ;;
    --snp-dir)          SNP_DIR="$2"; shift 2 ;;
    --prefix)           PREFIXES+=("$2"); shift 2 ;;
    --vcf-dir)          VCF_DIR="$2"; shift 2 ;;
    --out-dir)          OUT_DIR="$2"; shift 2 ;;
    --sites-bed)        SITES_BED="$2"; shift 2 ;;
    --probe-chemistry)  PROBE_CHEMISTRY="$2"; shift 2 ;;
    --seq-manifest)     SEQ_MANIFEST="$2"; shift 2 ;;
    --ref)              REF="$2";     shift 2 ;;
    --with-call)        WITH_CALL=1;  shift ;;
    --min-depth)        MIN_DEPTH="$2"; shift 2 ;;
    --concordance-at)   CONCORDANCE_AT="$2"; shift 2 ;;
    --allow-empty-seq-samples) ALLOW_EMPTY_SEQ=TRUE; shift ;;
    --allow-empty-array-samples) ALLOW_EMPTY_ARR=TRUE; shift ;;
    --gzip-out)         GZIP_OUT=TRUE; shift ;;
    --include-sex-chrom) INCLUDE_SEX_CHROM=TRUE; shift ;;
    --array-vs-array)   ARRAY_VS_ARRAY=TRUE; shift ;;
    -h|--help)          sed -n '2,65p' "${BASH_SOURCE[0]}"; exit 0 ;;
    *) echo "unknown arg: $1" >&2; exit 2 ;;
  esac
done

# Defaults, applied only where the flags supplied nothing.
[[ ${#CRAM_DIRS[@]} -gt 0 ]] || CRAM_DIRS=(data/cram)
[[ ${#PREFIXES[@]}  -gt 0 ]] || PREFIXES=(test)

# Derived output paths, so each step is told exactly where to write.
# 02 re-emits the sites it actually placed, which is what 03 scores on; it is
# a record of the run and so belongs in OUT_DIR, unlike SITES_BED above.
PLACED_BED="${OUT_DIR}/array_rs_sites.bed"
# Per-prefix tidy tables are written in the 02 loop below; PLACED_BED is the
# union of what each prefix placed, which is what 03 scores on.
ALL_MATCHES_TSV="${OUT_DIR}/identity_all_matches.tsv"
OPP_HOM_TSV="${OUT_DIR}/identity_opposite_hom_sites.tsv"
ARRAY_PAIRS_TSV="${OUT_DIR}/identity_array_pairs.tsv"

for t in bcftools samtools Rscript; do
  command -v "$t" >/dev/null || {
    echo "$t not found -- run this from inside the project container" >&2
    exit 1; }
done
[[ -d "$SNP_DIR" ]] || { echo "no such --snp-dir: $SNP_DIR" >&2; exit 2; }
[[ -s "$SITES_BED" ]] || { echo "no such --sites-bed: $SITES_BED" >&2; exit 2; }
[[ -s "$PROBE_CHEMISTRY" ]] || {
  echo "no such --probe-chemistry: $PROBE_CHEMISTRY" >&2
  echo "It is committed at panel/array_rs_probe_chemistry.tsv. To rebuild:" >&2
  echo "  Rscript scripts/lib/make_probe_chemistry.R --sites $SITES_BED \\" >&2
  echo "      --ref $REF --out $PROBE_CHEMISTRY" >&2
  exit 2; }
# The .fai is needed whatever route the run takes: step 2's placed sites are
# ordered by it, which happens even when every VCF was supplied and nothing
# is called. Checked here rather than left to awk, which fails after step 2
# with "cannot open file" and no indication of what to do about it.
[[ -s "${REF}.fai" ]] || {
  echo "no reference index: ${REF}.fai" >&2
  echo "The placed sites are ordered by it, so it is needed even when the" >&2
  echo "sequencing VCFs are supplied and no CRAM is called. Build it with:" >&2
  echo "  samtools faidx ${REF}" >&2
  echo "or point --ref at a reference that has one beside it." >&2
  exit 2; }
mkdir -p "$OUT_DIR" "$VCF_DIR"

shopt -s nullglob
if [[ -n "$CRAM" ]]; then
  crams=( "$CRAM" )
else
  crams=()
  for d in "${CRAM_DIRS[@]}"; do
    [[ -d "$d" ]] || { echo "no such --cram-dir: $d" >&2; exit 2; }
    crams+=( "$d"/*.cram )
  done
fi

# The reference itself is only read when a CRAM is called; a run from
# existing VCFs needs the index alone.
if [[ ${#crams[@]} -gt 0 && ! -s "$REF" ]]; then
  echo "no such --ref: $REF (needed to call ${#crams[@]} CRAM(s))" >&2
  exit 2
fi

echo "### 1/3  sequencing VCFs from ${#crams[@]} CRAM(s)"
called=0
for cram in "${crams[@]}"; do
  sample="$(basename "$cram" .cram)"
  seq_vcf="${VCF_DIR}/${sample}.bcf.called.vcf"
  # A VCF already here may predate the current panel, so --with-call forces a
  # recall rather than leaving a stale one in place.
  if [[ -s "$seq_vcf" && $WITH_CALL -eq 0 ]]; then
    echo "    skip ${sample} ($(basename "$seq_vcf") exists; --with-call to recall)"
    continue
  fi
  echo "    calling ${sample}"
  bash scripts/01-call-seq-vcf.sh \
    --cram "$cram" \
    --bed "$SITES_BED" \
    --ref "$REF" \
    --out "$seq_vcf"
  called=$(( called + 1 ))
done
echo "    called ${called} of ${#crams[@]}"

echo "### 2/3  methylation rs probes -> GRCh38 array VCF"
# One pass per prefix. Each writes <prefix>-<array>-methyl-snp-genotypes.hg38.vcf
# into OUT_DIR, so the passes accumulate rather than overwrite. PLACED_BED and
# the tidy table are per prefix for the same reason; 03 reads the placed BEDs back
# as a set.
placed=()
for pfx in "${PREFIXES[@]}"; do
  echo "    prefix ${pfx}"
  Rscript scripts/02-methyl-snps-to-vcf.R \
    --snp_dir "$SNP_DIR" \
    --prefix "$pfx" \
    --sites "$SITES_BED" \
    --probe_chemistry "$PROBE_CHEMISTRY" \
    --seq_vcf_dir "$VCF_DIR" \
    --vcf_out_dir "$OUT_DIR" \
    --sites_out "${OUT_DIR}/${pfx}-array_rs_sites.bed" \
    --tidy_out "${OUT_DIR}/${pfx}-array_genotypes_hg38.tsv"
  placed+=( "${OUT_DIR}/${pfx}-array_rs_sites.bed" )
done

# The union of the sites every prefix placed, deduplicated and in reference
# order. With one prefix this is just that prefix's file.
sort -u "${placed[@]}" | awk 'NR==FNR{o[$1]=FNR; next} {print o[$1]"\t"$0}' \
  "${REF}.fai" - | sort -k1,1n -k3,3n | cut -f2- > "$PLACED_BED"

echo "### 3/3  compare the VCFs"
Rscript scripts/03-compare-vcfs.R \
  --array_vcf_dir "$OUT_DIR" \
  --seq_vcf_dir "$VCF_DIR" \
  --sites "$PLACED_BED" \
  --all_matches_out "$ALL_MATCHES_TSV" \
  --opposite_hom_out "$OPP_HOM_TSV" \
  --min_depth "$MIN_DEPTH" \
  --concordance_at "$CONCORDANCE_AT" \
  --gzip_out "$GZIP_OUT" \
  --include_sex_chrom "$INCLUDE_SEX_CHROM" \
  --allow_empty_seq_samples "$ALLOW_EMPTY_SEQ" \
  --allow_empty_array_samples "$ALLOW_EMPTY_ARR" \
  --array_vs_array "$ARRAY_VS_ARRAY" \
  --array_pairs_out "$ARRAY_PAIRS_TSV" \
  --seq_manifest "$SEQ_MANIFEST"
