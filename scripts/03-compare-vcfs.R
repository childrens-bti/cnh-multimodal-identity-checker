#!/usr/bin/env Rscript
# Concordance between the array VCFs from 02 and the sequencing VCFs from 01.
#
# Both sides are VCFs on GRCh38. The alleles are reconciled here rather than
# assumed: a sequencing record naming REF/ALT the other way round has its
# dosage inverted, and one naming different alleles altogether is dropped.
#
# The chrX and chrY sites are left out of every score by default
# (--include_sex_chrom keeps them). A male is homozygous at every chrX site on
# both platforms, so any two males agree there whether or not they are the
# same donor -- on this cohort that alone is what lifted the unrelated-pair
# ceiling from 0.717 to 0.746. They are still called and still reported, as
# each sample's chrX het count beside the scores, which is a sex check rather
# than an identity one.
#
# Four numbers per pair, because the panel is thin enough that one of them
# agreeing is not worth believing on its own:
#   n_sites           sites the pair both called
#   het_agree         het vs hom agreement over those sites. Invariant to the
#                     array's homozygote labelling, so it is the metric the
#                     verdict is made on and the one the best match is ranked
#                     by -- the two must be the same metric or the table can
#                     report one sample and judge another.
#   n_sites_oriented  of those sites, how many 02 could orient. Equal to
#                     n_sites in practice: 02 writes an unoriented site as
#                     ./., so no such site ever reaches this count.
#   n_identical       of the oriented sites, how many agree on the dosage
#                     exactly -- the count behind concordance
#   concordance       exact dosage agreement over the oriented sites only.
#                     Corroboration, not a decision metric: at a site whose
#                     orientation 02 could not settle, which homozygote is
#                     which is arbitrary, so exact agreement there is a coin
#                     toss. NA when a pair has no oriented site in common.
# The MATCH/MISMATCH call requires BOTH: het_agree at or above --match_at and
# concordance at or above --concordance_at. Ranking stays on het_agree alone,
# since it is the one invariant to the array's homozygote labelling. The call
# is decided by the data and does not need donor ids to be supplied.
#
# ONE table of array-vs-sequencing calls comes out, --all_matches_out: every
# array sample against every sequencing sample, grouped per array sample with
# the strongest hit first. `rank` says where a pair sits in its group, so
# rank == 1 is that sample's best hit and `margin` beside it is its lead over
# the runner-up. There is no separate summary file: a summary and a full
# table are the same calls at two levels of detail, and two files can
# disagree when only one is rerun.
#
#   Rscript scripts/03-compare-vcfs.R [options]   (inside the container)
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
})

SCRIPT_DIR <- dirname(sub("^--file=", "",
                          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(SCRIPT_DIR, "lib", "vcf-genotypes.R"))

# Paths are required rather than defaulted: every location for this pipeline
# lives in 00-run-identity-check.sh, so that there is one place to change it.
# The two manifests are the exception -- the run is still meaningful without
# them, it just cannot pass a verdict.
option_list <- list(
  make_option("--array_vcf_dir", type = "character", default = NULL,
              help = "Directory of *-methyl-snp-genotypes.hg38.vcf from 02"),
  make_option("--seq_vcf_dir", type = "character", default = NULL,
              help = "Directory of sequencing VCFs"),
  make_option("--sites", type = "character", default = NULL,
              help = "Array sites BED written by 02"),
  make_option("--all_matches_out", type = "character", default = NULL,
              help = "TSV of every array x sequencing pair, grouped per array
              sample with the strongest hit first and ranked within the
              group. The single array-vs-sequencing output"),
  # Both defaults sit in the gap between true and unrelated pairs, measured on
  # both sides of the comparison.
  #   array vs sequencing, which is what they actually gate: of the 2,816
  #     pairs in the committed run, the 46 matches score het_agree 0.887-1.000
  #     and the highest non-matching pair reaches 0.737.
  #   array vs array, which is where the site floor was set: the four
  #     EPICv1/EPICv2 pairs of the same donors in the test manifest (GEO
  #     GSM9038234-41) score 0.891-0.969 over 32-46 shared sites, so a floor
  #     above 32 would throw away a true pair, while the unrelated array pairs
  #     top out at 0.744.
  # Both sets are scored on the autosomes alone, the default; see
  # --include_sex_chrom, and the calibration section of the README, which
  # these figures track.
  make_option("--concordance_at", type = "double", default = 0.8,
              help = "concordance at or above this is required for a MATCH,
              alongside --match_at on het_agree. het_agree cannot see an
              exclusion (dosage 0 against dosage 2 reads as agreement); this
              can. Default 0.8"),
  make_option("--match_at", type = "double", default = 0.8,
              help = "het_agree at or above this is MATCH, below it MISMATCH.
              Default 0.8"),
  make_option("--min_sites", type = "integer", default = 30,
              help = "Pairs sharing fewer called sites than this are called
              insufficient_sites rather than MATCH or MISMATCH. Default 30"),
  make_option("--tentative_sites_below", type = "integer", default = 40,
              help = "A match resting on fewer than this many sites is
              TENTATIVE_MATCH, however high het_agree is. Default 40"),
  make_option("--tentative_het_below", type = "double", default = 0.85,
              help = "A match below this het_agree is TENTATIVE_MATCH even on
              a full set of sites. Default 0.85"),
  make_option("--array_vs_array", type = "logical", default = FALSE,
              help = "Also compare the methylation arrays against each other,
              to find duplicate or relabelled array samples. Default FALSE"),
  make_option("--opposite_hom_out", type = "character", default = NULL,
              help = "Per-site detail of the opposite-homozygote calls behind
              n_opposite_hom, for pairs called MATCH or TENTATIVE_MATCH.
              Defaults to identity_opposite_hom_sites.tsv beside
              --all_matches_out"),
  make_option("--array_pairs_out", type = "character", default = NULL,
              help = "TSV for the array-vs-array comparison; required with
              --array_vs_array"),
  make_option("--seq_manifest", type = "character", default = "",
              help = "Optional: supplies experimental_strategy as seq_assay,
              reported but not used to make the call"),
  make_option("--min_depth", type = "integer", default = 6,
              help = "Set aside a sequencing genotype whose FORMAT/AD totals
              fewer reads than this. Genotypes with no AD at all are kept and
              counted separately. 0 disables. Default 6"),
  make_option("--allow_empty_seq_samples", type = "logical", default = FALSE,
              help = "Exit 0 even when a sequencing sample yielded no usable
              genotype. The run still reports those samples as n_sites = 0;
              this only decides whether that is treated as a failure.
              Default FALSE"),
  make_option("--allow_empty_array_samples", type = "logical", default = FALSE,
              help = "The same, for an array sample whose genotypes were all
              masked. Default FALSE"),
  make_option("--include_sex_chrom", type = "logical", default = FALSE,
              help = "Score the chrX and chrY sites alongside the autosomes.
              Off by default: a male is homozygous at every chrX site on both
              platforms, so any two males agree there whether or not they are
              the same person, which inflates het_agree for male-male pairs.
              The sites are still called and still reported, as the
              chrx_het/chrx_sites columns. Default FALSE"),
  make_option("--gzip_out", type = "logical", default = FALSE,
              help = "Write the output tables gzipped, appending .gz to each
              path. A cohort of a few thousand samples on each side is
              millions of pairs, around a gigabyte of TSV; a small run does
              not need it, so it is off by default. Default FALSE")
)
opt <- parse_args(OptionParser(option_list = option_list))

required <- c("array_vcf_dir", "seq_vcf_dir", "sites", "all_matches_out")
if (isTRUE(opt$array_vs_array)) required <- c(required, "array_pairs_out")
missing <- required[vapply(required, function(k) is.null(opt[[k]]), logical(1))]
if (length(missing)) {
  stop("missing required option(s): --", paste(missing, collapse = ", --"))
}
if (is.null(opt$opposite_hom_out)) {
  opt$opposite_hom_out <- file.path(dirname(opt$all_matches_out),
                                    "identity_opposite_hom_sites.tsv")
}
for (d in unique(dirname(c(opt$all_matches_out, opt$array_pairs_out,
                           opt$opposite_hom_out)))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# One writer for all three tables, so --gzip_out cannot apply to some of them
# and not others. The .gz is appended to the path given rather than demanded
# in it, so the same command writes either form. na = "NA" is kept from the
# opposite-hom table: a cross-platform pair has no flip on the sequencing
# side, and a blank there would read as a value rather than as its absence.
write_tsv_out <- function(df, path) {
  if (isTRUE(opt$gzip_out)) {
    path <- paste0(sub("\\.gz$", "", path), ".gz")
    con <- gzfile(path, "w")
    on.exit(close(con))
    write.table(df, con, sep = "\t", quote = FALSE, row.names = FALSE,
                na = "NA")
  } else {
    write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE,
                na = "NA")
  }
  invisible(path)
}

# ---- 1. both sides -----------------------------------------------------
message("==> 1/3  reading array VCFs from ", opt$array_vcf_dir)
arr <- read_array_vcfs(opt$array_vcf_dir)

# 02 refuses to put one sample name on two array types, and this has to refuse
# the same thing: two array VCFs sharing a sample name write into one column
# below, where the second silently overwrites the first. --array_vcf_dir is an
# output directory, so a VCF from an earlier run can be sitting beside the
# current one.
clash <- arr %>% distinct(sample, array_type) %>% count(sample) %>% filter(n > 1L)
if (nrow(clash)) {
  stop("sample name(s) present in more than one array VCF in ", opt$array_vcf_dir,
       ": ", paste(clash$sample, collapse = ", "),
       "\n  Remove the stale VCF(s); otherwise one sample's genotypes are",
       " overwritten by the other's.")
}
# Every array sample the VCFs declare, taken BEFORE the dose filter below.
# An array sample whose genotypes are all masked -- failed detection p-values,
# betas in the undecided band at every site -- has no rows left after that
# filter, and taking the sample list from the filtered table would drop it
# from the comparison entirely. It would not appear as a bad match; it would
# not appear at all, and a sample missing from the table reads as "not
# submitted" rather than "never checked". The sequencing side has carried this
# guarantee since it was written; this is the same guarantee on the array
# side.
arr_declared <- arr %>% distinct(sample, array_type)
arr <- arr %>% filter(!is.na(dose))
if (!nrow(arr)) stop("no called array genotypes in ", opt$array_vcf_dir)

message("==> 2/3  reading sequencing VCFs from ", opt$seq_vcf_dir)
sites <- read_sites_bed(opt$sites)
seq_in <- read_seq_genotypes(opt$seq_vcf_dir, opt$sites)
seq <- label_seq_sites(seq_in$genotypes, sites)
seq_samples <- seq_in$samples
if (!nrow(seq)) stop("no VCF records at the array sites -- nothing to compare")

# The site universe is the panel the array measured, not the subset the
# sequencing VCFs happened to cover. Intersecting with the sequencing side
# made every number in the table depend on which other samples were in the
# directory: remove one VCF and a site could leave the universe, changing
# n_sites and concordance for pairs that had nothing to do with it.
shared <- sort(intersect(unique(arr$rsid), sites$rsid))
if (!length(shared)) stop("none of the array's called sites are in ", opt$sites)

# ---- 1b. the two sides must mean the same thing by 0 and 2 --------------
# 02 names the array's REF/ALT from the sequencing cohort by majority vote,
# which leaves a minority of records disagreeing with it -- and a dosage
# compared across a REF/ALT swap is inverted, not merely noisy. Nothing used
# to check this; the alleles were read and then ignored.
arr_alleles <- arr %>%
  filter(rsid %in% shared) %>%
  distinct(rsid, ref, alt)
dup_alleles <- unique(arr_alleles$rsid[duplicated(arr_alleles$rsid)])
if (length(dup_alleles)) {
  stop("array VCFs in ", opt$array_vcf_dir, " disagree on REF/ALT at ",
       length(dup_alleles), " site(s): ",
       paste(utils::head(dup_alleles, 5), collapse = ", "),
       "\n  They were not all written by the same run of 02. Remove the stale",
       " VCF(s) and rerun.")
}

# `bcftools call -c` writes ALT "." where it called no variant, and mpileup
# writes the <*> placeholder; neither is a second allele.
single_alt <- function(alt) {
  vapply(strsplit(ifelse(is.na(alt), ".", alt), ",", fixed = TRUE), function(x) {
    x <- x[!x %in% c(".", "<*>", "<NON_REF>", "")]
    if (!length(x)) NA_character_ else if (length(x) > 1L) "" else x
  }, character(1))
}

seq <- seq %>%
  filter(rsid %in% shared) %>%
  left_join(rename(arr_alleles, arr_ref = ref, arr_alt = alt), by = "rsid") %>%
  mutate(
    seq_alt = single_alt(alt),
    allele_state = case_when(
      is.na(seq_alt) & ref == arr_ref                        ~ "match",
      !is.na(seq_alt) & nzchar(seq_alt) &
        ref == arr_ref & seq_alt == arr_alt                  ~ "match",
      !is.na(seq_alt) & nzchar(seq_alt) &
        ref == arr_alt & seq_alt == arr_ref                  ~ "swapped",
      !is.na(seq_alt) & !nzchar(seq_alt)                     ~ "multiallelic",
      TRUE                                                   ~ "mismatch"),
    # A swap is recoverable -- the same two alleles, named the other way
    # round. Anything else is a different site, and its dosage is dropped.
    dose = ifelse(allele_state == "swapped", 2L - dose, dose),
    dose = ifelse(allele_state %in% c("match", "swapped"), dose, NA_integer_))
n_swapped <- sum(seq$allele_state == "swapped")
n_bad_alleles <- sum(seq$allele_state %in% c("multiallelic", "mismatch"))
if (n_swapped) {
  cat(sprintf("==> %d sequencing record(s) carried REF/ALT the other way round; dosages inverted to match the array\n",
              n_swapped))
}
if (n_bad_alleles) {
  cat(sprintf("==> %d sequencing record(s) dropped: multi-allelic, or alleles that are not the array's two (%d multi-allelic, %d disagreeing)\n",
              n_bad_alleles, sum(seq$allele_state == "multiallelic"),
              sum(seq$allele_state == "mismatch")))
}

# Depth was computed and never used. A genotype called off one or two reads is
# not evidence of identity either way, and on this panel a handful of them is
# enough to move a verdict.
if (opt$min_depth > 0L) {
  low <- !is.na(seq$dose) & !is.na(seq$depth) & seq$depth < opt$min_depth
  unknown <- !is.na(seq$dose) & is.na(seq$depth)
  seq$dose[low] <- NA_integer_
  cat(sprintf("==> %d genotype(s) below --min_depth %d set aside; %d had no AD to judge and were kept\n",
              sum(low), opt$min_depth, sum(unknown)))
}

# ---- 1c. matrices ------------------------------------------------------
arr_cols <- sort(unique(arr_declared$sample))
# Every sample every readable VCF declares, not only those with records: a
# sample with nothing at these sites gets a column of NA, which becomes an
# honest n_sites = 0 row rather than no row at all.
seq_cols <- sort(unique(seq_samples$key))
A <- matrix(NA_integer_, length(shared), length(arr_cols),
            dimnames = list(shared, arr_cols))
keep_a <- arr$rsid %in% shared
A[cbind(match(arr$rsid[keep_a], shared),
        match(arr$sample[keep_a], arr_cols))] <- arr$dose[keep_a]
# Which of the array's sites 02 could orient, per array sample. The mask
# restricts concordance and not het_agree, since an unoriented site's
# homozygote labels are arbitrary and exact dosage agreement there is a coin
# toss. In practice it never fires: 02 writes an unoriented site as ./., so
# the site carries no dosage and drops out of both scores before this point.
A_oriented <- matrix(FALSE, length(shared), length(arr_cols),
                     dimnames = list(shared, arr_cols))
A_oriented[cbind(match(arr$rsid[keep_a], shared),
                 match(arr$sample[keep_a], arr_cols))] <- arr$oriented[keep_a]
V <- matrix(NA_integer_, length(shared), length(seq_cols),
            dimnames = list(shared, seq_cols))
keep_v <- seq$rsid %in% shared
V[cbind(match(seq$rsid[keep_v], shared),
        match(seq$key[keep_v], seq_cols))] <- seq$dose[keep_v]

# ---- 1d. the sex chromosomes ------------------------------------------
# Counted here and then dropped from the scores, because a chrX site is not
# the same evidence as an autosomal one. A male carries one X, so he is
# homozygous at every chrX site on the array and on the sequencing side
# alike, and any two males therefore "agree" on het-vs-hom at all of them
# whether or not they are the same donor. On the committed cohort that is
# what put the unrelated-pair ceiling at 0.746: male-male pairs score 1.000
# across the chrX sites, and the same pairs drop to 0.717 on the autosomes
# alone. No call turns on it today, but it makes a score depend on the sex of
# the two samples, and it narrows the margin exactly where the panel is
# thinnest. Male chrX also carries half the depth, so it fails --min_depth
# more often, and a tumour that has lost an X reads male at these sites.
#
# What the sites are good for is the sex check itself, so the het count and
# the called-site count go into the output per sample rather than into the
# score: a sample with no chrX het is male (or has lost an X), and two
# samples disagreeing on that are worth a second look. Reported, not judged
# on -- X loss is common in tumours, which is exactly the population here.
sex_chrom <- c("chrX", "chrY")
chrx_rsid <- sites$rsid[sites$chrom == "chrX"]
chrx_count <- function(M) {
  i <- rownames(M) %in% chrx_rsid
  list(het = colSums(M[i, , drop = FALSE] == 1L, na.rm = TRUE),
       sites = colSums(!is.na(M[i, , drop = FALSE])))
}
arr_chrx <- chrx_count(A)
seq_chrx <- chrx_count(V)

sex_rsid <- sites$rsid[sites$chrom %in% sex_chrom]
if (!isTRUE(opt$include_sex_chrom)) {
  keep <- !(shared %in% sex_rsid)
  cat(sprintf("==> %d of %d sites are on %s and are left out of the scores (--include_sex_chrom to keep them); they are still reported as chrx_het / chrx_sites\n",
              sum(!keep), length(shared), paste(sex_chrom, collapse = "/")))
  shared <- shared[keep]
  A <- A[keep, , drop = FALSE]
  A_oriented <- A_oriented[keep, , drop = FALSE]
  V <- V[keep, , drop = FALSE]
  if (!length(shared)) {
    stop("every shared site is on ", paste(sex_chrom, collapse = "/"),
         " -- nothing left to score. Pass --include_sex_chrom TRUE to score ",
         "them anyway, knowing that two males agree at all of them.")
  }
} else {
  cat("==> scoring the chrX/chrY sites alongside the autosomes, as asked:\n")
  cat("    two male samples agree on het-vs-hom at every one of them, same\n")
  cat("    donor or not, so an unrelated male-male pair scores higher here.\n")
}

n_unoriented <- sum(!apply(A_oriented, 1, any))
if (n_unoriented) {
  cat(sprintf("==> %d of %d sites carry no oriented genotype from 02; 02 writes those ./., so they count toward neither score\n",
              n_unoriented, length(shared)))
}

# ---- 2. what each column is -------------------------------------------
# Both tables are keyed by bioassay id and assay, not by file name, so a row
# says what it is without needing the manifests open beside it.
# [A-Z0-9] rather than [^_]: a bioassay id is letters and digits, and the VCFs
# 01 writes are named BA_XXXXXXXX.bcf.called.vcf, so [^_] would swallow the
# .bcf.called suffix and no row would ever join to the manifest. B[AS]_ because
# Kids First names its samples by biospecimen id (BS_...); see vcf_bioassay().
#
# A multi-sample VCF is keyed file:sample, and there the SAMPLE name is the
# id: one file holds many bioassays, so its name cannot say which row is
# which. Taking the file name there reported every sample under the file's
# own name and the manifest join then failed for all of them. The file name
# is still the fallback, for a sample column that carries no id of its own.
seq_col_bioassay <- function(x) {
  id_of <- function(s) ifelse(grepl("^B[AS]_[A-Za-z0-9]", s),
                              sub("^(B[AS]_[A-Za-z0-9]+).*$", "\\1", s),
                              NA_character_)
  from_file <- id_of(sub(":.*$", "", x))
  from_sample <- ifelse(grepl(":", x, fixed = TRUE),
                        id_of(sub("^[^:]*:", "", x)), NA_character_)
  ifelse(!is.na(from_sample), from_sample,
         ifelse(!is.na(from_file), from_file, sub(":.*$", "", x)))
}

# The bioassay id is not a unique key on the sequencing side. read_seq_genotypes
# keys a multi-sample VCF as file:sample, and seq_col_bioassay strips that
# suffix, so every sample in one joint-called VCF would report the same
# seq_bioassay and the winning row would not say which sample won. The sample
# name and the file it came from are carried through to the output so a row
# always names exactly one thing.
seq_sample_name <- setNames(seq_samples$sample, seq_samples$key)
seq_source_file <- setNames(seq_samples$file, seq_samples$key)

# The array side: platform comes from which per-array VCF the sample was in.
array_platform <- setNames(
  sub("^IlluminaHumanMethylation", "",
      arr_declared$array_type[match(colnames(A), arr_declared$sample)]),
  colnames(A))
array_assay <- setNames(paste("Methylation", array_platform),
                        names(array_platform))

# The sequencing side: strategy comes from the manifest, when there is one.
seq_assay <- setNames(rep(NA_character_, ncol(V)), colnames(V))
if (nzchar(opt$seq_manifest) && file.exists(opt$seq_manifest)) {
  sm0 <- read.delim(opt$seq_manifest, check.names = FALSE)
  strategy <- setNames(as.character(sm0$experimental_strategy), sm0$Bioassay_ID)
  seq_assay[] <- unname(strategy[seq_col_bioassay(colnames(V))])
  unlisted <- names(seq_assay)[is.na(seq_assay)]
  if (length(unlisted)) {
    cat(sprintf("==> %d sequencing sample(s) are not in %s, so their assay is unknown: %s\n",
                length(unlisted), basename(opt$seq_manifest),
                paste(utils::head(unlisted, 5), collapse = ", ")))
  }
  # A manifest that matches nothing is a bug, not a cohort with unknown
  # assays: it means the bioassay ids were parsed out of the column names
  # wrongly, or the wrong manifest was passed. Either way every downstream
  # decision that reads seq_assay -- not least which samples are WGS --
  # silently defaults to "unknown", so this stops instead.
  if (all(is.na(seq_assay))) {
    stop("none of the ", length(seq_assay), " sequencing sample(s) matched a ",
         "Bioassay_ID in ", basename(opt$seq_manifest), ".\n",
         "  Parsed ids: ", paste(utils::head(unique(seq_col_bioassay(colnames(V))), 5),
                                 collapse = ", "), "\n",
         "  Manifest ids: ", paste(utils::head(unique(sm0$Bioassay_ID), 5),
                                   collapse = ", "), "\n",
         "  Pass the right manifest, or none at all, rather than scoring with ",
         "every assay unknown.")
  }
}

# ---- 2b. coverage, and what may be filled ------------------------------
# Coverage before any hom-ref filling -- this is how you tell a sample that
# genuinely matched at reference from one that was never covered.
arr_observed <- colSums(!is.na(A))
empty_arr <- names(arr_observed)[arr_observed == 0L]
if (length(empty_arr)) {
  cat(sprintf("!!! %d array sample(s) yielded no usable genotype at these sites:\n    %s\n",
              length(empty_arr), paste(empty_arr, collapse = ", ")))
  cat("    They are reported below with n_sites = 0 and call = no_overlap,\n")
  cat("    against every sequencing sample. Nothing about their identity has\n")
  cat("    been established either way.\n")
}

observed <- colSums(!is.na(V))
cat("==> sites observed per sequencing sample (of", length(shared), "):\n")
print(sort(observed))
empty_seq <- names(observed)[observed == 0L]
if (length(empty_seq)) {
  cat(sprintf("!!! %d sequencing sample(s) yielded no usable genotype at these sites:\n    %s\n",
              length(empty_seq), paste(empty_seq, collapse = ", ")))
  cat("    They are reported below with n_sites = 0 and call = no_overlap.\n")
  cat("    Nothing about their identity has been established either way.\n")
}

# A site with no sequencing record is left missing, never filled as hom-ref.
# 01 runs `bcftools call -c` without -v, so a record is written at every
# covered panel site, 0/0 included -- no record therefore means no reads, not
# reference. Filling would also skip the --min_depth check, and it can only
# ever create agreement, never disagreement, so every error it makes pushes a
# pair toward MATCH. Each pair is scored on the sites both samples carry.
cat("==> unobserved sites left missing; each pair is scored on the sites\n")
cat("    both samples actually carry.\n")

cat(sprintf("==> %d sites | %d array samples | %d sequencing samples\n",
            length(shared), ncol(A), ncol(V)))
if (length(shared) < 20) {
  cat("!!! few shared sites -- treat results as indicative only\n")
}

# ---- 3. concordance ----------------------------------------------------
message("==> 3/3  comparing")
# Every x column against every y column, over the sites both called. No pair
# is filtered out anywhere in here: a pair with nothing in common comes back
# with n_sites = 0, which is a result and belongs in the table.
#
# het_agree collapses each genotype to het or hom, which the array's
# homozygote labelling cannot change, and is computed over every shared site.
# concordance compares dosages as they stand, so it is computed only over the
# sites x_oriented marks as oriented; where that mask is NULL (array against
# array, where both sides carry the same labelling and it cancels) every
# shared site counts. Strictly that cancelling is a within-platform argument
# -- each platform is oriented separately, so a cross-platform array pair
# relies on the two derivations agreeing rather than on cancellation. They do
# agree now that EPICv1 is corrected (the four EPICv1/EPICv2 pairs score
# concordance equal to het_agree, with no opposite homozygotes), which is
# what makes those pairs a test of the orientation rather than a free pass.
pairwise <- function(X, Y, x_oriented = NULL) {
  # Every number below is a count over sites, so all pairs come out of a few
  # matrix products over sites x samples 0/1 indicator matrices rather than a
  # loop over pairs: entry [i, j] of crossprod(P, Q) is sum(P[, i] * Q[, j]),
  # which is exactly what the per-pair loop summed. The loop also assigned
  # into a data frame one cell at a time, so each assignment could copy a
  # whole column and the cost per pair grew with the table -- about 14 hours
  # at five million pairs, against seconds here. Same inputs, same columns,
  # same order.
  #
  # No mask (array against array) means every shared site counts, which is
  # what a mask of "called in X" comes to.
  if (is.null(x_oriented)) x_oriented <- !is.na(X)

  # Sites where the genotype is g and the mask allows it. NA is not a
  # genotype, so it contributes nothing to any count.
  is_g <- function(M, g, mask = TRUE) {
    m <- (M == g) & mask
    m[is.na(m)] <- FALSE
    m + 0                                 # numeric: crossprod takes no logical
  }

  px <- (!is.na(X)) + 0                   # site called in X
  py <- (!is.na(Y)) + 0                   # site called in Y
  hx <- is_g(X, 1)                        # het in X
  hy <- is_g(Y, 1)                        # het in Y

  n_sites <- crossprod(px, py)            # sites the pair both called
  # het_agree's numerator: (a == 1) == (b == 1) over the shared sites, i.e.
  # both het, or both hom whichever homozygote each is.
  n_hh    <- crossprod(hx, hy) + crossprod(px - hx, py - hy)
  n_or    <- crossprod(px * x_oriented, py)   # of those, the oriented ones

  gx <- lapply(0:2, function(g) is_g(X, g, x_oriented))
  gy <- lapply(0:2, function(g) is_g(Y, g))
  n_ident <- crossprod(gx[[1]], gy[[1]]) +    # 0 vs 0
             crossprod(gx[[2]], gy[[2]]) +    # 1 vs 1
             crossprod(gx[[3]], gy[[3]])      # 2 vs 2
  # Dosage 0 against dosage 2: the two samples share no allele at all. For one
  # person that cannot happen -- barring LOH, a CNV or a genotyping error --
  # which makes it the strongest single piece of evidence against identity,
  # and het_agree is blind to it by construction: collapsing to het-vs-hom
  # scores 0 against 2 as agreement. It is reported, not judged on. A wrong
  # FLIP at a site inverts every array sample there and manufactures exactly
  # this signal, so a MATCH carrying a few of these is as likely to be an
  # orientation bug as a bad call, and both are worth seeing.
  n_opp   <- crossprod(gx[[1]], gy[[3]]) + crossprod(gx[[3]], gy[[1]])

  # expand.grid varies x fastest, which is the column-major order of an
  # (ncol(X) x ncol(Y)) matrix, so each matrix flattens straight into a
  # column. ifelse() on a matrix returns a matrix, which a data frame would
  # take as several columns, hence the c() / as.integer() around each one.
  out <- expand.grid(x = colnames(X), y = colnames(Y), stringsAsFactors = FALSE)
  out$n_sites          <- as.integer(n_sites)
  out$n_sites_oriented <- as.integer(n_or)
  out$het_agree        <- c(ifelse(n_sites > 0, n_hh / n_sites, NA_real_))
  out$n_identical      <- as.integer(ifelse(n_or > 0, n_ident, NA))
  out$concordance      <- c(ifelse(n_or > 0, n_ident / n_or, NA_real_))
  out$n_opposite_hom   <- as.integer(ifelse(n_or > 0, n_opp, NA))
  # Ranked on the metric the call is made on. Ranking on one and judging on
  # the other lets a pair with the higher concordance be reported while a
  # different pair holds the higher het_agree -- i.e. the summary names the
  # wrong sample.
  out[order(-out$het_agree, -out$n_sites, -out$concordance), ]
}

# A pair that shares too few sites cannot be judged either way. The floor is
# a guard against a confident-looking call resting on a handful of sites.
# Four outcomes. TENTATIVE_MATCH is a match that clears both thresholds but
# should not be acted on by itself:
#   * fewer than --tentative_sites_below shared sites, however high
#     het_agree is -- a thin overlap moves too easily on a few genotyping
#     errors (the four known EPICv1/EPICv2 pairs span 35 to 51 sites, and the
#     35-site one scores 0.94, which is not the same evidence as 0.94 over 60)
#   * het_agree below --tentative_het_below on a full set of sites, i.e. a
#     match that only just clears --match_at
# A fifth outcome, no_overlap, for a pair with no site in common at all --
# most often a sequencing sample that produced no usable genotype anywhere.
# It used to come out as NA, which the summary counts then skipped over, so
# the run reported fewer pairs than it had written.
#
# BOTH scores must clear their thresholds. het_agree alone counts a pair that
# shares no allele at a site -- dosage 0 against dosage 2 -- as agreement,
# because both sides are homozygous and that is all it asks. That blindness is
# what makes it immune to the array's homozygote labelling, and it is why the
# verdict and the ranking are still made on it. But it means het_agree cannot
# see an exclusion, and an exclusion is the strongest evidence against a pair.
# concordance can see it, and now that all three platforms are oriented
# against matched WGS it is trustworthy enough to be required rather than
# merely reported. The two are far apart on unrelated pairs and together on
# true ones, so requiring both costs nothing and closes the gap.
#
# A pair with no oriented site in common has concordance NA. That is not
# evidence of a match, so it cannot clear the threshold.
call_pair <- function(het_agree, n_sites, concordance) {
  out <- rep(NA_character_, length(het_agree))
  known <- !is.na(het_agree)
  out[!known] <- "no_overlap"
  thin <- known & n_sites < opt$min_sites
  out[thin] <- "insufficient_sites"
  rest <- known & !thin
  conc_ok <- !is.na(concordance) & concordance >= opt$concordance_at
  out[rest & (het_agree < opt$match_at | !conc_ok)] <- "MISMATCH"
  matched <- rest & het_agree >= opt$match_at & conc_ok
  out[matched] <- ifelse(
    n_sites[matched] < opt$tentative_sites_below |
      het_agree[matched] < opt$tentative_het_below,
    "TENTATIVE_MATCH", "MATCH")
  out
}

# The sites behind n_opposite_hom, for the pairs where the count carries
# information. A MISMATCH is full of opposite homozygotes and says nothing by
# having them; the rows worth reading are the ones inside a MATCH, where the
# same donor appears to share no allele at a site. That is LOH, a bad probe,
# or a FLIP derived the wrong way round -- and the last of those is a bug in
# the panel, not in the sample, so it needs the rsid and the platform, not
# just a count. The array beta is carried too: a call sitting just past
# --het_min or --het_max is a different story from one at 0.02.
opposite_hom_sites <- function(pairs, X, Y, x_oriented, comparison) {
  if (!nrow(pairs)) return(NULL)
  bind_rows(lapply(seq_len(nrow(pairs)), function(k) {
    xn <- pairs$x[k]; yn <- pairs$y[k]
    a <- X[, xn]; b <- Y[, yn]
    ok <- !is.na(a) & !is.na(b)
    if (!is.null(x_oriented)) ok <- ok & x_oriented[, xn]
    i <- which(ok & abs(a - b) == 2L)
    if (!length(i)) return(NULL)
    tibble(comparison = comparison, x_sample = xn, y_sample = yn,
           pair_call = pairs$call[k], rsid = rownames(X)[i],
           dose_x = a[i], dose_y = b[i])
  }))
}

# Site and probe context for those rows, from the array side: 03 does not read
# the chemistry table, so rsid plus array_type is what lets a row be looked up
# in panel/array_rs_probe_chemistry.tsv, where the Type I/II design and the
# derived polarity live.
arr_site_ctx <- arr %>%
  select(sample, rsid, array_type, chrom, pos, ref, alt, flip, n_probe,
         beta, detp)

opp_collected <- list()

res <- pairwise(A, V, A_oriented)
names(res)[names(res) == "x"] <- "array"
names(res)[names(res) == "y"] <- "vcf"
res <- data.frame(
  array_bioassay = res$array,
  array_assay    = unname(array_assay[res$array]),
  seq_bioassay   = seq_col_bioassay(res$vcf),
  seq_sample     = unname(seq_sample_name[res$vcf]),
  seq_vcf        = unname(seq_source_file[res$vcf]),
  seq_assay      = unname(seq_assay[res$vcf]),
  n_sites        = res$n_sites,
  het_agree      = round(res$het_agree, 4),
  n_sites_oriented = res$n_sites_oriented,
  n_identical    = res$n_identical,
  concordance    = round(res$concordance, 4),
  n_opposite_hom = res$n_opposite_hom,
  # Sex consistency, not identity: the chrX sites are out of the scores
  # above. A sample with 0 hets over a decent chrX site count is male or has
  # lost an X; a pair disagreeing on that is worth a second look, but a
  # tumour losing an X is common enough that it is not called on.
  array_chrx_het   = unname(arr_chrx$het[res$array]),
  array_chrx_sites = unname(arr_chrx$sites[res$array]),
  seq_chrx_het     = unname(seq_chrx$het[res$vcf]),
  seq_chrx_sites   = unname(seq_chrx$sites[res$vcf]),
  .vcf_key       = res$vcf,
  stringsAsFactors = FALSE)

# ---- 4. match or mismatch ----------------------------------------------
# Called from the numbers, not from the manifests: sample ids are not always
# supplied, and a verdict that evaporates when they are missing is no use.
#
# het_agree rather than concordance, because it is invariant to the array's
# homozygote labelling and so is the sturdier of the two. The threshold is a
# heuristic and is an option so it can be argued with; `margin` is reported
# beside the call so a thin lead over the runner-up stays visible.
#
# The thresholds themselves were calibrated on array-vs-array pairs (see
# --match_at) and are applied here to array-vs-sequencing pairs, which carry a
# different error profile. Treat a call near the threshold as a question.
#
# EVERY pair is called, not just the winner per array sample: a sample can
# legitimately match more than one sequencing sample -- a tumour and its
# matched normal are the same donor -- and a second match is a finding, not a
# runner-up to be discarded.
res$call <- call_pair(res$het_agree, res$n_sites, res$concordance)

hit <- res$call %in% c("MATCH", "TENTATIVE_MATCH") &
  !is.na(res$n_opposite_hom) & res$n_opposite_hom > 0L
opp_collected$seq <- opposite_hom_sites(
  data.frame(x = res$array_bioassay[hit], y = res$.vcf_key[hit],
             call = res$call[hit], stringsAsFactors = FALSE),
  A, V, A_oriented, "array_vs_seq")

# ---- 5. one table, ranked within each array sample ---------------------
# One file rather than three. A per-pair table and a best-hit summary are the
# same calls at two levels of detail, and keeping them apart meant the same
# number could be read off two files and disagree if only one was rerun.
# `rank` carries what the summary used to: rank == 1 is the best hit for that
# array sample, so filtering on it reproduces the old best-match table, and
# the pairs behind it stay visible underneath instead of being dropped.
res <- do.call(rbind, lapply(split(res, res$array_bioassay), function(d) {
  # The site floor is applied BEFORE ranking, not after. A sample covering a
  # single site agrees with it perfectly about a third of the time, and that
  # 1.0 would otherwise take rank 1 over a genuine 60-site match -- the row
  # would be labelled insufficient_sites and the real answer lost. Pairs
  # below the floor sort beneath every pair that clears it; where nothing
  # clears it they rank among themselves, so rank 1 always exists.
  clears <- !is.na(d$n_sites) & d$n_sites >= opt$min_sites
  # Ranked on het_agree, which is what call_pair judges on too. Ranking on
  # concordance and labelling on het_agree would report one sample's score
  # against another sample's name, and would eventually hide a true match
  # behind a higher-concordance stranger. Ties go to the pair resting on more
  # sites, then to the better concordance. A no_overlap pair carries NA and
  # sorts to the end of its group rather than being dropped.
  d <- d[order(-clears, -d$het_agree, -d$n_sites, -d$concordance), ]
  d$rank <- seq_len(nrow(d))
  # The margin belongs to the top row alone: for any other row the comparison
  # has no meaning. It is a het_agree margin, on the same scale as the call.
  d$margin <- NA_real_
  if (nrow(d) > 1L) d$margin[1] <- round(d$het_agree[1] - d$het_agree[2], 4)
  d
}))
res <- res[order(res$array_bioassay, res$rank), ]
rownames(res) <- NULL
res <- res[, c("array_bioassay", "array_assay", "seq_bioassay", "seq_sample",
               "seq_vcf", "seq_assay", "n_sites", "het_agree",
               "n_sites_oriented", "n_identical", "concordance",
               "n_opposite_hom", "array_chrx_het", "array_chrx_sites",
               "seq_chrx_het", "seq_chrx_sites", "rank", "margin", "call")]
all_matches_path <- write_tsv_out(res, opt$all_matches_out)

# Every row is accounted for in these counts: they have to add up to the
# number of pairs written, or something has been dropped on the way.
tally <- function(x) {
  sprintf("%d MATCH, %d TENTATIVE_MATCH, %d MISMATCH, %d insufficient_sites, %d no_overlap",
          sum(x %in% "MATCH"), sum(x %in% "TENTATIVE_MATCH"),
          sum(x %in% "MISMATCH"), sum(x %in% "insufficient_sites"),
          sum(x %in% "no_overlap"))
}
top <- res[res$rank == 1L, , drop = FALSE]
cat(sprintf("==> %d array x sequencing pairs -> %s\n", nrow(res), all_matches_path))
cat(sprintf("    every pair:            %s\n", tally(res$call)))
cat(sprintf("    rank 1, one per array: %s\n", tally(top$call)))
cat(sprintf("    (%d array samples; MATCH needs het_agree >= %s AND concordance >= %s, on at least %d shared sites)\n",
            nrow(top), opt$match_at, opt$concordance_at, opt$min_sites))
stopifnot(sum(!is.na(res$call)) == nrow(res))
if (ncol(V) == 1L) {
  cat("    only one sequencing sample, so there is no runner-up and no margin:\n")
  cat("    every array sample is forced onto it and the call rests on het_agree alone.\n")
}

# ---- 5. array against array, on request --------------------------------
# The sequencing side is not involved: this asks whether two methylation
# samples are the same donor, which is how a duplicate or a relabelled array
# sample shows up. Only the unique pairs are reported -- the comparison is
# symmetric and a sample against itself is trivially 1.
if (isTRUE(opt$array_vs_array)) {
  message("==> comparing the arrays against each other")
  if (ncol(A) < 2L) {
    cat("==> array-vs-array skipped: need at least 2 array samples, have",
        ncol(A), "\n")
  } else {
    # No orientation mask: two array samples on the SAME platform carry the
    # same labelling at a site, arbitrary or not, so it cancels between them.
    # A cross-platform pair instead relies on the two platforms' derivations
    # agreeing -- see the note on pairwise() above.
    ap <- pairwise(A, A)
    ap <- ap[ap$x < ap$y, , drop = FALSE]
    ap <- data.frame(
      array_bioassay_1 = ap$x,
      array_assay_1    = unname(array_assay[ap$x]),
      array_bioassay_2 = ap$y,
      array_assay_2    = unname(array_assay[ap$y]),
      n_sites          = ap$n_sites,
      het_agree        = round(ap$het_agree, 4),
      n_identical      = ap$n_identical,
      concordance      = round(ap$concordance, 4),
      n_opposite_hom   = ap$n_opposite_hom,
      chrx_het_1       = unname(arr_chrx$het[ap$x]),
      chrx_sites_1     = unname(arr_chrx$sites[ap$x]),
      chrx_het_2       = unname(arr_chrx$het[ap$y]),
      chrx_sites_2     = unname(arr_chrx$sites[ap$y]),
      stringsAsFactors = FALSE)
    ap$call <- call_pair(ap$het_agree, ap$n_sites, ap$concordance)

    aa_hit <- ap$call %in% c("MATCH", "TENTATIVE_MATCH") &
      !is.na(ap$n_opposite_hom) & ap$n_opposite_hom > 0L
    # No orientation mask here, as in the scoring: two array samples carry the
    # same labelling at a site, so it cancels between them. That is what makes
    # these pairs the sharper test of a site -- a same-donor array pair showing
    # opposite homozygotes cannot be blamed on the sequencing side at all.
    opp_collected$arr <- opposite_hom_sites(
      data.frame(x = ap$array_bioassay_1[aa_hit], y = ap$array_bioassay_2[aa_hit],
                 call = ap$call[aa_hit], stringsAsFactors = FALSE),
      A, A, NULL, "array_vs_array")
    ap <- ap[order(-ap$het_agree, -ap$n_sites), ]
    rownames(ap) <- NULL
    array_pairs_path <- write_tsv_out(ap, opt$array_pairs_out)
    hits <- ap[ap$call %in% c("MATCH", "TENTATIVE_MATCH"), , drop = FALSE]
    cat(sprintf("==> %d array pairs compared, %d MATCH or TENTATIVE_MATCH -> %s\n",
                nrow(ap), nrow(hits), array_pairs_path))
    if (nrow(hits)) {
      cat("    two array samples calling MATCH are the same donor: a duplicate,\n")
      cat("    a relabel, or two samples genuinely taken from one person.\n")
      print(head(hits, 10), row.names = FALSE, digits = 3)
    }
  }
}

# ---- 5b. the opposite-homozygote sites ---------------------------------
# Written whether or not there are any: an empty file is the statement that
# every MATCH in this run shares at least one allele at every oriented site,
# and that is worth being able to see rather than infer from a missing file.
opp <- bind_rows(opp_collected)
if (is.null(opp) || !nrow(opp)) {
  opp <- tibble(comparison = character(), x_sample = character(),
                y_sample = character(), pair_call = character(),
                rsid = character(), dose_x = integer(), dose_y = integer())
}
# Both sides carry array_type and flip, because orientation is derived per
# platform: in a cross-platform pair the two sides can disagree about which
# homozygote is which, and that is the difference between a panel bug and a
# real exclusion. flip_y / array_type_y are NA where y is a sequencing
# sample, which is itself the statement that y has no orientation to compare.
opp <- opp %>%
  left_join(arr_site_ctx, by = c("x_sample" = "sample", "rsid" = "rsid")) %>%
  left_join(select(arr_site_ctx, sample, rsid, array_type_y = array_type,
                   flip_y = flip, beta_y = beta, detp_y = detp),
            by = c("y_sample" = "sample", "rsid" = "rsid")) %>%
  select(comparison, x_sample, y_sample, pair_call, rsid, chrom, pos, ref, alt,
         array_type_x = array_type, flip_x = flip, array_type_y, flip_y,
         n_probe, dose_x, dose_y,
         beta_x = beta, detp_x = detp, beta_y, detp_y) %>%
  arrange(comparison, x_sample, y_sample, chrom, pos)
opp_path <- write_tsv_out(opp, opt$opposite_hom_out)
if (nrow(opp)) {
  cat(sprintf("\n==> %d opposite-homozygote site(s) inside %d matched pair(s) -> %s\n",
              nrow(opp), nrow(distinct(opp, comparison, x_sample, y_sample)),
              opp_path))
  cat("    A matched pair sharing NO allele at a site is LOH, a bad probe, or\n")
  cat("    a FLIP derived the wrong way round. Group by rsid and array_type:\n")
  cat("    a site recurring across unrelated matched pairs is the panel's\n")
  cat("    fault, not the samples'.\n")
  print(as.data.frame(utils::head(
    count(opp, array_type_x, rsid, name = "n_pairs") %>% arrange(desc(n_pairs)), 10)),
    row.names = FALSE)
} else {
  cat(sprintf("\n==> no opposite-homozygote sites in any matched pair -> %s (header only)\n",
              opp_path))
}

cat("\n==> best match per array sample (rank 1 of each group)\n")
print(top[order(-top$het_agree, -top$n_sites), setdiff(names(top), "rank")],
      row.names = FALSE, digits = 3)
cat("\nA MATCH clears BOTH het_agree >= --match_at and concordance >=\n")
cat("--concordance_at. The row above was RANKED on het_agree alone, which\n")
cat("is the metric invariant to the array's homozygote labelling. Read it\n")
cat("beside the margin: a MATCH with a thin lead over the runner-up means\n")
cat("the site set is too sparse to separate two candidates, not that the\n")
cat("call is wrong. Where concordance sits well below het_agree, orientation\n")
cat("is the suspect rather than identity -- and that gap is now what keeps\n")
cat("such a pair from being called a MATCH.\n")

# ---- 6. exit status ----------------------------------------------------
# A sequencing sample with no usable genotype has not been checked, and a
# pipeline that exits 0 says it has. Everything above is written first, so the
# table and the summary are on disk to look at; only the status says no.
if (length(empty_arr) && !isTRUE(opt$allow_empty_array_samples)) {
  cat(sprintf("\n!!! %d of %d array sample(s) produced no usable genotype at these sites:\n    %s\n",
              length(empty_arr), ncol(A), paste(empty_arr, collapse = ", ")))
  cat("    Their identity is unchecked, not disproved. Check the probe\n")
  cat("    betas and detection p-values behind them and rerun, or pass\n")
  cat("    --allow_empty_array_samples TRUE once you know why they are empty.\n")
  quit(status = 1L, save = "no")
}
if (length(empty_seq) && !isTRUE(opt$allow_empty_seq_samples)) {
  cat(sprintf("\n!!! %d of %d sequencing sample(s) produced no usable genotype at these sites:\n    %s\n",
              length(empty_seq), ncol(V), paste(empty_seq, collapse = ", ")))
  cat("    Their identity is unchecked, not disproved, and no MISMATCH in\n")
  cat("    this run rules them out as the true partner. Check those VCFs --\n")
  cat("    contigs, panel and ploidy -- and rerun, or pass\n")
  cat("    --allow_empty_seq_samples TRUE once you know why they are empty.\n")
  quit(status = 1L, save = "no")
}
