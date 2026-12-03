#!/usr/bin/env Rscript
# Concordance between the array VCFs from 02 and the sequencing VCFs from 01.
#
# Both sides are VCFs on GRCh38. The alleles are reconciled here rather than
# assumed: a sequencing record naming REF/ALT the other way round has its
# dosage inverted, and one naming different alleles altogether is dropped.
#
# Four numbers per pair, because the panel is thin enough that one of them
# agreeing is not worth believing on its own:
#   n_sites           sites the pair both called
#   het_agree         het vs hom agreement over those sites. Invariant to the
#                     array's homozygote labelling, so it is the metric the
#                     verdict is made on and the one the best match is ranked
#                     by -- the two must be the same metric or the table can
#                     report one sample and judge another.
#   n_sites_oriented  of those sites, how many 02 could orient
#   concordance       exact dosage agreement over the oriented sites only.
#                     Corroboration, not a decision metric: at a site whose
#                     orientation 02 could not settle, which homozygote is
#                     which is arbitrary, so exact agreement there is a coin
#                     toss. NA when a pair has no oriented site in common.
# The MATCH/MISMATCH call comes from het_agree against --match_at, so it is
# decided by the data and does not need donor ids to be supplied.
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
  # Both defaults are calibrated against the four EPICv1/EPICv2 pairs of the
  # same donors in the test manifest (GEO GSM9038234-41). Those four score
  # het_agree 0.863-0.943 over 35-51 shared sites, while all 899 other array
  # pairs top out at 0.746 -- so 0.8 sits in a clean gap, and a floor above 35
  # would throw away a true pair.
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
  make_option("--array_pairs_out", type = "character", default = NULL,
              help = "TSV for the array-vs-array comparison; required with
              --array_vs_array"),
  make_option("--assume_homref", type = "logical", default = FALSE,
              help = "Treat a site with no sequencing record as hom-ref.
              Defensible only when every sequencing sample is WGS, NOT for
              WXS/RNA-Seq, where absence usually means no coverage. Default
              FALSE"),
  make_option("--seq_manifest", type = "character", default = "",
              help = "Optional: supplies experimental_strategy as seq_assay,
              which is also what --assume_homref is gated on"),
  make_option("--min_depth", type = "integer", default = 6,
              help = "Set aside a sequencing genotype whose FORMAT/AD totals
              fewer reads than this. Genotypes with no AD at all are kept and
              counted separately. 0 disables. Default 6"),
  make_option("--allow_empty_seq_samples", type = "logical", default = FALSE,
              help = "Exit 0 even when a sequencing sample yielded no usable
              genotype. The run still reports those samples as n_sites = 0;
              this only decides whether that is treated as a failure.
              Default FALSE")
)
opt <- parse_args(OptionParser(option_list = option_list))

required <- c("array_vcf_dir", "seq_vcf_dir", "sites", "all_matches_out")
if (isTRUE(opt$array_vs_array)) required <- c(required, "array_pairs_out")
missing <- required[vapply(required, function(k) is.null(opt[[k]]), logical(1))]
if (length(missing)) {
  stop("missing required option(s): --", paste(missing, collapse = ", --"))
}
for (d in unique(dirname(c(opt$all_matches_out, opt$array_pairs_out)))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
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
    # The record itself is kept either way: it is evidence that this sample
    # was looked at here, which matters when --assume_homref fills the gaps.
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
arr_cols <- sort(unique(arr$sample))
# Every sample every readable VCF declares, not only those with records: a
# sample with nothing at these sites gets a column of NA, which becomes an
# honest n_sites = 0 row rather than no row at all.
seq_cols <- sort(unique(seq_samples$key))
A <- matrix(NA_integer_, length(shared), length(arr_cols),
            dimnames = list(shared, arr_cols))
keep_a <- arr$rsid %in% shared
A[cbind(match(arr$rsid[keep_a], shared),
        match(arr$sample[keep_a], arr_cols))] <- arr$dose[keep_a]
# Which of the array's sites 02 could orient, per array sample. Sites it could
# not are scored on het_agree only -- their homozygote labels are arbitrary,
# so exact dosage agreement there is a coin toss.
A_oriented <- matrix(FALSE, length(shared), length(arr_cols),
                     dimnames = list(shared, arr_cols))
A_oriented[cbind(match(arr$rsid[keep_a], shared),
                 match(arr$sample[keep_a], arr_cols))] <- arr$oriented[keep_a]
V <- matrix(NA_integer_, length(shared), length(seq_cols),
            dimnames = list(shared, seq_cols))
keep_v <- seq$rsid %in% shared
V[cbind(match(seq$rsid[keep_v], shared),
        match(seq$key[keep_v], seq_cols))] <- seq$dose[keep_v]
# Where a record exists at all, callable or not. "./.", a triallelic call and
# a site the caller never emitted are three different statements, and only the
# last one is an absence that --assume_homref may fill.
V_record <- matrix(FALSE, length(shared), length(seq_cols),
                   dimnames = list(shared, seq_cols))
V_record[cbind(match(seq$rsid[keep_v], shared),
               match(seq$key[keep_v], seq_cols))] <- TRUE

n_unoriented <- sum(!apply(A_oriented, 1, any))
if (n_unoriented) {
  cat(sprintf("==> %d of %d sites could not be oriented by 02; they count toward het_agree and n_sites, not concordance\n",
              n_unoriented, length(shared)))
}

# ---- 2. what each column is -------------------------------------------
# Both tables are keyed by bioassay id and assay, not by file name, so a row
# says what it is without needing the manifests open beside it.
seq_col_bioassay <- function(x) sub("^(BA_[^_]+).*$", "\\1", sub(":.*$", "", x))

# The array side: platform comes from which per-array VCF the sample was in.
array_platform <- setNames(
  sub("^IlluminaHumanMethylation", "", arr$array_type[match(colnames(A), arr$sample)]),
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
}

# ---- 2b. coverage, and what may be filled ------------------------------
# Coverage before any hom-ref filling -- this is how you tell a sample that
# genuinely matched at reference from one that was never covered.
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

if (isTRUE(opt$assume_homref)) {
  # Filling is only defensible where absence really does mean "reference":
  # WGS, and only for a sample that was read at all. On WXS or RNA-Seq a gap
  # is almost always no coverage, and filling it manufactures agreement at
  # every site the sample never saw -- which is most of them.
  is_wgs <- !is.na(seq_assay) &
    grepl("^(wgs|whole[ _-]?genome)", seq_assay, ignore.case = TRUE)
  fillable <- is_wgs & observed > 0L
  skipped <- colnames(V)[!fillable]
  if (any(fillable)) {
    cols <- colnames(V)[fillable]
    gap <- is.na(V[, cols, drop = FALSE]) & !V_record[, cols, drop = FALSE]
    V[, cols][gap] <- 0L
    cat(sprintf("==> filled unobserved sites as hom-ref for %d WGS sample(s): %s\n",
                length(cols), paste(cols, collapse = ", ")))
    cat("    Sites the caller did emit but could not call (./., multi-allelic)\n")
    cat("    are left missing: those are refusals, not reference calls.\n")
  }
  if (length(skipped)) {
    cat(sprintf("==> --assume_homref NOT applied to %d sample(s) -- not WGS, assay unknown, or nothing observed: %s\n",
                length(skipped), paste(utils::head(skipped, 8), collapse = ", ")))
    cat("    Supply --seq_manifest to identify assays, or leave the flag off.\n")
  }
} else {
  cat("==> unobserved sites left missing; each pair is scored on the sites\n")
  cat("    both samples actually carry (--assume_homref TRUE fills them for\n")
  cat("    WGS samples only).\n")
}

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
# array, where both sides carry the same arbitrary labelling and it cancels)
# every shared site counts.
pairwise <- function(X, Y, x_oriented = NULL) {
  out <- expand.grid(x = colnames(X), y = colnames(Y), stringsAsFactors = FALSE)
  out$n_sites <- out$n_sites_oriented <- NA_integer_
  out$concordance <- out$het_agree <- NA_real_
  for (k in seq_len(nrow(out))) {
    a <- X[, out$x[k]]; b <- Y[, out$y[k]]
    ok <- !is.na(a) & !is.na(b)
    ok_or <- if (is.null(x_oriented)) ok else ok & x_oriented[, out$x[k]]
    out$n_sites[k] <- sum(ok)
    out$n_sites_oriented[k] <- sum(ok_or)
    if (sum(ok)) {
      out$het_agree[k] <- mean((a[ok] == 1) == (b[ok] == 1))
    }
    if (sum(ok_or)) {
      out$concordance[k] <- mean(a[ok_or] == b[ok_or])
    }
  }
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
call_pair <- function(het_agree, n_sites) {
  out <- rep(NA_character_, length(het_agree))
  known <- !is.na(het_agree)
  out[!known] <- "no_overlap"
  thin <- known & n_sites < opt$min_sites
  out[thin] <- "insufficient_sites"
  rest <- known & !thin
  out[rest & het_agree < opt$match_at] <- "MISMATCH"
  matched <- rest & het_agree >= opt$match_at
  out[matched] <- ifelse(
    n_sites[matched] < opt$tentative_sites_below |
      het_agree[matched] < opt$tentative_het_below,
    "TENTATIVE_MATCH", "MATCH")
  out
}

res <- pairwise(A, V, A_oriented)
names(res)[names(res) == "x"] <- "array"
names(res)[names(res) == "y"] <- "vcf"
res <- data.frame(
  array_bioassay = res$array,
  array_assay    = unname(array_assay[res$array]),
  seq_bioassay   = seq_col_bioassay(res$vcf),
  seq_assay      = unname(seq_assay[res$vcf]),
  n_sites        = res$n_sites,
  het_agree      = round(res$het_agree, 4),
  n_sites_oriented = res$n_sites_oriented,
  concordance    = round(res$concordance, 4),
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
res$call <- call_pair(res$het_agree, res$n_sites)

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
res <- res[, c("array_bioassay", "array_assay", "seq_bioassay", "seq_assay",
               "n_sites", "het_agree", "n_sites_oriented", "concordance",
               "rank", "margin", "call")]
write.table(res, opt$all_matches_out,
            sep = "\t", quote = FALSE, row.names = FALSE)

# Every row is accounted for in these counts: they have to add up to the
# number of pairs written, or something has been dropped on the way.
tally <- function(x) {
  sprintf("%d MATCH, %d TENTATIVE_MATCH, %d MISMATCH, %d insufficient_sites, %d no_overlap",
          sum(x %in% "MATCH"), sum(x %in% "TENTATIVE_MATCH"),
          sum(x %in% "MISMATCH"), sum(x %in% "insufficient_sites"),
          sum(x %in% "no_overlap"))
}
top <- res[res$rank == 1L, , drop = FALSE]
cat(sprintf("==> %d array x sequencing pairs -> %s\n", nrow(res), opt$all_matches_out))
cat(sprintf("    every pair:            %s\n", tally(res$call)))
cat(sprintf("    rank 1, one per array: %s\n", tally(top$call)))
cat(sprintf("    (%d array samples, het_agree >= %s on at least %d shared sites)\n",
            nrow(top), opt$match_at, opt$min_sites))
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
    # No orientation mask: both array samples carry the same labelling at a
    # site, arbitrary or not, so it cancels between them.
    ap <- pairwise(A, A)
    ap <- ap[ap$x < ap$y, , drop = FALSE]
    ap <- data.frame(
      array_bioassay_1 = ap$x,
      array_assay_1    = unname(array_assay[ap$x]),
      array_bioassay_2 = ap$y,
      array_assay_2    = unname(array_assay[ap$y]),
      n_sites          = ap$n_sites,
      het_agree        = round(ap$het_agree, 4),
      concordance      = round(ap$concordance, 4),
      stringsAsFactors = FALSE)
    ap$call <- call_pair(ap$het_agree, ap$n_sites)
    ap <- ap[order(-ap$het_agree, -ap$n_sites), ]
    rownames(ap) <- NULL
    write.table(ap, opt$array_pairs_out,
                sep = "\t", quote = FALSE, row.names = FALSE)
    hits <- ap[ap$call %in% c("MATCH", "TENTATIVE_MATCH"), , drop = FALSE]
    cat(sprintf("==> %d array pairs compared, %d MATCH or TENTATIVE_MATCH -> %s\n",
                nrow(ap), nrow(hits), opt$array_pairs_out))
    if (nrow(hits)) {
      cat("    two array samples calling MATCH are the same donor: a duplicate,\n")
      cat("    a relabel, or two samples genuinely taken from one person.\n")
      print(head(hits, 10), row.names = FALSE, digits = 3)
    }
  }
}

cat("\n==> best match per array sample (rank 1 of each group)\n")
print(top[order(-top$het_agree, -top$n_sites), setdiff(names(top), "rank")],
      row.names = FALSE, digits = 3)
cat("\nThe call is het_agree against --match_at, and the row above it was\n")
cat("chosen on the same number. Read it beside the margin: a MATCH with a\n")
cat("thin lead over the runner-up means the site set is too sparse to\n")
cat("separate two candidates, not that the call is wrong. concordance is\n")
cat("corroboration over the oriented sites only; where it sits well below\n")
cat("het_agree, orientation is the suspect, not identity.\n")

# ---- 6. exit status ----------------------------------------------------
# A sequencing sample with no usable genotype has not been checked, and a
# pipeline that exits 0 says it has. Everything above is written first, so the
# table and the summary are on disk to look at; only the status says no.
if (length(empty_seq) && !isTRUE(opt$allow_empty_seq_samples)) {
  cat(sprintf("\n!!! %d of %d sequencing sample(s) produced no usable genotype at these sites:\n    %s\n",
              length(empty_seq), ncol(V), paste(empty_seq, collapse = ", ")))
  cat("    Their identity is unchecked, not disproved, and no MISMATCH in\n")
  cat("    this run rules them out as the true partner. Check those VCFs --\n")
  cat("    contigs, panel and ploidy -- and rerun, or pass\n")
  cat("    --allow_empty_seq_samples TRUE once you know why they are empty.\n")
  quit(status = 1L, save = "no")
}
