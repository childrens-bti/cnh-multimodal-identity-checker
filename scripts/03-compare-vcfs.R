#!/usr/bin/env Rscript
# Concordance between the array VCFs from 02 and the sequencing VCFs from 01.
#
# Both sides are now VCFs on GRCh38 with a common REF/ALT orientation, so this
# step only measures agreement; it no longer has to guess orientation while
# doing so.
#
# Three numbers per pair, because the panel is thin enough that one of them
# agreeing is not worth believing on its own:
#   concordance  exact dosage agreement
#   het_agree    het vs hom agreement, invariant to any residual allele flip,
#                and so the one to trust if the two diverge
#   n_sites      how many sites the pair actually shared
# The MATCH/MISMATCH call comes from het_agree against --match_at, so it is
# decided by the data and does not need donor ids to be supplied.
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
  make_option("--concordance_out", type = "character", default = NULL,
              help = "TSV of every array x sequencing pair"),
  make_option("--best_match_out", type = "character", default = NULL,
              help = "TSV of the best sequencing match per array sample"),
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
  make_option("--assume_homref", type = "logical", default = TRUE,
              help = "Treat a site with no sequencing record as hom-ref.
              Defensible for WGS, NOT for WXS/RNA-Seq. Default TRUE"),
  make_option("--seq_manifest", type = "character", default = "",
              help = "Optional: supplies experimental_strategy as seq_assay")
)
opt <- parse_args(OptionParser(option_list = option_list))

required <- c("array_vcf_dir", "seq_vcf_dir", "sites", "concordance_out",
              "best_match_out")
if (isTRUE(opt$array_vs_array)) required <- c(required, "array_pairs_out")
missing <- required[vapply(required, function(k) is.null(opt[[k]]), logical(1))]
if (length(missing)) {
  stop("missing required option(s): --", paste(missing, collapse = ", --"))
}
for (d in unique(dirname(c(opt$concordance_out, opt$best_match_out,
                           opt$array_pairs_out)))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

# ---- 1. both sides -----------------------------------------------------
message("==> 1/3  reading array VCFs from ", opt$array_vcf_dir)
arr <- read_array_vcfs(opt$array_vcf_dir) %>% filter(!is.na(dose))
if (!nrow(arr)) stop("no called array genotypes in ", opt$array_vcf_dir)

message("==> 2/3  reading sequencing VCFs from ", opt$seq_vcf_dir)
sites <- read_sites_bed(opt$sites)
seq <- read_seq_genotypes(opt$seq_vcf_dir, opt$sites) %>% label_seq_sites(sites)
if (!nrow(seq)) stop("no VCF records at the array sites -- nothing to compare")

# A multi-sample VCF would otherwise collapse its samples onto one column.
per_file <- tapply(seq$sample, seq$file, function(x) length(unique(x)))
seq$key <- ifelse(per_file[seq$file] > 1L,
                  paste(seq$file, seq$sample, sep = ":"), seq$file)

shared <- sort(intersect(unique(arr$rsid), unique(seq$rsid)))
if (!length(shared)) stop("zero shared sites between the array and sequencing VCFs")

arr_cols <- sort(unique(arr$sample))
seq_cols <- sort(unique(seq$key))
A <- matrix(NA_integer_, length(shared), length(arr_cols),
            dimnames = list(shared, arr_cols))
keep_a <- arr$rsid %in% shared
A[cbind(match(arr$rsid[keep_a], shared),
        match(arr$sample[keep_a], arr_cols))] <- arr$dose[keep_a]
V <- matrix(NA_integer_, length(shared), length(seq_cols),
            dimnames = list(shared, seq_cols))
keep_v <- seq$rsid %in% shared
V[cbind(match(seq$rsid[keep_v], shared),
        match(seq$key[keep_v], seq_cols))] <- seq$dose[keep_v]

# Coverage before any hom-ref filling -- this is how you tell a sample that
# genuinely matched at reference from one that was never covered.
cat("==> sites observed per sequencing sample (of", length(shared), "):\n")
print(sort(colSums(!is.na(V))))
if (isTRUE(opt$assume_homref)) {
  cat("==> filling unobserved sites as hom-ref (--assume_homref FALSE to disable).\n")
  cat("    Defensible for WGS; NOT for WXS/RNA-Seq, where absence usually\n")
  cat("    means no coverage and this will manufacture agreement.\n")
  V[is.na(V)] <- 0L
}

cat(sprintf("==> %d shared sites | %d array samples | %d sequencing samples\n",
            length(shared), ncol(A), ncol(V)))
if (length(shared) < 20) {
  cat("!!! few shared sites -- treat results as indicative only\n")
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
}

# ---- 3. concordance ----------------------------------------------------
message("==> 3/3  comparing")
# Every x column against every y column, over the sites both called.
# het_agree collapses each genotype to het or hom, which a residual allele
# flip cannot change; concordance compares the dosages as they stand.
pairwise <- function(X, Y) {
  out <- expand.grid(x = colnames(X), y = colnames(Y), stringsAsFactors = FALSE)
  out$n_sites <- out$concordance <- out$het_agree <- NA_real_
  for (k in seq_len(nrow(out))) {
    a <- X[, out$x[k]]; b <- Y[, out$y[k]]
    ok <- !is.na(a) & !is.na(b)
    out$n_sites[k] <- sum(ok)
    if (sum(ok)) {
      out$concordance[k] <- mean(a[ok] == b[ok])
      out$het_agree[k]   <- mean((a[ok] == 1) == (b[ok] == 1))
    }
  }
  out[order(-out$concordance), ]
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
call_pair <- function(het_agree, n_sites) {
  out <- rep(NA_character_, length(het_agree))
  known <- !is.na(het_agree)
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

res <- pairwise(A, V)
names(res)[names(res) == "x"] <- "array"
names(res)[names(res) == "y"] <- "vcf"
res <- data.frame(
  array_bioassay = res$array,
  array_assay    = unname(array_assay[res$array]),
  seq_bioassay   = seq_col_bioassay(res$vcf),
  seq_assay      = unname(seq_assay[res$vcf]),
  n_sites        = res$n_sites,
  concordance    = round(res$concordance, 4),
  het_agree      = round(res$het_agree, 4),
  seq_vcf        = res$vcf,
  stringsAsFactors = FALSE)
# Every pair is called, not just the winner per array sample: a sample can
# legitimately match more than one sequencing sample (a tumour and its
# matched normal are the same donor), and a second match is a finding, not
# a runner-up to be discarded.
res$call <- call_pair(res$het_agree, res$n_sites)
res <- res[, c("array_bioassay", "array_assay", "seq_bioassay", "seq_assay",
               "n_sites", "concordance", "het_agree", "call", "seq_vcf")]
write.table(res, opt$concordance_out,
            sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("==> %d array x sequencing pairs: %d MATCH, %d TENTATIVE_MATCH, %d MISMATCH, %d insufficient_sites -> %s\n",
            nrow(res), sum(res$call %in% "MATCH"),
            sum(res$call %in% "TENTATIVE_MATCH"), sum(res$call %in% "MISMATCH"),
            sum(res$call %in% "insufficient_sites"), opt$concordance_out))

# A per-array-sample summary of the table above, for reading at a glance;
# the full set of calls is in --concordance_out.
best <- do.call(rbind, lapply(split(res, res$array_bioassay), function(d) {
  # The floor has to be applied BEFORE picking the top hit, not after. A
  # sample covering one site agrees with it perfectly about a third of the
  # time, and that 1.0 outranks a genuine 60-site match -- the row would then
  # be reported as insufficient_sites and the real answer lost. Pairs below
  # the floor are set aside here; if nothing clears it, the best of them is
  # still reported, and call_pair labels it insufficient_sites.
  eligible <- d[d$n_sites >= opt$min_sites, , drop = FALSE]
  if (nrow(eligible)) d <- eligible
  d <- d[order(-d$concordance), ]
  # margin over the runner-up is what separates a real call from a coin toss,
  # so it stays; the runner-up's own score does not need its own column.
  data.frame(d[1, c("array_bioassay", "array_assay", "seq_bioassay",
                    "seq_assay", "n_sites", "concordance", "het_agree")],
             margin = if (nrow(d) > 1) {
               round(d$concordance[1] - d$concordance[2], 4)
             } else NA_real_,
             stringsAsFactors = FALSE)
}))
best <- best[order(-best$concordance), ]
rownames(best) <- NULL

# ---- 4. match or mismatch ----------------------------------------------
# Called from the numbers, not from the manifests: sample ids are not always
# supplied, and a verdict that evaporates when they are missing is no use.
#
# het_agree rather than concordance, because it is invariant to a residual
# allele flip and so is the sturdier of the two. The threshold is a heuristic
# and is an option so it can be argued with; `margin` is reported beside the
# call so a thin lead over the runner-up stays visible.
best$call <- call_pair(best$het_agree, best$n_sites)

cat(sprintf("\n==> %d MATCH, %d TENTATIVE_MATCH, %d MISMATCH, %d insufficient_sites (het_agree >= %s, at least %d shared sites)\n",
            sum(best$call %in% "MATCH"), sum(best$call %in% "TENTATIVE_MATCH"),
            sum(best$call %in% "MISMATCH"), sum(best$call %in% "insufficient_sites"),
            opt$match_at, opt$min_sites))
if (ncol(V) == 1L) {
  cat("    only one sequencing sample, so there is no runner-up and no margin:\n")
  cat("    every array sample is forced onto it and the call rests on het_agree alone.\n")
}

write.table(best, opt$best_match_out,
            sep = "\t", quote = FALSE, row.names = FALSE)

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
    ap <- pairwise(A, A)
    ap <- ap[ap$x < ap$y, , drop = FALSE]
    ap <- data.frame(
      array_bioassay_1 = ap$x,
      array_assay_1    = unname(array_assay[ap$x]),
      array_bioassay_2 = ap$y,
      array_assay_2    = unname(array_assay[ap$y]),
      n_sites          = ap$n_sites,
      concordance      = round(ap$concordance, 4),
      het_agree        = round(ap$het_agree, 4),
      stringsAsFactors = FALSE)
    ap$call <- call_pair(ap$het_agree, ap$n_sites)
    ap <- ap[order(-ap$concordance), ]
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

cat("\n==> best match per array sample\n")
print(best, row.names = FALSE, digits = 3)
cat("\nThe call is het_agree against --match_at. Read it beside the margin:\n")
cat("a MATCH with a thin lead over the runner-up means the site set is too\n")
cat("sparse to separate two candidates, not that the call is wrong.\n")
