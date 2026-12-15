#!/usr/bin/env Rscript
# Merge the per-cohort methylation identity-SNP parquets into one pair per
# array type, so a multi-cohort run needs a single --prefix instead of one per
# cohort.
#
# The preprocessing module writes a parquet pair per cohort and array type:
#
#   <prefix>-<array>-methyl-snps.parquet          betas
#   <prefix>-<array>-methyl-snp-p-values.parquet  detection p-values
#
# Both are ProbeID x sample, and every cohort run on the same array type
# carries the same rs probes, so merging cohorts is a join on ProbeID and a
# widening by sample. The array types are NOT merged into each other: the
# probe sets differ (EPICv2 names its probes rs10796216_BC11, and 450k and
# EPICv1 do not share a full panel), and 02 reads the chemistry per array
# type. One pair per array type is the furthest this can go without losing
# the platform a probe was measured on.
#
# Output is written as <out_prefix>-<array>-methyl-snp{s,-p-values}.parquet
# beside the inputs, which 02 then reads with --prefix <out_prefix>. The
# per-cohort files are left in place.
#
#   Rscript scripts/combine-methyl-snp-parquets.R [options]   (in the container)
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(purrr)
  library(arrow)
})

option_list <- list(
  make_option("--snp_dir", type = "character",
              default = "data/methylation-snps",
              help = "Directory holding the per-cohort parquets [%default]"),
  make_option("--prefix", type = "character", default = NULL,
              help = paste("Cohort prefix to merge. Repeatable, and a comma-",
                           "separated list is accepted. Default: every prefix",
                           "found in --snp_dir")),
  make_option("--out_dir", type = "character", default = NULL,
              help = "Where to write the merged pairs [--snp_dir]"),
  make_option("--out_prefix", type = "character", default = "combined",
              help = "Prefix for the merged files [%default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

# optparse has no "append" action, so a repeated --prefix would silently keep
# only the last one -- and merging one cohort while believing you merged two
# is exactly the mistake this script exists to avoid. The flag is therefore
# read straight from the command line, and a comma-separated list works too.
cli_prefixes <- local({
  a <- commandArgs(trailingOnly = TRUE)
  vals <- c(sub("^--prefix=", "", grep("^--prefix=", a, value = TRUE)),
            a[which(a == "--prefix") + 1L])
  vals <- unlist(strsplit(vals[!is.na(vals)], ",", fixed = TRUE))
  unique(trimws(vals[nzchar(vals)]))
})
opt$prefix <- if (length(cli_prefixes)) cli_prefixes else NULL

if (!dir.exists(opt$snp_dir)) stop("--snp_dir does not exist: ", opt$snp_dir)
out_dir <- if (is.null(opt$out_dir)) opt$snp_dir else opt$out_dir
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

array_names <- c(
  EPICv1 = "IlluminaHumanMethylationEPIC",
  EPICv2 = "IlluminaHumanMethylationEPICv2",
  `450k` = "IlluminaHumanMethylation450k"
)
# The two halves of a pair, and the suffix each is named by.
value_files <- c(betas = "methyl-snps", `detection p-values` = "methyl-snp-p-values")

beta_files <- list.files(opt$snp_dir, pattern = "-methyl-snps\\.parquet$")

# A prefix is whatever precedes a known array name, so a cohort called
# e.g. rna-test survives the hyphens in its own name.
prefix_of <- function(files, array_name) {
  sub(paste0("-", array_name, "-methyl-snps\\.parquet$"), "", files)
}
if (is.null(opt$prefix)) {
  prefixes <- unique(unlist(lapply(unname(array_names), function(a) {
    prefix_of(grep(paste0("-", a, "-methyl-snps\\.parquet$"), beta_files, value = TRUE), a)
  })))
  prefixes <- sort(setdiff(prefixes, opt$out_prefix))
  if (length(prefixes) == 0L) stop("No *-methyl-snps.parquet in ", opt$snp_dir)
  message("==> prefixes found: ", paste(prefixes, collapse = ", "))
} else {
  prefixes <- opt$prefix
}

read_pair_half <- function(prefix, array_name, suffix) {
  path <- file.path(opt$snp_dir,
                    paste0(prefix, "-", array_name, "-", suffix, ".parquet"))
  if (!file.exists(path)) return(NULL)
  values <- read_parquet(path)
  if (!"ProbeID" %in% names(values) || ncol(values) < 2L) {
    stop("Expected ProbeID and at least one sample column in ", basename(path))
  }
  if (anyDuplicated(values$ProbeID)) stop("Duplicate ProbeID in ", basename(path))
  attr(values, "source") <- basename(path)
  values
}

# full_join rather than inner_join: a cohort missing a probe should show as NA
# for its samples, not drop the probe for every other cohort. Reported either
# way, since within one array type the panels are expected to be identical.
merge_half <- function(parts) {
  probe_sets <- lapply(parts, function(x) sort(x$ProbeID))
  if (length(unique(probe_sets)) > 1L) {
    warning("Probe sets differ between ", paste(vapply(parts, attr, "", "source"),
                                                collapse = ", "),
            "; merged as a union, with NA where a cohort lacks the probe.",
            call. = FALSE)
  }
  merged <- reduce(parts, full_join, by = "ProbeID")
  samples <- setdiff(names(merged), "ProbeID")
  dups <- unique(samples[duplicated(samples)])
  if (length(dups) > 0L) {
    stop("The same sample ID appears in more than one cohort: ",
         paste(dups, collapse = ", "),
         ". Merging would make it two columns scored as two samples; ",
         "drop or rename the duplicate before merging.")
  }
  arrange(merged, ProbeID)
}

written <- character()
for (i in seq_along(array_names)) {
  array_type <- names(array_names)[i]
  array_name <- unname(array_names)[i]

  halves <- lapply(value_files, function(suffix) {
    parts <- compact(lapply(prefixes, read_pair_half, array_name, suffix))
    if (length(parts) == 0L) NULL else parts
  })
  if (is.null(halves$betas)) next

  # 02 refuses to run on betas without their p-values, so a pair that would
  # come out half-merged is a failure here, not a surprise two steps later.
  if (length(halves[["detection p-values"]]) != length(halves$betas)) {
    stop(array_name, ": ", length(halves$betas), " beta file(s) but ",
         length(halves[["detection p-values"]]),
         " p-value file(s). Every cohort needs both halves of the pair.")
  }

  merged <- lapply(halves, merge_half)
  beta_samples <- setdiff(names(merged$betas), "ProbeID")
  detp_samples <- setdiff(names(merged[["detection p-values"]]), "ProbeID")
  if (!setequal(beta_samples, detp_samples)) {
    stop(array_name, ": betas and p-values cover different samples (",
         paste(symdiff <- union(setdiff(beta_samples, detp_samples),
                                setdiff(detp_samples, beta_samples)),
               collapse = ", "), ")")
  }

  for (j in seq_along(value_files)) {
    out <- file.path(out_dir, paste0(opt$out_prefix, "-", array_name, "-",
                                     value_files[j], ".parquet"))
    write_parquet(merged[[j]], out)
    written <- c(written, out)
  }
  message("==> ", array_type, " (", array_name, "): ",
          length(halves$betas), " cohort(s), ", nrow(merged$betas), " probes, ",
          length(beta_samples), " samples")
}

if (length(written) == 0L) {
  stop("Nothing merged: no ", paste(prefixes, collapse = "/"),
       " parquets in ", opt$snp_dir)
}
message("\nwrote:\n  ", paste(written, collapse = "\n  "))
message("\nRun 02 (or 00) on these with --prefix ", opt$out_prefix)
