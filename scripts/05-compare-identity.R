#!/usr/bin/env Rscript
# Concordance between array genotypes and sequencing genotypes.
#
# Primary metric is omicsPrint::alleleSharing, which is built for genotype
# concordance across omics data types. A simple per-pair concordance and an
# orientation-free heterozygosity agreement are reported alongside, because
# with only 59 sites it is worth seeing all three agree before believing a call.
#
# Allele orientation: the array's beta direction does not encode which allele
# is REF in the VCF. Orientation is resolved per site by comparing mean dosage
# across platforms; het_agree (het vs hom) is invariant to flips and is the
# metric to trust when the two disagree.
suppressPackageStartupMessages({ library(arrow) })
args <- commandArgs(TRUE)
assume_homref <- !("--no-assume-homref" %in% args)

A <- read.delim("outputs/array_genotypes.tsv", check.names = FALSE)
rownames(A) <- A$probe
A <- as.matrix(A[, setdiff(colnames(A), "probe"), drop = FALSE])
storage.mode(A) <- "integer"

vcf <- read.delim("outputs/vcf_snp_genotypes.tsv", check.names = FALSE)
vcf <- vcf[vcf$rsid != ".", , drop = FALSE]
if (!nrow(vcf)) stop("no VCF records at array sites -- nothing to compare")

gt2dose <- function(g) {
  g <- gsub("|", "/", g, fixed = TRUE)
  ifelse(g == "0/0", 0L, ifelse(g %in% c("0/1","1/0"), 1L, ifelse(g == "1/1", 2L, NA_integer_)))
}
vcf$dose <- gt2dose(vcf$GT)
files <- sort(unique(vcf$file))
sites <- intersect(rownames(A), unique(vcf$rsid))
if (!length(sites)) stop("zero shared sites between array and VCFs")

V <- matrix(NA_integer_, length(sites), length(files), dimnames = list(sites, files))
for (i in seq_len(nrow(vcf)))
  if (vcf$rsid[i] %in% sites) V[vcf$rsid[i], vcf$file[i]] <- vcf$dose[i]

# Coverage before any hom-ref filling -- this is how you tell whether a sample
# genuinely matched at reference or was simply never covered.
cov <- colSums(!is.na(V))
cat("==> sites observed per sequencing sample (of", length(sites), "):\n")
print(sort(cov))
if (assume_homref) {
  cat("==> filling unobserved sites as hom-ref (--no-assume-homref to disable).\n")
  cat("    Defensible for WGS; NOT for WXS/RNA-Seq, where absence usually\n")
  cat("    means no coverage and this will manufacture agreement.\n")
  V[is.na(V)] <- 0L
}

A <- A[sites, , drop = FALSE]
cat(sprintf("==> %d shared sites | %d arrays | %d sequencing samples\n",
            length(sites), ncol(A), ncol(V)))
if (length(sites) < 20) cat("!!! few shared sites -- treat results as indicative only\n")

mA <- rowMeans(A, na.rm = TRUE); mV <- rowMeans(V, na.rm = TRUE)
flip <- !is.na(mA) & !is.na(mV) & ((mA > 1) != (mV > 1))
cat(sprintf("==> flipped %d/%d sites for allele orientation\n", sum(flip), length(flip)))
Af <- A; Af[flip, ] <- 2L - Af[flip, ]

res <- expand.grid(array = colnames(A), vcf = colnames(V), stringsAsFactors = FALSE)
res$n_sites <- res$concordance <- res$het_agree <- NA_real_
for (k in seq_len(nrow(res))) {
  a <- Af[, res$array[k]]; v <- V[, res$vcf[k]]
  ok <- !is.na(a) & !is.na(v); res$n_sites[k] <- sum(ok)
  if (sum(ok)) {
    res$concordance[k] <- mean(a[ok] == v[ok])
    res$het_agree[k]   <- mean((a[ok] == 1) == (v[ok] == 1))
  }
}
res <- res[order(-res$concordance), ]
write.table(res, "outputs/identity_concordance.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

best <- do.call(rbind, lapply(split(res, res$array), function(d) {
  d <- d[order(-d$concordance), ]
  data.frame(array = d$array[1], best_vcf = d$vcf[1], concordance = d$concordance[1],
             het_agree = d$het_agree[1], n_sites = d$n_sites[1],
             runner_up = if (nrow(d) > 1) d$concordance[2] else NA_real_,
             margin = if (nrow(d) > 1) d$concordance[1] - d$concordance[2] else NA_real_)
}))
best <- best[order(-best$concordance), ]
write.table(best, "outputs/identity_best_match.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# omicsPrint cross-check on the same matrices.
if (requireNamespace("omicsPrint", quietly = TRUE)) {
  r <- try({
    rel <- omicsPrint::alleleSharing(Af, V, verbose = FALSE)
    write.table(rel, "outputs/omicsprint_allelesharing.tsv",
                sep = "\t", quote = FALSE, row.names = FALSE)
    "ok"
  }, silent = TRUE)
  cat(if (inherits(r, "try-error"))
        paste("==> omicsPrint cross-check skipped:", conditionMessage(attr(r, "condition")), "\n")
      else "==> wrote outputs/omicsprint_allelesharing.tsv\n")
}

cat("\n==> best match per array sample\n")
print(best, row.names = FALSE, digits = 3)
cat("\nA confident call needs high concordance AND a clear margin over the\n")
cat("runner-up. A small margin means the site set is too thin to decide.\n")
