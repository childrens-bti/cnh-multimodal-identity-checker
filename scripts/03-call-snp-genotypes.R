#!/usr/bin/env Rscript
# Array SNP betas -> genotype dosages (0/1/2), via ewastools' mixture model
# with fixed cutoffs as a fallback/cross-check. Also emits a genotype VCF.
#
# Input is the identity-SNP parquet pair written by the methylation
# preprocessing tool (01-preprocess-illumina-arrays.R):
#   <base>-<dataset>-methyl-snps.parquet          getSnpBeta(), probe in col 1
#   <base>-<dataset>-methyl-snp-p-values.parquet  detection p-values
#
#   Rscript scripts/03-call-snp-genotypes.R --betas <snps.parquet> \
#                                           [--detp <snp-p-values.parquet>]
#
# Out: outputs/array_genotypes.tsv, outputs/array_genotypes.vcf,
#      outputs/rs_probe_ids.txt
suppressPackageStartupMessages({ library(arrow) })

argv <- commandArgs(TRUE)
getopt <- function(flag, default = NA_character_) {
  i <- match(flag, argv)
  if (is.na(i) || i == length(argv)) default else argv[i + 1]
}
beta_file <- getopt("--betas", Sys.getenv("SNP_BETAS", unset = NA_character_))
detp_file <- getopt("--detp",  Sys.getenv("SNP_DETP",  unset = NA_character_))

if (is.na(beta_file)) {
  cand <- Sys.glob(c("inputs/methyl/*methyl-snps.parquet",
                     "inputs/*methyl-snps.parquet",
                     "outputs/*methyl-snps.parquet"))
  if (!length(cand)) stop("need --betas <*-methyl-snps.parquet> from the ",
                          "methylation preprocessing tool")
  beta_file <- cand[1]
}
if (is.na(detp_file)) {
  cand <- sub("methyl-snps\\.parquet$", "methyl-snp-p-values.parquet", beta_file)
  detp_file <- if (file.exists(cand)) cand else NA_character_
}
cat("==> betas:", beta_file, "\n")
cat("==> detP :", ifelse(is.na(detp_file), "(none)", detp_file), "\n")

dir.create("outputs", showWarnings = FALSE)
beta <- as.data.frame(read_parquet(beta_file))
pcol <- colnames(beta)[1]                       # probe id is the first column
rownames(beta) <- beta[[pcol]]
B <- as.matrix(beta[, setdiff(colnames(beta), pcol), drop = FALSE])
storage.mode(B) <- "numeric"
B <- B[grepl("^rs", rownames(B)), , drop = FALSE]
cat("==>", nrow(B), "identity SNP probes x", ncol(B), "samples\n")
writeLines(rownames(B), "outputs/rs_probe_ids.txt")

# ewastools::call_genotypes fits a mixture over the three clusters rather than
# assuming where the boundaries fall, which matters for probes with shifted
# intensity. Fall back to fixed cutoffs if it is unavailable.
geno <- NULL
if (requireNamespace("ewastools", quietly = TRUE)) {
  ok <- try({
    g <- ewastools::call_genotypes(B, learn = FALSE)
    matrix(as.integer(round(ewastools::genotypes(g))), nrow(B), ncol(B),
           dimnames = dimnames(B))
  }, silent = TRUE)
  if (!inherits(ok, "try-error")) { geno <- ok; cat("==> genotypes via ewastools\n") }
}
if (is.null(geno)) {
  cat("==> genotypes via fixed beta cutoffs\n")
  geno <- matrix(NA_integer_, nrow(B), ncol(B), dimnames = dimnames(B))
  geno[B < 0.20] <- 0L; geno[B > 0.80] <- 2L
  geno[B >= 0.35 & B <= 0.65] <- 1L
}

# Drop calls on probes that failed detection.
if (!is.na(detp_file) && file.exists(detp_file)) {
  dp <- as.data.frame(read_parquet(detp_file))
  dcol <- colnames(dp)[1]
  rownames(dp) <- dp[[dcol]]
  P <- as.matrix(dp[, setdiff(colnames(dp), dcol), drop = FALSE])
  storage.mode(P) <- "numeric"
  common <- intersect(rownames(geno), rownames(P))
  bad <- P[common, colnames(geno), drop = FALSE] > 0.01
  geno[common, ][bad] <- NA_integer_
  cat("==> masked", sum(bad, na.rm = TRUE), "calls on failed probes\n")
}
cat(sprintf("==> called %d/%d (%.1f%%)\n", sum(!is.na(geno)), length(geno),
            100 * mean(!is.na(geno))))

write.table(data.frame(probe = rownames(geno), geno, check.names = FALSE),
            "outputs/array_genotypes.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- genotype VCF -------------------------------------------------------
# Emitted for downstream tools that want a VCF. NOTE: with only 59 sites this
# will NOT work with NGSCheckMate or somalier -- both match on fixed panels
# that share zero sites with the array probes. See 00-run-identity-check.sh.
if (file.exists("outputs/rs_positions_hg38.tsv")) {
  pos <- read.delim("outputs/rs_positions_hg38.tsv")
  pos <- pos[match(rownames(geno), pos$rsid), ]
  keep <- !is.na(pos$chrom)
  samples <- colnames(geno)
  gt <- c("0/0", "0/1", "1/1")
  con <- file("outputs/array_genotypes.vcf", "w")
  writeLines(c("##fileformat=VCFv4.2",
               "##source=03-call-snp-genotypes.R",
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
               paste(c("#CHROM","POS","ID","REF","ALT","QUAL","FILTER","INFO","FORMAT",
                       samples), collapse = "\t")), con)
  for (i in which(keep)) {
    al <- strsplit(as.character(pos$alleles[i]), "/")[[1]]
    ref <- ifelse(length(al) >= 1, al[1], "N")
    alt <- ifelse(length(al) >= 2, al[2], "N")
    calls <- ifelse(is.na(geno[i, ]), "./.", gt[geno[i, ] + 1])
    writeLines(paste(c(pos$chrom[i], pos$pos[i], rownames(geno)[i], ref, alt,
                       ".", ".", ".", "GT", calls), collapse = "\t"), con)
  }
  close(con)
  cat("==> wrote outputs/array_genotypes.vcf (", sum(keep), "sites )\n")
}
cat("==> wrote outputs/array_genotypes.tsv\n")
