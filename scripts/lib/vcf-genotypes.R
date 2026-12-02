# Shared readers for the two sides of the identity check.
#
# Sourced by 02-methyl-snps-to-vcf.R and 03-compare-vcfs.R so that both read a
# VCF the same way; nothing here is a pipeline step on its own.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# Dosage of the ALT allele, or NA for anything not a diploid biallelic call.
gt2dose <- function(g) {
  g <- gsub("|", "/", g, fixed = TRUE)
  ifelse(g == "0/0", 0L,
         ifelse(g %in% c("0/1", "1/0"), 1L,
                ifelse(g == "1/1", 2L, NA_integer_)))
}

# A 4- or 6-column BED of SNP sites. Column 3 is the 1-based position, column
# 4 the rsID; 5 and 6, where present, are the reference and alternate alleles.
read_sites_bed <- function(path) {
  if (!file.exists(path)) stop("missing sites BED: ", path)
  bed <- utils::read.delim(path, header = FALSE, stringsAsFactors = FALSE,
                           comment.char = "#")
  if (ncol(bed) < 4L) {
    stop(path, " has ", ncol(bed), " columns; need at least 4 (chrom, start, end, rsid)")
  }
  out <- tibble(rsid = as.character(bed[[4]]),
                chrom = as.character(bed[[1]]),
                pos = as.integer(bed[[3]]),
                bed_ref = if (ncol(bed) >= 5L) as.character(bed[[5]]) else NA_character_,
                bed_alt = if (ncol(bed) >= 6L) as.character(bed[[6]]) else NA_character_)
  if (anyDuplicated(out$rsid)) {
    dup <- unique(out$rsid[duplicated(out$rsid)])
    stop("duplicate rsIDs in ", path, ": ", paste(head(dup, 5), collapse = ", "))
  }
  out
}

# Write the subset of a sites table that the arrays actually measured, as a
# BED bcftools can take. The .bed suffix is not decoration: bcftools reads a
# region file without one as 1-based, which shifts every site by a base.
write_sites_bed <- function(sites, path) {
  if (!grepl("\\.bed$", path)) stop("sites BED must end in .bed: ", path)
  sites %>%
    arrange(match(sub("^chr", "", chrom), c(as.character(1:22), "X", "Y", "M")), pos) %>%
    transmute(chrom, start = pos - 1L, end = pos, rsid,
              ref = ifelse(is.na(bed_ref), ".", bed_ref),
              alt = ifelse(is.na(bed_alt), ".", bed_alt)) %>%
    utils::write.table(path, sep = "\t", quote = FALSE,
                       row.names = FALSE, col.names = FALSE)
  path
}

vcf_paths <- function(vcf_dir) {
  p <- c(Sys.glob(file.path(vcf_dir, "*.vcf.gz")),
         Sys.glob(file.path(vcf_dir, "*.vcf")))
  if (!length(p)) return(p)
  # Most samples are present both plain and bgzipped. Take the newer of the
  # pair rather than a fixed preference: recalling a sample against a wider
  # panel writes a new .vcf beside a stale .vcf.gz, and silently reading the
  # stale one would drop exactly the sites the recall was for.
  base <- sub("\\.gz$", "", basename(p))
  mtime <- file.mtime(p)
  keep <- vapply(split(seq_along(p), base), function(i) i[which.max(mtime[i])],
                 integer(1))
  # Worth saying out loud only when the plain file won, since that is the
  # recalled one and the .gz beside it is now stale.
  recalled <- keep[!grepl("\\.gz$", p[keep]) &
                     vapply(names(keep), function(b) sum(base == b) > 1L, logical(1))]
  for (i in recalled) {
    message("    note: using the newer plain ", basename(p[i]),
            " over the .vcf.gz beside it")
  }
  unname(p[keep])
}

# Genotypes from every sequencing VCF in a directory, restricted to the sites
# in a BED. One row per record per sample.
#
# -R needs an index; -T streams, which is fine at the size of these files.
# AD rather than DP because `bcftools call -c` writes no FORMAT/DP.
read_seq_genotypes <- function(vcf_dir, sites_bed) {
  if (nchar(Sys.which("bcftools")) == 0L) {
    stop("bcftools not found -- run this from inside the project container")
  }
  paths <- vcf_paths(vcf_dir)
  if (!length(paths)) {
    stop("no VCFs in ", vcf_dir, " -- run scripts/data/download_vcfs.sh")
  }
  # Escapes are left for bcftools to expand, not R.
  fmt <- "[%CHROM\\t%POS\\t%REF\\t%ALT\\t%SAMPLE\\t%GT\\t%AD\\n]"
  rows <- lapply(paths, function(v) {
    sel <- if (grepl("\\.gz$", v) && file.exists(paste0(v, ".tbi"))) {
      c("-R", sites_bed)
    } else {
      c("-T", sites_bed)
    }
    txt <- suppressWarnings(
      system2("bcftools", c("query", sel, "-f", shQuote(fmt), shQuote(v)),
              stdout = TRUE, stderr = FALSE))
    if (!length(txt)) {
      message("    ", basename(v), ": no records at these sites")
      return(NULL)
    }
    f <- utils::read.delim(text = paste(txt, collapse = "\n"), header = FALSE,
                           stringsAsFactors = FALSE, quote = "")
    base <- sub("\\.vcf$", "", sub("\\.gz$", "", basename(v)))
    message("    ", base, ": ", nrow(f), " records")
    tibble(file = base, chrom = as.character(f[[1]]), pos = as.integer(f[[2]]),
           ref = as.character(f[[3]]), alt = as.character(f[[4]]),
           sample = as.character(f[[5]]), gt = as.character(f[[6]]),
           ad = as.character(f[[7]]))
  })
  out <- bind_rows(rows)
  if (!nrow(out)) stop("no VCF records at any of the sites in ", sites_bed)
  out %>%
    mutate(dose = gt2dose(gt),
           depth = vapply(strsplit(ad, ",", fixed = TRUE), function(x) {
             n <- suppressWarnings(as.integer(x))
             if (all(is.na(n))) NA_integer_ else sum(n, na.rm = TRUE)
           }, integer(1)))
}

# Attach rsIDs to sequencing records by position, and drop records at
# positions the array does not measure.
label_seq_sites <- function(seq_gt, sites) {
  seq_gt %>%
    inner_join(select(sites, rsid, chrom, pos), by = c("chrom", "pos"))
}

# One of the array VCFs written by 02, back into a tidy table.
read_array_vcf <- function(path) {
  lines <- readLines(path, warn = FALSE)
  head_i <- grep("^#CHROM", lines)
  if (length(head_i) != 1L) stop("no single #CHROM line in ", basename(path))
  cols <- strsplit(sub("^#", "", lines[head_i]), "\t", fixed = TRUE)[[1]]
  body <- lines[-seq_len(head_i)]
  body <- body[nzchar(body)]
  if (!length(body)) stop("no records in ", basename(path))
  tab <- setNames(as.data.frame(do.call(rbind, strsplit(body, "\t", fixed = TRUE)),
                                stringsAsFactors = FALSE), cols)
  samples <- setdiff(cols, c("CHROM", "POS", "ID", "REF", "ALT", "QUAL",
                             "FILTER", "INFO", "FORMAT"))
  if (!length(samples)) stop("no sample columns in ", basename(path))
  fmt <- unique(tab$FORMAT)
  if (length(fmt) != 1L) stop("mixed FORMAT strings in ", basename(path))
  keys <- strsplit(fmt, ":", fixed = TRUE)[[1]]
  sub_field <- function(x, key) {
    i <- match(key, keys)
    if (is.na(i)) return(rep(NA_character_, length(x)))
    vapply(strsplit(x, ":", fixed = TRUE),
           function(p) if (length(p) >= i) p[i] else NA_character_, character(1))
  }
  array_type <- sub("-methyl-snp-genotypes\\.hg38\\.vcf$", "", basename(path))
  tab %>%
    select(all_of(c("CHROM", "POS", "ID", "REF", "ALT", samples))) %>%
    pivot_longer(all_of(samples), names_to = "sample", values_to = "cell") %>%
    transmute(array_type = array_type,
              rsid = ID, chrom = CHROM, pos = as.integer(POS),
              ref = REF, alt = ALT, sample,
              gt = sub_field(cell, "GT"),
              beta = suppressWarnings(as.numeric(sub_field(cell, "BT"))),
              detp = suppressWarnings(as.numeric(sub_field(cell, "DETP")))) %>%
    mutate(dose = gt2dose(gt))
}

read_array_vcfs <- function(dir) {
  paths <- list.files(dir, "-methyl-snp-genotypes\\.hg38\\.vcf$", full.names = TRUE)
  if (!length(paths)) {
    stop("no *-methyl-snp-genotypes.hg38.vcf in ", dir,
         " -- run 02-methyl-snps-to-vcf.R first")
  }
  bind_rows(lapply(paths, function(p) {
    message("    ", basename(p))
    read_array_vcf(p)
  }))
}
