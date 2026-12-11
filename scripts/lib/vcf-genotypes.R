# Shared readers for the two sides of the identity check.
#
# Sourced by 02-methyl-snps-to-vcf.R and 03-compare-vcfs.R so that both read a
# VCF the same way; nothing here is a pipeline step on its own.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# Dosage of the ALT allele.
#   0/0, 0/1, 1/1                diploid biallelic      -> 0, 1, 2
#   0, 1                         haploid (a chrX call   -> 0, 2
#                                from a VCF called with
#                                --ploidy)
#   ./., ., 1/2, 2/2, anything   not callable against a -> NA
#   else                         single ALT
#
# The haploid branch matters: 8 of the 65 panel sites are on chrX, the cohort
# VCFs may have been called with a ploidy file, and the array reads a
# hemizygote as a homozygote -- so 1 is the same evidence as 1/1 here. Without
# this branch those sites go NA for exactly the male samples, silently.
#
# NA means "this record does not tell us the genotype", which is NOT the same
# as "this sample has no record here"; 03 keeps the two apart.
gt2dose <- function(g) {
  g <- gsub("|", "/", g, fixed = TRUE)
  ifelse(g == "0/0", 0L,
         ifelse(g %in% c("0/1", "1/0"), 1L,
                ifelse(g == "1/1", 2L,
                       ifelse(g == "0", 0L,
                              ifelse(g == "1", 2L, NA_integer_)))))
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

# Every VCF in the directory, with no de-duplication: most samples are present
# both plain and bgzipped, and which of the pair to believe is decided on
# content in read_seq_genotypes, not here.
vcf_paths <- function(vcf_dir) {
  c(Sys.glob(file.path(vcf_dir, "*.vcf.gz")),
    Sys.glob(file.path(vcf_dir, "*.vcf")))
}

# The sample name a VCF contributes to the comparison, without its suffixes.
vcf_base <- function(path) sub("\\.vcf$", "", sub("\\.gz$", "", basename(path)))

# The bioassay a VCF belongs to, or NA where the name does not carry one. The
# same id arrives under several names -- BA_X.bcf.called.vcf from 01 beside the
# CAVATICA BA_X.vcf.gz -- and 03 keys its output on the id, not the file name,
# so two files for one id would become two rows for one sample. [A-Za-z0-9]
# rather than [^_] so the suffixes are not swallowed into the id.
#
# B[AS]_ rather than BA_: Kids First names a sample by its biospecimen id
# (BS_...), and with only BA_ recognised those files get no id at all --
# duplicates for one sample stop collapsing and seq_bioassay falls back to the
# file name, which no longer joins to the histologies.
vcf_bioassay <- function(base) {
  ifelse(grepl("^B[AS]_[A-Za-z0-9]+", base),
         sub("^(B[AS]_[A-Za-z0-9]+).*$", "\\1", base), NA_character_)
}

# bcftools, with its exit status and its complaint both kept. system2(stderr =
# FALSE) throws away the one thing that distinguishes "this file has no
# records at these sites" from "bcftools could not open this file at all",
# and those two must never look alike here.
bcftools_run <- function(args) {
  err <- tempfile(fileext = ".err")
  on.exit(unlink(err), add = TRUE)
  txt <- suppressWarnings(system2("bcftools", args, stdout = TRUE, stderr = err))
  status <- attr(txt, "status")
  msg <- if (file.exists(err)) readLines(err, warn = FALSE) else character(0)
  list(txt = as.character(txt),
       status = if (is.null(status)) 0L else as.integer(status),
       stderr = msg)
}

bcftools_failure <- function(path, r) {
  detail <- utils::head(r$stderr[nzchar(trimws(r$stderr))], 2)
  paste0("  ", basename(path), ": bcftools exited ", r$status,
         if (length(detail)) paste0(" -- ", paste(detail, collapse = "; ")) else "")
}

# One entry per bioassay, where the file names alone cannot tell that two
# files are the same sample.
#
# The .vcf/.gz pass in read_seq_genotypes only catches files whose names match
# apart from .gz. A bioassay can also arrive under two genuinely different
# names -- the VCF 01 writes (BA_X_<date>.bcf.called.vcf) beside the CAVATICA
# NGSCheckMate VCF for the same sample, whose date differs -- and 03 keys its
# rows on the bioassay id, not the file name. Scored separately they become
# two columns for one sample: two rows per array sample in the output, and
# where both clear the site floor the sample ties with itself and `margin`
# collapses to 0 on a correct call.
#
# The rule is the newest file, and it is always logged: a resequenced sample
# called against the same panel is the common case, and there the newer file
# is the one meant whether or not it carries more of the panel. The panel
# record count is the tie-break, for files sharing a date or carrying none. A
# multi-sample file is never folded away -- the other samples in it would go
# with it -- so those are reported and left alone.
#
# "Newer" is read from the _YYYYMMDD stamp these filenames carry, not from
# file.mtime: mtime is when the file was downloaded or checked out, which says
# nothing about when the sample was called, and a fresh clone resets it on
# every file at once. mtime is kept only as a last resort, for a pair where
# neither name carries a date.
#
# Takes and returns the read_seq_genotypes entry list: path, base, samples,
# gt, n.

# The _YYYYMMDD in e.g. BA_P5G8YSWE_20250627.bcf.called.vcf, as a number.
# NA when the name carries no such stamp, which sorts last.
vcf_file_date <- function(paths) {
  m <- regmatches(basename(paths),
                  regexpr("_(19|20)[0-9]{6}(?![0-9])", basename(paths),
                          perl = TRUE))
  out <- rep(NA_real_, length(paths))
  has <- vapply(regexpr("_(19|20)[0-9]{6}(?![0-9])", basename(paths),
                        perl = TRUE), function(i) i > 0L, logical(1))
  out[has] <- as.numeric(sub("^_", "", m))
  out
}
dedupe_by_bioassay <- function(kept) {
  if (length(kept) < 2L) return(kept)
  ba <- vapply(kept, function(e) vcf_bioassay(e$base), character(1))
  multi <- vapply(kept, function(e) length(e$samples) > 1L, logical(1))
  groups <- split(seq_along(kept), ba)           # NA ids drop out here
  groups <- groups[vapply(groups, length, integer(1)) > 1L]
  drop <- integer(0)
  for (id in names(groups)) {
    ix <- groups[[id]]
    paths <- vapply(kept[ix], function(e) e$path, character(1))
    n <- vapply(kept[ix], function(e) e$n, integer(1))
    message("    !! ", id, ": ", length(ix), " VCFs map to this bioassay -- ",
            paste0(basename(paths), " (", n, " records)", collapse = ", "))
    if (any(multi[ix])) {
      message("       one or more declare several samples, so all are kept; ",
              "this bioassay will appear more than once in the output. Remove ",
              "the stale file to score it once.")
      next
    }
    # -Inf rather than NA for an undated name: na.last would send it to the
    # end whatever the other keys said, which would hand the choice to a
    # one-record file just because it carries a date.
    dt <- vcf_file_date(paths)
    dt[is.na(dt)] <- -Inf
    best <- ix[order(-dt, -n, -as.numeric(file.mtime(paths)))][1]
    message("       scoring ", id, " from ", basename(kept[[best]]$path), " (",
            kept[[best]]$n, " records); ignoring ",
            paste(basename(vapply(kept[setdiff(ix, best)], function(e) e$path,
                                  character(1))), collapse = ", "))
    drop <- c(drop, setdiff(ix, best))
  }
  if (length(drop)) kept[-drop] else kept
}

# Genotypes from every sequencing VCF in a directory, restricted to the sites
# in a BED, together with an inventory of every sample those VCFs declare.
#
# The inventory is the point. A sequencing sample that never reaches the
# comparison is worse than one that compares badly: it leaves a blank where a
# verdict should be, and a blank reads as "not submitted" rather than "never
# checked". So this returns one row per declared sample whatever happens, with
# n_records = 0 where the file held nothing at these sites, and refuses to
# return at all if bcftools could not read a file.
#
# Returns list(genotypes, samples):
#   genotypes  one row per record per sample, with dose and depth
#   samples    file, sample, key, n_records -- every sample in every VCF
#
# -R needs an index; -T streams, which is fine at the size of these files.
# AD rather than DP because `bcftools call -c` writes no FORMAT/DP.
#
# INDELS ARE DROPPED. This panel is 65 SNVs, and an indel record at one of
# those positions is never the genotype wanted -- but it is read as one. A
# VCF called without `mpileup -I` carries a second record wherever mpileup
# saw an indel candidate, and `call -c` writes that record even where it
# calls no indel: REF with ALT ".", GT 0/0. At a panel position that reads as
# a hom-ref SNV call, and being the later record it replaced the real
# genotype in the matrix. A called indel (ALT "TAG") was dropped for its
# alleles, but took its site with it. Both are dropped here instead, by the
# INFO/INDEL flag where the header declares it and by allele shape either
# way, and a position still left with two records for one sample stops the
# run rather than letting record order decide a genotype.
read_seq_genotypes <- function(vcf_dir, sites_bed) {
  if (nchar(Sys.which("bcftools")) == 0L) {
    stop("bcftools not found -- run this from inside the project container")
  }
  paths <- vcf_paths(vcf_dir)
  if (!length(paths)) {
    stop("no VCFs in ", vcf_dir, " -- call the CRAMs first with ",
         "scripts/00-run-identity-check.sh (which runs 01-call-seq-vcf.sh ",
         "per CRAM), or point --seq_vcf_dir at a directory that holds them")
  }
  # Escapes are left for bcftools to expand, not R.
  #
  # AD is asked for only where the header declares it. bcftools treats an
  # undeclared FORMAT tag in -f as a fatal error, not a blank, so a single
  # %AD would fail every cohort VCF called before AD was emitted -- turning
  # "this sample has no depth to filter on", which --min-depth is built to
  # tolerate, into "this sample could not be read at all".
  # INFO/INDEL is asked for on the same terms: mpileup declares it, but a VCF
  # from another caller may not, and an undeclared tag in -f is fatal.
  query_format <- function(ad, indel) {
    paste0("[%CHROM\\t%POS\\t%REF\\t%ALT\\t%SAMPLE\\t%GT\\t",
           if (ad) "%AD" else ".", "\\t",
           if (indel) "%INFO/INDEL" else ".", "\\n]")
  }
  declares <- function(path, pattern) {
    h <- bcftools_run(c("view", "-h", shQuote(path)))
    h$status == 0L && any(grepl(pattern, h$txt))
  }
  has_ad <- function(path) declares(path, "^##FORMAT=<ID=AD[,>]")
  has_indel_flag <- function(path) declares(path, "^##INFO=<ID=INDEL[,>]")

  # A record this panel can be read from: one reference base against named
  # alleles that are each one base. "." and the <*>/<NON_REF> placeholders
  # are not alleles, and a record carrying only those is still a SNV record
  # -- that is what an uncalled site looks like under `call -c`.
  is_snv <- function(ref, alt) {
    named <- strsplit(ifelse(is.na(alt), ".", alt), ",", fixed = TRUE)
    !is.na(ref) & nchar(ref) == 1L &
      vapply(named, function(x) {
        x <- x[!x %in% c(".", "<*>", "<NON_REF>", "")]
        !length(x) || all(nchar(x) == 1L)
      }, logical(1))
  }
  failed <- character(0)
  n_no_ad <- 0L
  n_indel <- 0L
  read_one <- vector("list", length(paths))
  for (i in seq_along(paths)) {
    v <- paths[i]
    indexed <- grepl("\\.gz$", v) &&
      (file.exists(paste0(v, ".tbi")) || file.exists(paste0(v, ".csi")))
    sel <- if (indexed) c("-R", sites_bed) else c("-T", sites_bed)
    hdr <- bcftools_run(c("query", "-l", shQuote(v)))
    if (hdr$status != 0L) {
      failed <- c(failed, bcftools_failure(v, hdr))
      next
    }
    samples <- trimws(hdr$txt)
    samples <- samples[nzchar(samples)]
    if (!length(samples)) {
      failed <- c(failed, paste0("  ", basename(v), ": declares no sample columns"))
      next
    }
    ad <- has_ad(v)
    if (!ad) n_no_ad <- n_no_ad + 1L
    q <- bcftools_run(c("query", sel, "-f",
                        shQuote(query_format(ad, has_indel_flag(v))), shQuote(v)))
    if (q$status != 0L) {
      failed <- c(failed, bcftools_failure(v, q))
      next
    }
    txt <- q$txt[nzchar(q$txt)]
    gt <- NULL
    if (length(txt)) {
      # colClasses: without it a column holding only "T" is read as logical
      # TRUE, and every record of that sample is then dropped downstream as
      # an allele mismatch. It cannot happen across 65 mixed sites, but it
      # can for an exome or RNA-Seq sample covering one or two of them.
      f <- utils::read.delim(text = paste(txt, collapse = "\n"), header = FALSE,
                             stringsAsFactors = FALSE, quote = "",
                             colClasses = "character")
      gt <- tibble(file = vcf_base(v),
                   chrom = as.character(f[[1]]), pos = as.integer(f[[2]]),
                   ref = as.character(f[[3]]), alt = as.character(f[[4]]),
                   sample = as.character(f[[5]]), gt = as.character(f[[6]]),
                   ad = as.character(f[[7]]),
                   indel = as.character(f[[8]]))
      drop_rec <- gt$indel == "1" | !is_snv(gt$ref, gt$alt)
      n_indel <- n_indel + sum(drop_rec)
      gt <- gt[!drop_rec, , drop = FALSE]
      gt$indel <- NULL

      # What is left must be one record per sample per position. Anything
      # else means record order decides a genotype, which is how an indel
      # record overwrote a real call in the first place.
      dup <- duplicated(gt[c("sample", "chrom", "pos")]) |
        duplicated(gt[c("sample", "chrom", "pos")], fromLast = TRUE)
      if (any(dup)) {
        at <- unique(paste0(gt$chrom[dup], ":", gt$pos[dup]))
        stop(basename(v), ": more than one record at ", length(at),
             " panel position(s) for the same sample (",
             paste(utils::head(at, 5), collapse = ", "),
             "). Which record is the genotype cannot be decided here. ",
             "Recall the sample with `bcftools mpileup -I` as 01 does, or ",
             "normalise the VCF, and rerun.")
      }
    }
    read_one[[i]] <- list(path = v, base = vcf_base(v), samples = samples,
                          gt = gt, n = if (is.null(gt)) 0L else nrow(gt))
  }
  if (length(failed)) {
    stop("bcftools could not read ", length(failed), " VCF(s) in ", vcf_dir, ":\n",
         paste(failed, collapse = "\n"),
         "\nFix or remove them and rerun. A sequencing sample that cannot be\n",
         "read is a sample whose identity was never checked, which must not be\n",
         "mistaken for a sample that did not match.")
  }
  read_one <- read_one[!vapply(read_one, is.null, logical(1))]
  if (n_indel > 0L) {
    message("    note: ", n_indel, " indel or multi-base record(s) at panel ",
            "sites dropped; the panel is SNVs only")
  }
  if (n_no_ad > 0L) {
    message("    note: ", n_no_ad, " VCF(s) declare no FORMAT/AD -- their ",
            "genotypes are kept with no depth, so --min_depth cannot screen them")
  }

  # Most samples are present both plain and bgzipped. Take the one carrying
  # more of the panel rather than the newer one: recalling a sample against a
  # wider panel writes a new .vcf beside a stale .vcf.gz, and mtime is not a
  # reliable witness to that -- a git checkout rewrites mtimes in whatever
  # order it likes. Record count is a property of the file itself.
  bases <- vapply(read_one, function(e) e$base, character(1))
  kept <- lapply(split(seq_along(read_one), bases), function(ix) {
    if (length(ix) == 1L) return(read_one[[ix]])
    n <- vapply(read_one[ix], function(e) e$n, integer(1))
    best <- ix[order(-n, -as.numeric(file.mtime(vapply(read_one[ix], function(e) e$path,
                                                       character(1)))))][1]
    for (j in setdiff(ix, best)) {
      message("    note: using ", basename(read_one[[best]]$path), " (",
              read_one[[best]]$n, " records) over ", basename(read_one[[j]]$path),
              " (", read_one[[j]]$n, ")")
    }
    read_one[[best]]
  })

  kept <- dedupe_by_bioassay(kept)

  # A multi-sample VCF would otherwise collapse its samples onto one column.
  samples_tbl <- bind_rows(lapply(kept, function(e) {
    tibble(file = e$base, sample = e$samples,
           key = if (length(e$samples) > 1L) paste(e$base, e$samples, sep = ":") else e$base,
           n_records = e$n)
  }))
  for (e in kept) {
    if (e$n == 0L) {
      message("    !! ", e$base, ": no records at these sites -- reported with ",
              "n_sites = 0, not dropped")
    } else {
      message("    ", e$base, ": ", e$n, " records")
    }
  }

  out <- bind_rows(lapply(kept, function(e) e$gt))
  if (!nrow(out)) stop("no VCF records at any of the sites in ", sites_bed)
  out <- out %>%
    left_join(select(samples_tbl, file, sample, key), by = c("file", "sample")) %>%
    mutate(dose = gt2dose(gt),
           depth = vapply(strsplit(ad, ",", fixed = TRUE), function(x) {
             n <- suppressWarnings(as.integer(x))
             if (all(is.na(n))) NA_integer_ else sum(n, na.rm = TRUE)
           }, integer(1)))
  list(genotypes = out, samples = samples_tbl)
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
  # INFO carries the orientation 02 decided on, and 03 cannot score a site
  # correctly without it: at a site whose homozygote labelling is arbitrary,
  # dosage agreement is a coin toss. Dropping INFO here is what made that
  # invisible, so FLIP is read back out with the genotypes.
  info_field <- function(x, key) {
    r <- regexpr(paste0("(^|;)", key, "=[^;]*"), x)
    out <- rep(NA_character_, length(x))
    out[r > 0L] <- sub("^[^=]*=", "", regmatches(x, r))
    out[!is.na(out) & out == "."] <- NA_character_
    out
  }
  info <- if ("INFO" %in% names(tab)) tab$INFO else rep(NA_character_, nrow(tab))
  flip_chr <- info_field(info, "FLIP")
  if (all(is.na(flip_chr))) {
    message("    !! ", basename(path), " carries no INFO/FLIP -- it predates ",
            "orientation reporting.")
    message("       Every site in it counts as unoriented, so concordance is ",
            "withheld. Rerun 02 to fix.")
  }
  # 02 declares the array type in the header. Fall back to the filename for a
  # VCF written before it did -- but only when the name is bare, because a
  # prefixed name would otherwise yield "<cohort>-IlluminaHumanMethylationEPIC"
  # and split one platform into two.
  at_line <- grep("^##array_type=", lines[seq_len(head_i)], value = TRUE)
  array_type <- if (length(at_line)) {
    sub("^##array_type=", "", at_line[1])
  } else {
    sub("-methyl-snp-genotypes\\.hg38\\.vcf$", "", basename(path))
  }
  tab$.flip <- ifelse(is.na(flip_chr), NA, flip_chr == "1")
  tab$.nprobe <- suppressWarnings(as.integer(info_field(info, "NPROBE")))
  tab %>%
    select(all_of(c("CHROM", "POS", "ID", "REF", "ALT", ".flip", ".nprobe", samples))) %>%
    pivot_longer(all_of(samples), names_to = "sample", values_to = "cell") %>%
    transmute(array_type = array_type,
              rsid = ID, chrom = CHROM, pos = as.integer(POS),
              ref = REF, alt = ALT, sample,
              flip = .flip, n_probe = .nprobe,
              # A site 02 could not orient keeps an arbitrary 0/0-vs-1/1
              # labelling; het_agree survives that, exact dosage does not.
              oriented = !is.na(.flip),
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
