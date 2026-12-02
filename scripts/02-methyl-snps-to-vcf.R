#!/usr/bin/env Rscript
# Methylation identity-SNP betas -> a GRCh38 VCF that can be compared against
# the sequencing VCFs from 01.
#
# This folds together what used to be three steps: calling genotypes from the
# rs-probe betas, resolving those probes to coordinates, and orienting the
# calls against the sequencing alleles.
#
# Coordinates come from the same panel BED that 01 called against, not from a
# live Ensembl lookup. Both sides are then guaranteed to sit on the same
# positions, and the pipeline no longer needs the network.
#
# Three things the array cannot tell us, and where each is resolved:
#   * the probe's coordinate          -- from the panel BED
#   * which allele is REF             -- from the sequencing VCFs, with the
#                                        BED's dbSNP alleles as a fallback
#   * which homozygote is ALT/ALT     -- by allele-frequency agreement with
#                                        the sequencing cohort (the "flip")
#
#   Rscript scripts/02-methyl-snps-to-vcf.R [options]   (inside the container)
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(arrow)
})

SCRIPT_DIR <- dirname(sub("^--file=", "",
                          grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(SCRIPT_DIR, "lib", "vcf-genotypes.R"))

# Paths are required rather than defaulted: every location for this pipeline
# lives in 00-run-identity-check.sh, so that there is one place to change it.
option_list <- list(
  make_option("--snp_dir", type = "character", default = NULL,
              help = "Directory of <prefix>-<array>-methyl-snp{s,-p-values}.parquet"),
  make_option("--prefix", type = "character", default = NULL,
              help = "Shared prefix of those parquet files"),
  make_option("--sites", type = "character", default = NULL,
              help = "Panel BED used for calling; supplies rs coordinates"),
  make_option("--seq_vcf_dir", type = "character", default = NULL,
              help = "Sequencing VCFs, used to name alleles and orient calls"),
  make_option("--vcf_out_dir", type = "character", default = NULL,
              help = "Directory for the per-array-type VCFs"),
  make_option("--sites_out", type = "character", default = NULL,
              help = "BED of the array sites actually placed, written for 03"),
  make_option("--tidy_out", type = "character", default = NULL,
              help = "TSV of the oriented per-sample calls"),
  make_option("--het_min", type = "double", default = 0.25,
              help = "Betas at or below this are homozygous. Default 0.25"),
  make_option("--het_max", type = "double", default = 0.75,
              help = "Betas above this are homozygous. Default 0.75"),
  make_option("--min_detp", type = "double", default = 0.01,
              help = "Leave measurements above this detection p uncalled.
              Set to 1 to call everything. Default 0.01")
)
opt <- parse_args(OptionParser(option_list = option_list))

required <- c("snp_dir", "prefix", "sites", "seq_vcf_dir", "vcf_out_dir",
              "sites_out", "tidy_out")
missing <- required[vapply(required, function(k) is.null(opt[[k]]), logical(1))]
if (length(missing)) {
  stop("missing required option(s): --", paste(missing, collapse = ", --"))
}
if (!dir.exists(opt$snp_dir)) stop("--snp_dir does not exist: ", opt$snp_dir)
if (!nzchar(trimws(opt$prefix))) stop("--prefix is required")
if (!is.finite(opt$het_min) || !is.finite(opt$het_max) ||
    opt$het_min < 0 || opt$het_max > 1 || opt$het_min >= opt$het_max) {
  stop("--het_min and --het_max must satisfy 0 <= het_min < het_max <= 1")
}
if (!is.finite(opt$min_detp) || opt$min_detp <= 0 || opt$min_detp > 1) {
  stop("--min_detp must satisfy 0 < min_detp <= 1")
}
mask_detp <- opt$min_detp < 1
for (d in unique(c(opt$vcf_out_dir, dirname(opt$sites_out), dirname(opt$tidy_out)))) {
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
}

array_names <- c(
  EPICv1 = "IlluminaHumanMethylationEPIC",
  EPICv2 = "IlluminaHumanMethylationEPICv2",
  `450k` = "IlluminaHumanMethylation450k"
)

# ---- 1. betas -> genotype calls ----------------------------------------
# Exact filenames, so prefix text cannot pull in an unintended array or batch.
input_files <- tibble(
  array_type = names(array_names),
  array_name = unname(array_names),
  beta_path = file.path(opt$snp_dir,
                        paste0(opt$prefix, "-", array_names, "-methyl-snps.parquet")),
  detp_path = file.path(opt$snp_dir,
                        paste0(opt$prefix, "-", array_names, "-methyl-snp-p-values.parquet"))
) %>%
  filter(file.exists(beta_path))
if (nrow(input_files) == 0L) {
  stop("No ", opt$prefix, "-*-methyl-snps.parquet in ", opt$snp_dir)
}
# Runs predating the detection p-value output have betas but no p-values.
# Say so rather than quietly calling every measurement.
if (mask_detp && any(!file.exists(input_files$detp_path))) {
  stop("Missing detection p-value files: ",
       paste(basename(input_files$detp_path[!file.exists(input_files$detp_path)]),
             collapse = ", "),
       ". Rerun preprocessing, or pass --min_detp 1 to call without masking.")
}
message("==> 1/5  calling genotypes from ", nrow(input_files), " array type(s)")

# The three genotype classes sit at beta ~0, ~0.5 and ~1. Which homozygote
# carries the reference allele is not recoverable from the array; that is the
# flip, resolved in step 4. Betas outside [0, 1] are uncalled, not clamped.
call_genotype <- function(beta, het_min, het_max) {
  gt <- rep("./.", length(beta))
  ok <- !is.na(beta) & beta >= 0 & beta <= 1
  gt[ok & beta <= het_min] <- "0/0"
  gt[ok & beta > het_min & beta <= het_max] <- "0/1"
  gt[ok & beta > het_max] <- "1/1"
  gt
}

read_long <- function(path, value_column) {
  values <- read_parquet(path)
  if (!"ProbeID" %in% names(values) || ncol(values) < 2L) {
    stop("Expected ProbeID and at least one sample column in ", basename(path))
  }
  if (anyDuplicated(values$ProbeID)) stop("Duplicate ProbeID in ", basename(path))
  pivot_longer(values, -ProbeID, names_to = "sample", values_to = value_column)
}

calls <- bind_rows(lapply(seq_len(nrow(input_files)), function(i) {
  message("    ", basename(input_files$beta_path[i]))
  long <- read_long(input_files$beta_path[i], "beta")
  if (mask_detp) {
    long <- long %>%
      inner_join(read_long(input_files$detp_path[i], "detp"),
                 by = c("ProbeID", "sample"))
    if (nrow(long) == 0L) stop("No probes shared between betas and p-values")
  } else {
    long$detp <- NA_real_
  }
  long %>%
    mutate(array_type = input_files$array_type[i],
           probe_id = ProbeID,
           # EPICv2 measures some sites with several probes, suffixed _BC21.
           rsid = sub("_.*$", "", ProbeID),
           beta = round(beta, 4),
           gt = call_genotype(beta, opt$het_min, opt$het_max),
           # A failed measurement carries no genotype, and a missing p-value
           # cannot show that it passed.
           gt = if (mask_detp) {
             ifelse(is.na(detp) | detp > opt$min_detp, "./.", gt)
           } else gt) %>%
    select(array_type, probe_id, rsid, sample, beta, detp, gt)
}))

clash <- calls %>% distinct(sample, array_type) %>% count(sample) %>% filter(n > 1L)
if (nrow(clash)) {
  stop("Sample names occur on more than one array type: ",
       paste(clash$sample, collapse = ", "))
}
message("    ", nrow(calls), " probe-sample pairs, ",
        sum(calls$gt != "./."), " called")

# ---- 2. collapse replicate probes --------------------------------------
# Replicates that disagree are left uncalled rather than resolved by vote: a
# site whose own probes contradict each other is not evidence either way.
message("==> 2/5  collapsing replicate probes to one call per site")
collapsed <- calls %>%
  mutate(dose = gt2dose(gt)) %>%
  group_by(array_type, rsid, sample) %>%
  summarise(n_probe = n(),
            n_distinct_calls = n_distinct(dose[!is.na(dose)]),
            dose = if (sum(!is.na(dose)) > 0L && n_distinct_calls == 1L) {
              dose[!is.na(dose)][1]
            } else NA_integer_,
            beta = if (all(is.na(beta))) NA_real_ else mean(beta, na.rm = TRUE),
            detp = if (all(is.na(detp))) NA_real_ else min(detp, na.rm = TRUE),
            .groups = "drop")
n_conflict <- sum(collapsed$n_distinct_calls > 1L)
if (n_conflict > 0L) {
  message("    left uncalled where replicate probes disagreed: ", n_conflict)
}

# ---- 3. coordinates from the panel BED ---------------------------------
message("==> 3/5  attaching GRCh38 coordinates from ", basename(opt$sites))
panel <- read_sites_bed(opt$sites)
measured <- sort(unique(collapsed$rsid))
sites <- panel %>% filter(rsid %in% measured)
absent <- setdiff(measured, sites$rsid)
if (length(absent)) {
  message("    !! ", length(absent), " measured probe(s) absent from the panel BED",
          " and dropped: ", paste(absent, collapse = ", "))
  message("       Add them to the BED and recall, or those sites cannot be compared.")
}
if (nrow(sites) == 0L) {
  stop("None of the measured rs probes are in ", opt$sites)
}
message("    ", nrow(sites), " of ", length(measured), " measured sites placed")
sites_bed <- write_sites_bed(sites, opt$sites_out)
message("    wrote ", sites_bed)
collapsed <- collapsed %>% inner_join(sites, by = "rsid")

# ---- 4. alleles and orientation ----------------------------------------
# The sequencing VCFs are the only place in this comparison where the alleles
# are actually named, so REF/ALT come from them where a record exists.
#
# Only observed sequencing calls count toward the frequencies. Treating an
# uncovered site as hom-ref would drag every sequencing frequency toward zero
# and bias the flip; that assumption belongs in 03, where it is switchable.
message("==> 4/5  orienting against the sequencing VCFs in ", opt$seq_vcf_dir)
seq_gt <- read_seq_genotypes(opt$seq_vcf_dir, sites_bed) %>%
  label_seq_sites(sites) %>%
  filter(!is.na(dose))
if (nrow(seq_gt) == 0L) {
  stop("No usable sequencing genotypes at the array sites. ",
       "Did 01 call against a BED that includes them?")
}

seq_af <- seq_gt %>%
  group_by(rsid) %>%
  summarise(n_seq = n(), af_seq = mean(dose) / 2, .groups = "drop")

# Multi-ALT records are skipped: a 0/1/2 dosage has no meaning against more
# than one ALT.
seq_alleles <- seq_gt %>%
  filter(!is.na(ref), !is.na(alt), alt != ".", !grepl(",", alt, fixed = TRUE)) %>%
  count(rsid, ref, alt, name = "n_rec") %>%
  group_by(rsid) %>%
  slice_max(n_rec, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(rsid, seq_ref = ref, seq_alt = alt)

orientation <- collapsed %>%
  filter(!is.na(dose)) %>%
  group_by(rsid) %>%
  summarise(n_array = n(), af_array = mean(dose) / 2, .groups = "drop") %>%
  left_join(seq_af, by = "rsid") %>%
  mutate(flip = ifelse(is.na(af_seq), NA,
                       abs((1 - af_array) - af_seq) < abs(af_array - af_seq)))
message(sprintf("    %d flipped, %d kept, %d undetermined (no sequencing calls)",
                sum(orientation$flip %in% TRUE),
                sum(orientation$flip %in% FALSE),
                sum(is.na(orientation$flip))))

oriented <- collapsed %>%
  left_join(orientation, by = "rsid") %>%
  left_join(seq_alleles, by = "rsid") %>%
  # A site with no sequencing record keeps the BED's dbSNP alleles and no
  # orientation; it stays in the VCF so the panel is complete, and 03 is told
  # its homozygote labels are arbitrary.
  mutate(ref = ifelse(is.na(seq_ref), ifelse(is.na(bed_ref), "N", bed_ref), seq_ref),
         alt = ifelse(is.na(seq_alt), ifelse(is.na(bed_alt), ".", bed_alt), seq_alt),
         # A heterozygote is invariant under the flip; the homozygotes swap.
         dose_oriented = ifelse(flip %in% TRUE, 2L - dose, dose),
         gt = ifelse(is.na(dose_oriented), "./.",
                     c("0/0", "0/1", "1/1")[dose_oriented + 1L]))

tidy_file <- opt$tidy_out
oriented %>%
  select(rsid, chrom, pos, ref, alt, array_type, sample, gt,
         dose = dose_oriented, beta, detp, n_probe, flip, af_array, af_seq) %>%
  arrange(array_type, chrom, pos, sample) %>%
  write_tsv(tidy_file)
message("    wrote ", tidy_file)

# ---- 5. one VCF per array type -----------------------------------------
# Per array type rather than combined, because the arrays interrogate
# different probe sets and a combined file would have to invent calls for
# every probe absent from an array.
message("==> 5/5  writing array VCFs")
chrom_rank <- function(x) {
  match(sub("^chr", "", x), c(as.character(1:22), "X", "Y", "M", "MT"))
}
for (at in sort(unique(oriented$array_type))) {
  rows <- oriented %>% filter(array_type == at)
  samples <- sort(unique(rows$sample))
  has_detp <- any(!is.na(rows$detp))
  format_field <- if (has_detp) "GT:BT:DETP" else "GT:BT"
  wide <- rows %>%
    mutate(cell = paste0(gt, ":",
                         ifelse(is.na(beta), ".", sprintf("%.4f", beta)),
                         if (has_detp) {
                           paste0(":", ifelse(is.na(detp), ".", sprintf("%.3g", detp)))
                         } else "")) %>%
    select(rsid, chrom, pos, ref, alt, n_probe, flip, af_array, af_seq, sample, cell) %>%
    pivot_wider(names_from = sample, values_from = cell) %>%
    arrange(chrom_rank(chrom), pos)

  vcf_file <- file.path(opt$vcf_out_dir,
                        paste0(array_names[[at]], "-methyl-snp-genotypes.hg38.vcf"))
  header <- c(
    "##fileformat=VCFv4.2",
    "##reference=GRCh38",
    "##source=02-methyl-snps-to-vcf.R",
    paste0("##NOTE=Coordinates from ", basename(opt$sites),
           "; genotypes oriented to REF/ALT by allele-frequency agreement with the sequencing cohort."),
    "##NOTE=Sites with INFO/FLIP=. had no sequencing calls, so their 0/0 vs 1/1 orientation is arbitrary.",
    sprintf("##NOTE=Called at het_min=%s, het_max=%s, min_detp=%s",
            opt$het_min, opt$het_max, opt$min_detp),
    paste0("##contig=<ID=", unique(wide$chrom), ">"),
    '##INFO=<ID=NPROBE,Number=1,Type=Integer,Description="Array probes measuring this site">',
    '##INFO=<ID=FLIP,Number=1,Type=String,Description="1 if array homozygotes were swapped to match REF/ALT, 0 if not, . if undetermined">',
    '##INFO=<ID=AF_ARRAY,Number=1,Type=Float,Description="ALT frequency across array samples, after orientation">',
    '##INFO=<ID=AF_SEQ,Number=1,Type=Float,Description="ALT frequency across observed sequencing calls">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=BT,Number=1,Type=Float,Description="Methylation beta (mean over replicate probes)">',
    if (has_detp) {
      '##FORMAT=<ID=DETP,Number=1,Type=Float,Description="Detection p-value (min over replicate probes)">'
    },
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", samples), collapse = "\t")
  )
  num <- function(x) ifelse(is.na(x), ".", sprintf("%.4f", x))
  info <- paste0("NPROBE=", wide$n_probe,
                 ";FLIP=", ifelse(is.na(wide$flip), ".", as.integer(wide$flip)),
                 ";AF_ARRAY=", num(ifelse(wide$flip %in% TRUE,
                                          1 - wide$af_array, wide$af_array)),
                 ";AF_SEQ=", num(wide$af_seq))
  body <- paste(wide$chrom, wide$pos, wide$rsid, wide$ref, wide$alt, ".", "PASS",
                info, format_field,
                apply(as.matrix(wide[, samples, drop = FALSE]), 1, paste, collapse = "\t"),
                sep = "\t")
  writeLines(c(header, body), vcf_file)
  message("    wrote ", vcf_file, " (", nrow(wide), " sites x ",
          length(samples), " samples)")
}
