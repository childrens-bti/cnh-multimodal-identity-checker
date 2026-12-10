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
#                                        probe chemistry table's reference
#                                        base as the fallback
#   * which homozygote is ALT/ALT     -- from the probe chemistry (the
#                                        "flip"): see below
#
# ORIENTATION
# -----------
# A beta does not say which allele it counts, and that has to be settled
# before a dosage means anything. This used to be decided per site by asking
# which of the two orientations put the array's allele frequency closer to the
# sequencing cohort's. That was never more than a guess -- on this cohort it
# agreed with the chemistry on 105 of 186 sites, which is a coin toss -- and
# it could not settle a SNP near MAF 0.5 at all.
#
# It is now read off the chemistry instead. An Infinium probe anneals to one
# strand of bisulfite-converted DNA, and which strand that is fixes which
# allele a high beta reports; scripts/lib/make_probe_chemistry.R derives that
# per probe by aligning the probe sequence back to GRCh38, and writes it to
# the table this script reads. Orientation is then a lookup, not an estimate,
# and every placed site is oriented.
#
# The frequency comparison is kept as a cross-check: where the sequencing
# cohort is big enough to have an opinion, a disagreement with the chemistry
# means a wrong coordinate, a stale table or a mislabelled panel, and is
# reported. See --min_flip_seq and --flip_margin.
#
# A site whose chemistry and whose sequencing REF/ALT name different alleles
# is left unoriented (INFO/FLIP=.) rather than forced. There is no oriented
# dosage to write at such a site, so it is written ./. -- which means 03 reads
# no genotype there and the site counts toward neither score, not just toward
# het_agree. 03 keeps an orientation mask for the other case, but nothing
# reaches it unoriented while this script writes ./.; making those sites count
# toward het_agree is a change here, not there.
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
  make_option("--probe_chemistry", type = "character", default = NULL,
              help = "Probe chemistry TSV from scripts/lib/make_probe_chemistry.R"),
  make_option("--seq_vcf_dir", type = "character", default = NULL,
              help = "Sequencing VCFs, used to name alleles and cross-check"),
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
              Set to 1 to call everything. Default 0.01"),
  make_option("--allow_confounded", action = "store_true", default = FALSE,
              help = "Keep probes whose extension reaction reads C/T, which
              bisulfite treatment makes ungenotypable. Off by default; no
              probe on 450k, EPICv1 or EPICv2 is one"),
  # Orientation no longer rests on these. They now set how much sequencing
  # data the frequency cross-check needs before it is entitled to contradict
  # the chemistry.
  make_option("--min_flip_seq", type = "integer", default = 8,
              help = "Sequencing genotypes a site needs before the allele
              frequency cross-check is applied to it. Default 8"),
  make_option("--flip_margin", type = "double", default = 0.15,
              help = "How much closer the frequency-preferred orientation must
              be than the other, on a 0-1 ALT-frequency scale, before a
              disagreement with the chemistry is reported. Default 0.15")
)
opt <- parse_args(OptionParser(option_list = option_list))

required <- c("snp_dir", "prefix", "sites", "probe_chemistry", "seq_vcf_dir",
              "vcf_out_dir", "sites_out", "tidy_out")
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
if (!is.finite(opt$min_flip_seq) || opt$min_flip_seq < 1) {
  stop("--min_flip_seq must be at least 1")
}
if (!is.finite(opt$flip_margin) || opt$flip_margin < 0 || opt$flip_margin > 1) {
  stop("--flip_margin must satisfy 0 <= flip_margin <= 1")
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
message("==> 1/6  calling genotypes from ", nrow(input_files), " array type(s)")

# The three classes sit at beta ~0, ~0.5 and ~1. What this counts is copies of
# the allele a HIGH beta reports, which is a property of the probe and is
# resolved in step 3; it is not yet a dosage of anything named. Betas outside
# [0, 1] are uncalled, not clamped.
call_high_dose <- function(beta, het_min, het_max) {
  dose <- rep(NA_integer_, length(beta))
  ok <- !is.na(beta) & beta >= 0 & beta <= 1
  dose[ok & beta <= het_min] <- 0L
  dose[ok & beta > het_min & beta <= het_max] <- 1L
  dose[ok & beta > het_max] <- 2L
  dose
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
           dose_high = call_high_dose(beta, opt$het_min, opt$het_max),
           # A failed measurement carries no genotype, and a missing p-value
           # cannot show that it passed.
           dose_high = if (mask_detp) {
             ifelse(is.na(detp) | detp > opt$min_detp, NA_integer_, dose_high)
           } else dose_high) %>%
    select(array_type, probe_id, rsid, sample, beta, detp, dose_high)
}))

clash <- calls %>% distinct(sample, array_type) %>% count(sample) %>% filter(n > 1L)
if (nrow(clash)) {
  stop("Sample names occur on more than one array type: ",
       paste(clash$sample, collapse = ", "))
}
message("    ", nrow(calls), " probe-sample pairs, ",
        sum(!is.na(calls$dose_high)), " called")

# ---- 2. coordinates from the panel BED ---------------------------------
message("==> 2/6  attaching GRCh38 coordinates from ", basename(opt$sites))
panel <- read_sites_bed(opt$sites)
measured <- sort(unique(calls$rsid))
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

# ---- 3. what each probe's beta counts ----------------------------------
# The chemistry table is a platform fact, not a cohort one: it says which
# strand each probe anneals to and therefore which allele a high beta
# reports. Everything about orientation follows from its two allele columns.
message("==> 3/6  reading probe chemistry from ", basename(opt$probe_chemistry))
if (!file.exists(opt$probe_chemistry)) {
  stop("no such --probe_chemistry: ", opt$probe_chemistry,
       "\nGenerate it with scripts/lib/make_probe_chemistry.R.")
}
chem <- utils::read.delim(opt$probe_chemistry, comment.char = "#",
                          stringsAsFactors = FALSE) %>% as_tibble()
need <- c("array_type", "probe_id", "rsid", "chrom", "pos", "design",
          "template_strand", "ref_allele", "alt_allele", "high_beta_allele",
          "low_beta_allele", "confounded")
if (!all(need %in% names(chem))) {
  stop(opt$probe_chemistry, " is missing column(s): ",
       paste(setdiff(need, names(chem)), collapse = ", "),
       "\nRegenerate it with scripts/lib/make_probe_chemistry.R.")
}
chem$confounded <- as.logical(chem$confounded)

# A coordinate disagreement means the table was built against a different
# panel or build, and every orientation in it would then be read off the
# wrong piece of sequence.
drift <- chem %>%
  inner_join(sites, by = "rsid", suffix = c("", "_bed")) %>%
  filter(chrom != chrom_bed | pos != pos_bed)
if (nrow(drift)) {
  stop(nrow(drift), " probe(s) sit at different coordinates in ",
       basename(opt$probe_chemistry), " than in ", basename(opt$sites),
       ", e.g. ", drift$probe_id[1], " ", drift$chrom[1], ":", drift$pos[1],
       " vs ", drift$chrom_bed[1], ":", drift$pos_bed[1],
       ".\nRegenerate the chemistry table against this panel BED.")
}

calls <- calls %>%
  left_join(select(chem, array_type, probe_id, design, template_strand,
                   high_beta_allele, low_beta_allele,
                   chem_ref = ref_allele, chem_alt = alt_allele, confounded),
            by = c("array_type", "probe_id"))
no_chem <- calls %>% filter(is.na(high_beta_allele)) %>% distinct(array_type, probe_id)
if (nrow(no_chem)) {
  message("    !! ", nrow(no_chem), " measured probe(s) are not in the chemistry ",
          "table and are dropped:")
  message("       ", paste(utils::head(paste0(no_chem$array_type, "/", no_chem$probe_id), 8),
                           collapse = ", "))
  message("       Rerun scripts/lib/make_probe_chemistry.R -- it is generated ",
          "per platform,")
  message("       so a new array type or manifest version needs a new table.")
  calls <- calls %>% filter(!is.na(high_beta_allele))
}
# A C/T readout after bisulfite treatment mixes genotype with methylation and
# is neither. No probe on these three platforms is one, which is why this is
# a check and not a routine filter.
n_conf <- calls %>% filter(confounded) %>% distinct(array_type, probe_id) %>% nrow()
if (n_conf > 0L) {
  if (opt$allow_confounded) {
    message("    !! keeping ", n_conf, " bisulfite-confounded probe(s) because ",
            "--allow_confounded was passed. Their betas measure methylation ",
            "and genotype together.")
  } else {
    message("    !! dropping ", n_conf, " bisulfite-confounded probe(s) ",
            "(C/T at the extension position);")
    message("       pass --allow_confounded to keep them.")
    calls <- calls %>% filter(!confounded)
  }
}
if (!nrow(calls)) stop("every measured probe was dropped; nothing left to write")
message("    ", n_distinct(paste(calls$array_type, calls$probe_id)),
        " probe(s) carried through, ",
        sum(chem$template_strand == "+"), " plus / ",
        sum(chem$template_strand == "-"), " minus strand in the table")

sites <- sites %>% filter(rsid %in% calls$rsid)
sites_bed <- write_sites_bed(sites, opt$sites_out)
message("    wrote ", sites_bed)

# ---- 4. alleles, and the orientation they imply ------------------------
# The sequencing VCFs are where the alleles are actually named for this
# cohort, so REF/ALT come from them where a record exists. The chemistry
# table's own reference base is the fallback -- not the panel BED's dbSNP
# columns, which disagree with the sequencing data at many of the appended
# array sites.
message("==> 4/6  naming alleles from the sequencing VCFs in ", opt$seq_vcf_dir)
seq_gt <- read_seq_genotypes(opt$seq_vcf_dir, sites_bed)$genotypes %>%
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

oriented <- calls %>%
  left_join(seq_alleles, by = "rsid") %>%
  mutate(ref = ifelse(is.na(seq_ref), chem_ref, seq_ref),
         alt = ifelse(is.na(seq_alt), chem_alt, seq_alt),
         # The chemistry says which two alleles the probe distinguishes. If
         # the sequencing data names a different pair, one of the two is
         # describing a different variant and the orientation cannot be
         # trusted either way.
         alleles_agree = (ref == high_beta_allele & alt == low_beta_allele) |
           (ref == low_beta_allele & alt == high_beta_allele),
         # A high beta counting the REF allele is a site whose homozygotes
         # must be swapped to read as ALT dosage.
         flip = ifelse(alleles_agree, high_beta_allele == ref, NA),
         dose_oriented = ifelse(flip %in% TRUE, 2L - dose_high, dose_high),
         dose_oriented = ifelse(is.na(flip), NA_integer_, dose_oriented))

mismatched <- oriented %>%
  filter(!alleles_agree) %>%
  distinct(array_type, rsid, ref, alt, high_beta_allele, low_beta_allele)
if (nrow(mismatched)) {
  message("    !! ", nrow(mismatched), " site(s) where the sequencing REF/ALT ",
          "and the probe's alleles differ:")
  print(as.data.frame(utils::head(mismatched, 10)))
  message("       Left unoriented (INFO/FLIP=.) and written ./., so 03 ",
          "scores them on neither metric. Usually a")
  message("       wrong coordinate, a multi-allelic site, or a chemistry ",
          "table built against another build.")
}
n_sites_oriented <- oriented %>% filter(!is.na(flip)) %>% distinct(array_type, rsid) %>% nrow()
message("    oriented ", n_sites_oriented, " of ",
        n_distinct(paste(oriented$array_type, oriented$rsid)),
        " array-type/site pairs from the chemistry")

# ---- 5. collapse replicate probes --------------------------------------
# Orientation happens per probe, above, and only then are replicates
# compared. EPICv2 measures three sites with two probes each; nothing
# guarantees that a site's probes anneal to the same strand, and collapsing
# raw betas first would read two correct probes as a contradiction.
#
# Replicates that still disagree are left uncalled rather than resolved by
# vote: a site whose own probes contradict each other is not evidence either
# way.
message("==> 5/6  collapsing replicate probes to one call per site")
collapsed <- oriented %>%
  group_by(array_type, rsid, sample) %>%
  summarise(n_probe = n(),
            n_distinct_calls = n_distinct(dose_oriented[!is.na(dose_oriented)]),
            dose_oriented = if (sum(!is.na(dose_oriented)) > 0L && n_distinct_calls == 1L) {
              dose_oriented[!is.na(dose_oriented)][1]
            } else NA_integer_,
            beta = if (all(is.na(beta))) NA_real_ else mean(beta, na.rm = TRUE),
            detp = if (all(is.na(detp))) NA_real_ else min(detp, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(oriented %>%
              distinct(array_type, rsid, ref, alt, flip, template_strand,
                       high_beta_allele, design),
            by = c("array_type", "rsid")) %>%
  inner_join(sites, by = "rsid") %>%
  mutate(gt = ifelse(is.na(dose_oriented), "./.",
                     c("0/0", "0/1", "1/1")[dose_oriented + 1L]))
n_conflict <- sum(collapsed$n_distinct_calls > 1L)
if (n_conflict > 0L) {
  message("    left uncalled where replicate probes disagreed: ", n_conflict)
}

# ---- 6. frequency cross-check, then write ------------------------------
# Orientation is settled; this only asks whether the sequencing cohort agrees,
# where it has enough genotypes to have an opinion. A disagreement does not
# change the call -- it says a coordinate, a manifest or the table itself is
# wrong, and is worth a look.
message("==> 6/6  cross-checking orientation against the sequencing frequencies")
crosscheck <- collapsed %>%
  filter(!is.na(dose_oriented)) %>%
  group_by(array_type, rsid) %>%
  summarise(n_array = n(), af_array = mean(dose_oriented) / 2, .groups = "drop") %>%
  left_join(seq_af, by = "rsid") %>%
  mutate(n_seq = ifelse(is.na(n_seq), 0L, n_seq),
         d_keep = abs(af_array - af_seq),
         d_flip = abs((1 - af_array) - af_seq),
         # Below min_flip_seq the sequencing frequency is noise, and within
         # flip_margin the two orientations are indistinguishable by
         # construction -- a SNP near MAF 0.5. Neither is entitled to an
         # opinion about the chemistry.
         testable = !is.na(af_seq) & n_seq >= opt$min_flip_seq &
           abs(d_keep - d_flip) >= opt$flip_margin,
         af_disagrees = testable & d_flip < d_keep)
n_testable <- sum(crosscheck$testable)
n_dis <- sum(crosscheck$af_disagrees)
message(sprintf("    %d of %d site(s) carried enough sequencing genotypes to test (>= %d, margin %s)",
                n_testable, nrow(crosscheck), opt$min_flip_seq, opt$flip_margin))
if (n_testable > 0L) {
  message(sprintf("    frequency agrees with the chemistry at %d of %d",
                  n_testable - n_dis, n_testable))
}
if (n_dis > 0L) {
  message("    !! frequency prefers the opposite orientation at ", n_dis, " site(s):")
  print(as.data.frame(crosscheck %>%
    filter(af_disagrees) %>%
    transmute(array_type, rsid, n_array, af_array = round(af_array, 3),
              n_seq, af_seq = round(af_seq, 3)) %>%
    utils::head(10)))
  message("       The chemistry still decides. Check the coordinate and the ",
          "panel BED for these")
  message("       sites: a site called at the wrong position is the usual cause.")
}

oriented_out <- collapsed %>%
  left_join(select(crosscheck, array_type, rsid, af_array, af_seq, n_seq,
                   af_disagrees),
            by = c("array_type", "rsid"))

tidy_file <- opt$tidy_out
oriented_out %>%
  select(rsid, chrom, pos, ref, alt, array_type, sample, gt,
         dose = dose_oriented, beta, detp, n_probe, design, template_strand,
         high_beta_allele, flip, af_array, af_seq, n_seq, af_disagrees) %>%
  arrange(array_type, chrom, pos, sample) %>%
  write_tsv(tidy_file)
message("    wrote ", tidy_file)

# ---- one VCF per array type --------------------------------------------
# Per array type rather than combined, because the arrays interrogate
# different probe sets and a combined file would have to invent calls for
# every probe absent from an array.
message("==> writing array VCFs")
chrom_rank <- function(x) {
  match(sub("^chr", "", x), c(as.character(1:22), "X", "Y", "M", "MT"))
}
for (at in sort(unique(oriented_out$array_type))) {
  rows <- oriented_out %>% filter(array_type == at)
  samples <- sort(unique(rows$sample))
  has_detp <- any(!is.na(rows$detp))
  format_field <- if (has_detp) "GT:BT:DETP" else "GT:BT"
  wide <- rows %>%
    mutate(cell = paste0(gt, ":",
                         ifelse(is.na(beta), ".", sprintf("%.4f", beta)),
                         if (has_detp) {
                           paste0(":", ifelse(is.na(detp), ".", sprintf("%.3g", detp)))
                         } else "")) %>%
    select(rsid, chrom, pos, ref, alt, n_probe, flip, template_strand,
           high_beta_allele, af_array, af_seq, n_seq, af_disagrees,
           sample, cell) %>%
    pivot_wider(names_from = sample, values_from = cell) %>%
    arrange(chrom_rank(chrom), pos)

  # The prefix is in the filename so that two cohorts can be written into one
  # --vcf_out_dir and compared in a single 03 run. Without it the second run
  # silently overwrites the first, since the array type alone names the file.
  vcf_file <- file.path(opt$vcf_out_dir,
                        paste0(opt$prefix, "-", array_names[[at]],
                               "-methyl-snp-genotypes.hg38.vcf"))
  header <- c(
    "##fileformat=VCFv4.2",
    "##reference=GRCh38",
    "##source=02-methyl-snps-to-vcf.R",
    # Declared rather than left to be parsed back off the filename, which
    # stopped being safe once the filename carried a cohort prefix too.
    paste0("##array_type=", array_names[[at]]),
    paste0("##prefix=", opt$prefix),
    paste0("##NOTE=Coordinates from ", basename(opt$sites),
           "; genotypes oriented to REF/ALT from the probe chemistry in ",
           basename(opt$probe_chemistry), "."),
    "##NOTE=INFO/HIBETA is the allele a high beta reports, read off the strand the probe anneals to. FLIP=1 where that is the REF allele, so the array homozygotes were swapped to give ALT dosage.",
    "##NOTE=Sites with INFO/FLIP=. are those whose sequencing REF/ALT does not match the two alleles the probe distinguishes; their 0/0 vs 1/1 labelling is arbitrary and 03 excludes them from concordance.",
    sprintf("##NOTE=Allele-frequency cross-check applied where a site had at least %d sequencing genotypes and a margin of %s; INFO/AFCHK=1 marks a disagreement with the chemistry",
            opt$min_flip_seq, opt$flip_margin),
    sprintf("##NOTE=Called at het_min=%s, het_max=%s, min_detp=%s",
            opt$het_min, opt$het_max, opt$min_detp),
    paste0("##contig=<ID=", unique(wide$chrom), ">"),
    '##INFO=<ID=NPROBE,Number=1,Type=Integer,Description="Array probes measuring this site">',
    '##INFO=<ID=FLIP,Number=1,Type=String,Description="1 if array homozygotes were swapped to match REF/ALT, 0 if not, . if the probe and sequencing alleles disagree">',
    '##INFO=<ID=TMPL,Number=1,Type=String,Description="Strand the probe anneals to, and so the strand the extension reaction reads">',
    '##INFO=<ID=HIBETA,Number=1,Type=String,Description="Plus-strand allele a high beta reports">',
    '##INFO=<ID=AF_ARRAY,Number=1,Type=Float,Description="ALT frequency across array samples, after orientation">',
    '##INFO=<ID=AF_SEQ,Number=1,Type=Float,Description="ALT frequency across observed sequencing calls">',
    '##INFO=<ID=N_SEQ,Number=1,Type=Integer,Description="Sequencing genotypes behind AF_SEQ">',
    '##INFO=<ID=AFCHK,Number=1,Type=String,Description="1 where the sequencing allele frequency prefers the opposite orientation to the chemistry, 0 where it agrees, . where it could not be tested">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=BT,Number=1,Type=Float,Description="Methylation beta (mean over replicate probes)">',
    if (has_detp) {
      '##FORMAT=<ID=DETP,Number=1,Type=Float,Description="Detection p-value (min over replicate probes)">'
    },
    paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO",
            "FORMAT", samples), collapse = "\t")
  )
  num <- function(x) ifelse(is.na(x), ".", sprintf("%.4f", x))
  flag <- function(x) ifelse(is.na(x), ".", as.integer(x))
  info <- paste0("NPROBE=", wide$n_probe,
                 ";FLIP=", flag(wide$flip),
                 ";TMPL=", wide$template_strand,
                 ";HIBETA=", wide$high_beta_allele,
                 ";AF_ARRAY=", num(wide$af_array),
                 ";AF_SEQ=", num(wide$af_seq),
                 ";N_SEQ=", ifelse(is.na(wide$n_seq), ".", wide$n_seq),
                 ";AFCHK=", flag(wide$af_disagrees))
  body <- paste(wide$chrom, wide$pos, wide$rsid, wide$ref, wide$alt, ".", "PASS",
                info, format_field,
                apply(as.matrix(wide[, samples, drop = FALSE]), 1, paste, collapse = "\t"),
                sep = "\t")
  writeLines(c(header, body), vcf_file)
  message("    wrote ", vcf_file, " (", nrow(wide), " sites x ",
          length(samples), " samples)")
}
