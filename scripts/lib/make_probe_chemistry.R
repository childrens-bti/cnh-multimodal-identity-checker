#!/usr/bin/env Rscript
# Illumina rs identity probes -> what their betas actually mean, on GRCh38.
#
# This is not a pipeline step, and unlike the rest of scripts/lib it is run
# rather than sourced. It is run once per array platform and its output,
# panel/array_rs_probe_chemistry.tsv, is read by 02-methyl-snps-to-vcf.R.
# Nothing here depends on a cohort, a sample or a CRAM: every column is a
# property of the probe design and the chemistry, so the same table serves
# any 450k/EPICv1/EPICv2 dataset, and it only needs regenerating when the
# platform, the manifest version, the genome build or the beta definition
# changes.
#
# WHY IT EXISTS
# -------------
# An rs probe reports a beta, and a beta on its own does not say which allele
# it counts. 02 used to settle that per site by asking which of the two
# orientations put the array's allele frequency closer to the sequencing
# cohort's -- a coin toss on a handful of sequencing samples, and measurably
# so: it agreed with the chemistry on 105 of 186 sites. The chemistry answers
# it outright.
#
# HOW
# ---
# Infinium probes anneal to bisulfite-converted DNA, so a probe sequence is
# the reverse complement of a converted strand: C-rich, G-poor, because every
# template C that was unmethylated came back as T and the probe carries A
# where it would have carried G. Align the probe back to GRCh38 under that
# rule and the strand it anneals to -- the template -- falls out, and with it
# the base the single-base extension actually reads.
#
#   Type II   one bead, two colours. The extension lands on the base 3' of the
#             probe. Green is a C or G incorporated, so GREEN means the
#             template carried G (or an unconverted, methylated C).
#             minfi takes Green as M, so high beta = template G.
#
#   Type I    two beads, one colour, the allele built into each probe's 3'
#             base. minfi takes AddressB as M, so high beta = the template
#             base complementary to ProbeSeqB's last base. That is NOT a
#             constant: 450k Type I probes run template-A, EPICv1 Type I run
#             template-G, EPICv2 are mixed. Deriving it per probe is the only
#             way to get all three platforms right.
#
# THE BISULFITE CONFOUND, AND WHY THIS PANEL ESCAPES IT
# -----------------------------------------------------
# A C/T SNP read on the strand carrying the C is not genotypable after
# bisulfite treatment: an unmethylated C allele converts to T and reads as the
# T allele, so the probe measures methylation and genotype together and cannot
# separate them. The escape is that every rs SNP is a transition, so the same
# SNP presents as A/G on the other strand, where neither allele is touched by
# the chemistry -- and Illumina designs the probe onto that strand.
#
# `confounded` is the column that checks this rather than trusting it. On
# 450k, EPICv1 and EPICv2 it is FALSE for all 189 probes. It is kept because a
# future platform is not bound by what these three did, and a confounded probe
# must be dropped, not scored.
#
# ASSUMPTION, AND WHERE IT IS CHECKED
# -----------------------------------
# A Type II probe carries no allele-specific sequence, so the manifest alone
# cannot say which two bases it distinguishes. This script takes the pair to
# be the reference base and its transition partner. Two things check it:
# Type I probes DO carry both alleles in their sequence, so for those the
# derivation is exact and is verified against the same assumption here; and 02
# verifies every site against the REF/ALT the sequencing data names, so a
# site that is not a transition is reported rather than mis-oriented.
#
#   Rscript scripts/lib/make_probe_chemistry.R \
#     --sites panel/array_rs_sites.bed \
#     --ref data/Homo_sapiens_assembly38.fasta \
#     --out panel/array_rs_probe_chemistry.tsv
#
# Needs samtools and the minfi manifest packages, so run it in the container.
suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tibble)
})

option_list <- list(
  make_option("--sites", type = "character", default = NULL,
              help = "Panel BED supplying GRCh38 coordinates for the rs sites"),
  make_option("--ref", type = "character", default = NULL,
              help = "GRCh38 FASTA, indexed, for the probe alignment"),
  make_option("--out", type = "character", default = NULL,
              help = "TSV to write"),
  make_option("--min_score", type = "double", default = 0.9,
              help = "Fraction of probe bases that must match before a probe
              is considered placed. Default 0.9")
)
opt <- parse_args(OptionParser(option_list = option_list))
for (k in c("sites", "ref", "out")) {
  if (is.null(opt[[k]])) stop("--", k, " is required")
}
if (!file.exists(opt$sites)) stop("no such --sites: ", opt$sites)
if (!file.exists(opt$ref)) stop("no such --ref: ", opt$ref)
if (nchar(Sys.which("samtools")) == 0L) {
  stop("samtools not found -- run this from inside the project container")
}

array_names <- c(
  `450k`  = "IlluminaHumanMethylation450k",
  EPICv1  = "IlluminaHumanMethylationEPIC",
  EPICv2  = "IlluminaHumanMethylationEPICv2"
)

comp <- function(b) chartr("ACGT", "TGCA", b)
revcomp <- function(s) {
  vapply(strsplit(s, "", fixed = TRUE), function(x) {
    paste(rev(chartr("ACGTN", "TGCAN", x)), collapse = "")
  }, character(1))
}
# The other half of a transition pair. Transversions are not part of this
# panel and are reported rather than handled.
transition <- function(b) c(A = "G", G = "A", C = "T", T = "C")[b]
last_base <- function(s) substr(s, nchar(s), nchar(s))

# ---- 1. probe sequences from the manifests -----------------------------
message("==> 1/4  reading rs probes from the Illumina manifests")
suppressPackageStartupMessages(library(minfi))
probes <- bind_rows(lapply(names(array_names), function(a) {
  pkg <- paste0(array_names[[a]], "manifest")
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message("    !! ", pkg, " not installed -- ", a, " left out of the table")
    return(NULL)
  }
  suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  m <- get(pkg)
  s1 <- as.data.frame(minfi::getProbeInfo(m, type = "SnpI"))
  s2 <- as.data.frame(minfi::getProbeInfo(m, type = "SnpII"))
  message("    ", a, ": ", nrow(s1), " Type I + ", nrow(s2), " Type II")
  # Captured before the EPICv1 swap below, so the column reports the manifest
  # as shipped rather than as corrected.
  ab3 <- if (nrow(s1)) paste0(last_base(s1$ProbeSeqA), "/",
                              last_base(s1$ProbeSeqB)) else character(0)
  # EPICv1 Type I rs probes come out of getSnpBeta on the opposite polarity
  # to the AddressB-is-M rule the derivation below applies, so A and B are
  # swapped back here before anything is read off them.
  #
  # This is measured, not derived. Against matched WGS: 450k is right on all
  # 25 of its Type I probes (5 donors) and EPICv2 on all 24 (3 donors), while
  # EPICv1 was wrong on all 21 (16 donors) -- every Type I probe, no Type II
  # probe, and the same 21 sites in every donor. Two independent checks agree:
  # for a donor arrayed on both platforms the raw betas sum to ~1.0 at these
  # probes (0.87-1.16 across the EPICv1/EPICv2 pairs), which is what an
  # inverted beta looks like; and correcting it makes concordance meet
  # het_agree on EPICv1, as it already does on the other two platforms.
  #
  # The mechanism is NOT the manifest's A/B column order -- EPICv1 is T/C at
  # all 21 and EPICv2 is T/C at 20 of 24, the same orientation with opposite
  # outcomes -- so it cannot be derived from the sequences and is keyed to the
  # platform until someone establishes why getSnpBeta behaves this way here.
  # If that cause is found, delete this and fix the rule instead.
  if (a == "EPICv1" && nrow(s1)) {
    swap <- s1$ProbeSeqA
    s1$ProbeSeqA <- s1$ProbeSeqB
    s1$ProbeSeqB <- swap
    message("      EPICv1: AddressA/B swapped for ", nrow(s1),
            " Type I rs probes (WGS-verified; see comment)")
  }
  # ab_3prime records the manifest's own A/B 3' bases, BEFORE any swap above,
  # because that is what differs between platforms and it is not recoverable
  # from the derived columns once the swap is applied.
  #
  # It stands in for EPICv2's Manifest_probe_match annotation, which flags
  # probes whose sequence differs from 450k/EPICv1 but does not cover the rs
  # identity probes: minfi's annotation holds cg/ch/nv probes only, and these
  # live solely in the manifest's SnpI/SnpII tables. Computing it here answers
  # the same question, for all three platforms rather than EPICv2 alone, and
  # from the sequences this script actually reads.
  bind_rows(
    if (nrow(s1)) tibble(array_type = a, probe_id = s1$Name, design = "I",
                         seq_a = s1$ProbeSeqA, seq_b = s1$ProbeSeqB,
                         ab_3prime = ab3),
    if (nrow(s2)) tibble(array_type = a, probe_id = s2$Name, design = "II",
                         seq_a = s2$ProbeSeqA, seq_b = NA_character_,
                         ab_3prime = NA_character_))
}))
if (!nrow(probes)) stop("no manifest packages available")
# EPICv2 measures some sites with several probes, suffixed _BC21 and the like.
probes$rsid <- sub("_.*$", "", probes$probe_id)

sites <- utils::read.delim(opt$sites, header = FALSE, comment.char = "#",
                           stringsAsFactors = FALSE)
if (ncol(sites) < 4L) stop(opt$sites, " needs at least 4 columns")
sites <- tibble(rsid = as.character(sites[[4]]), chrom = as.character(sites[[1]]),
                pos = as.integer(sites[[3]]))
unplaced <- setdiff(probes$rsid, sites$rsid)
if (length(unplaced)) {
  message("    !! ", length(unplaced), " rs probe(s) have no coordinate in ",
          basename(opt$sites), " and are left out: ",
          paste(sort(unique(unplaced)), collapse = ", "))
}
probes <- probes %>% inner_join(sites, by = "rsid")
if (!nrow(probes)) stop("none of the rs probes are in ", opt$sites)

# ---- 2. genomic context ------------------------------------------------
# One flank wide enough for the longest probe plus slack, pulled in a single
# samtools call.
flank <- max(nchar(probes$seq_a)) + 10L
message("==> 2/4  pulling ", 2 * flank + 1, " bp of GRCh38 around ",
        nrow(probes), " probe(s)")
probes$region <- sprintf("%s:%d-%d", probes$chrom, probes$pos - flank,
                         probes$pos + flank)
region_file <- tempfile(fileext = ".txt")
on.exit(unlink(region_file), add = TRUE)
writeLines(unique(probes$region), region_file)
fa <- suppressWarnings(system2("samtools",
                               c("faidx", shQuote(opt$ref), "-r", shQuote(region_file)),
                               stdout = TRUE, stderr = TRUE))
if (!is.null(attr(fa, "status"))) {
  stop("samtools faidx failed on ", opt$ref, ":\n", paste(utils::head(fa, 3), collapse = "\n"))
}
heads <- grep("^>", fa)
if (!length(heads)) stop("samtools faidx returned no sequence from ", opt$ref)
ctx <- vapply(seq_along(heads), function(i) {
  from <- heads[i] + 1L
  to <- if (i < length(heads)) heads[i + 1L] - 1L else length(fa)
  toupper(paste(fa[from:to], collapse = ""))
}, character(1))
names(ctx) <- sub("^>", "", fa[heads])
probes$ctx <- ctx[probes$region]
short <- is.na(probes$ctx) | nchar(probes$ctx) != 2L * flank + 1L
if (any(short)) {
  stop(sum(short), " probe(s) sit too close to a contig end for a ",
       2 * flank + 1, " bp window: ",
       paste(utils::head(probes$probe_id[short], 5), collapse = ", "))
}

# ---- 3. which strand does the probe anneal to? -------------------------
# Two hypotheses per probe, scored against the genome. The probe is the
# reverse complement of a converted template, so the only licence the scoring
# gives is an A in the probe where the genome says G: that is a template C
# that converted. Everything else must match outright.
#
# A Type I probe's own 3' base carries the allele, so one of the two alleles
# mismatches by construction; that position is scored out rather than counted
# as evidence against the placement.
message("==> 3/4  aligning probes to GRCh38 under bisulfite rules")
bis_score <- function(probe, expect, skip = integer(0)) {
  p <- strsplit(probe, "", fixed = TRUE)[[1]]
  e <- strsplit(expect, "", fixed = TRUE)[[1]]
  if (length(p) != length(e)) return(NA_real_)
  ok <- p == e | (e == "G" & p == "A") | !(p %in% c("A", "C", "G", "T"))
  if (length(skip)) ok <- ok[-skip]
  sum(ok) / length(ok)
}

placed <- bind_rows(lapply(seq_len(nrow(probes)), function(i) {
  ctx <- probes$ctx[i]
  L <- nchar(probes$seq_a[i])
  p <- flank + 1L                      # the SNP, 1-based within ctx
  covers <- probes$design[i] == "I"    # a Type I probe's 3' base IS the SNP
  # Window of plus-strand sequence the probe would occupy under each
  # hypothesis, and the sequence the probe must then equal.
  win_plus  <- if (covers) substr(ctx, p, p + L - 1L) else substr(ctx, p + 1L, p + L)
  win_minus <- if (covers) substr(ctx, p - L + 1L, p) else substr(ctx, p - L, p - 1L)
  # Template plus: probe complements the plus strand, so it reads as its
  # reverse complement. Template minus: the probe is plus-strand-like.
  skip <- if (covers) L else integer(0)
  s_plus  <- bis_score(probes$seq_a[i], revcomp(win_plus), skip)
  s_minus <- bis_score(probes$seq_a[i], win_minus, skip)
  tibble(template_strand = if (s_plus >= s_minus) "+" else "-",
         align_score = round(max(s_plus, s_minus), 4),
         align_margin = round(abs(s_plus - s_minus), 4),
         ref_plus = substr(ctx, p, p))
}))
probes <- bind_cols(probes, placed)

bad <- probes$align_score < opt$min_score
if (any(bad)) {
  message("    !! ", sum(bad), " probe(s) did not place at >= ", opt$min_score,
          " and are left out: ",
          paste(probes$probe_id[bad], " (", probes$align_score[bad], ")",
                sep = "", collapse = ", "))
  message("       Check that --sites and --ref are the same genome build.")
  probes <- probes[!bad, , drop = FALSE]
}
if (!nrow(probes)) stop("no probe placed on ", opt$ref)
message("    placed ", nrow(probes), " probe(s); score ",
        sprintf("%.3f-%.3f", min(probes$align_score), max(probes$align_score)),
        ", strand ", sum(probes$template_strand == "+"), " plus / ",
        sum(probes$template_strand == "-"), " minus")

# ---- 4. what the beta counts -------------------------------------------
message("==> 4/4  deriving beta polarity and the bisulfite confound")
chem <- probes %>%
  rowwise() %>%
  mutate(
    # The reference base as the extension reaction sees it.
    ref_tmpl = if (template_strand == "+") ref_plus else comp(ref_plus),
    # Type I carries both alleles in its two probe sequences, so the pair is
    # read off directly. Type II has no allele-specific sequence; the pair is
    # taken to be the reference base and its transition partner, which the
    # Type I agreement below and 02's REF/ALT check both test.
    tmpl_a = if (design == "I") comp(last_base(seq_a)) else ref_tmpl,
    tmpl_b = if (design == "I") comp(last_base(seq_b)) else unname(transition(ref_tmpl)),
    # minfi takes M from Green for Type II -- a C or G incorporated, so a G on
    # the template -- and from AddressB for Type I, whose 3' base pairs with
    # the template base complementary to it.
    high_tmpl = if (design == "II") {
      if (setequal(c(tmpl_a, tmpl_b), c("A", "G"))) "G" else "C"
    } else comp(last_base(seq_b)),
    low_tmpl = setdiff(c(tmpl_a, tmpl_b), high_tmpl)[1],
    # A C/T pair at the extension position cannot be genotyped after bisulfite
    # treatment: the C allele converts to T wherever it was unmethylated.
    confounded = setequal(c(tmpl_a, tmpl_b), c("C", "T")),
    is_transition = identical(unname(transition(tmpl_a)), tmpl_b),
    ref_in_pair = ref_tmpl %in% c(tmpl_a, tmpl_b),
    # Back to the + strand, which is how every VCF in this pipeline names
    # alleles. These two columns are what 02 orients on.
    high_beta_allele = if (template_strand == "+") high_tmpl else comp(high_tmpl),
    low_beta_allele = if (template_strand == "+") low_tmpl else comp(low_tmpl)) %>%
  ungroup() %>%
  mutate(ref_allele = ref_plus,
         alt_allele = ifelse(high_beta_allele == ref_plus, low_beta_allele,
                             high_beta_allele))

# Checks, loud rather than silent. A Type I probe states both of its alleles,
# so if the transition assumption were wrong these are where it shows.
odd <- chem %>% filter(!is_transition | !ref_in_pair)
if (nrow(odd)) {
  message("    !! ", nrow(odd), " probe(s) whose alleles are not a transition ",
          "pair containing the reference base:")
  print(as.data.frame(odd %>%
    select(array_type, probe_id, design, template_strand, ref_tmpl, tmpl_a, tmpl_b)))
  message("       These are written with confounded/polarity as derived, but ",
          "02 will flag them")
  message("       against the sequencing REF/ALT. Check the coordinate first.")
}
n_tI <- sum(chem$design == "I")
message("    Type I probes stating both alleles: ", n_tI, ", of which ",
        sum(chem$design == "I" & chem$is_transition & chem$ref_in_pair),
        " are a transition pair containing the reference base")
message("    bisulfite-confounded (C/T at the extension position): ",
        sum(chem$confounded), " of ", nrow(chem))
if (any(chem$confounded)) {
  message("       02 drops these unless --allow_confounded is passed: a C/T ",
          "readout mixes")
  message("       genotype with methylation and cannot be scored as either.")
}
dis <- chem %>%
  group_by(array_type, rsid) %>%
  filter(n() > 1L, n_distinct(high_beta_allele) > 1L) %>%
  ungroup()
if (nrow(dis)) {
  message("    !! replicate probes disagreeing on polarity at ",
          n_distinct(dis$rsid), " site(s) -- 02 orients each probe before ",
          "collapsing, so this is handled, but it is worth knowing")
}

# How far each row's polarity has actually been tested against sequencing,
# rather than only derived. Every platform's Type I probes have now been
# checked against matched WGS; Type II probes carry no allele-specific
# sequence, so their polarity follows from the colour channel alone and there
# was never a per-probe choice to get wrong.
#   wgs_verified  agreed with matched WGS in every donor checked
#   wgs_corrected agreed only after the EPICv1 AddressA/B swap above
#   derived       no sequencing check needed (Type II)
n_donors <- c(`450k` = 5L, EPICv1 = 16L, EPICv2 = 3L)
# Whether this probe's manifest A/B orientation is the one 450k uses at the
# same site. FALSE is not a fault -- EPICv2 is FALSE at 20 of its 24 Type I
# probes and is correct throughout -- it is the flag for "this platform's
# probe differs here", which is what the EPICv2 Manifest_probe_match
# annotation would have told us had it covered rs probes.
ab_450k <- chem %>% filter(array_type == "450k", design == "I") %>%
  select(rsid, ab_450k = ab_3prime) %>% distinct(rsid, .keep_all = TRUE)
out <- chem %>%
  left_join(ab_450k, by = "rsid") %>%
  mutate(ab_matches_450k = ifelse(design == "II" | is.na(ab_450k), NA,
                                  ab_3prime == ab_450k),
         verified = case_when(
    design == "II"                      ~ "derived",
    array_type == "EPICv1"              ~ "wgs_corrected",
    TRUE                                ~ "wgs_verified"),
    n_donors_checked = ifelse(design == "II", NA_integer_,
                              unname(n_donors[array_type]))) %>%
  transmute(array_type, probe_id, rsid, chrom, pos, design,
            template_strand, ref_allele, alt_allele,
            high_beta_allele, low_beta_allele,
            template_alleles = paste0(pmin(tmpl_a, tmpl_b), "/", pmax(tmpl_a, tmpl_b)),
            confounded, verified, n_donors_checked, ab_3prime,
            ab_matches_450k, align_score, align_margin) %>%
  arrange(array_type, match(sub("^chr", "", chrom),
                            c(as.character(1:22), "X", "Y", "M")), pos, probe_id)

# The header is the provenance: this table is only valid for the build, the
# beta definition and the manifest versions it was derived from.
mani_version <- function(a) {
  pkg <- paste0(array_names[[a]], "manifest")
  if (requireNamespace(pkg, quietly = TRUE)) {
    paste0(pkg, " ", as.character(utils::packageVersion(pkg)))
  } else NULL
}
header <- c(
  "# Illumina rs identity-probe chemistry, derived by scripts/lib/make_probe_chemistry.R",
  "# Regenerate with that script; do not edit by hand.",
  paste0("# generated: ", format(Sys.Date())),
  paste0("# genome build: GRCh38, from ", basename(opt$ref)),
  paste0("# coordinates: ", basename(opt$sites)),
  "# beta definition: minfi::getSnpBeta (Type I M = AddressB; Type II M = Green)",
  paste0("# manifests: ",
         paste(Filter(Negate(is.null),
                      lapply(unique(out$array_type), mani_version)), collapse = "; ")),
  paste0("# minfi ", as.character(utils::packageVersion("minfi")),
         "; R ", getRversion()),
  "#",
  "# high_beta_allele  the + strand base a high beta reports; low_beta_allele the other.",
  "#                   Orientation against any VCF follows from these two, so nothing",
  "#                   here depends on a cohort.",
  "# confounded        TRUE where the extension reaction sees C/T, which bisulfite",
  "#                   treatment makes ungenotypable. FALSE for every probe on",
  "#                   450k, EPICv1 and EPICv2.",
  "# verified          how far the polarity was tested, not merely derived:",
  "#                   wgs_verified  matched WGS agreed in every donor checked",
  "#                   wgs_corrected agreed only after the EPICv1 AddressA/B swap",
  "#                   derived       Type II; polarity is the colour channel, so",
  "#                                 there is no per-probe choice to get wrong",
  "# n_donors_checked  donors with matched WGS behind that verdict.",
  "# ab_3prime         the manifest's own ProbeSeqA/ProbeSeqB 3' bases, AS SHIPPED,",
  "#                   before the EPICv1 correction. Type I only.",
  "# ab_matches_450k   whether that orientation is the one 450k uses at the same",
  "#                   site. FALSE is not a fault -- EPICv2 is FALSE at 20 of its",
  "#                   24 Type I probes and is correct throughout -- it flags that",
  "#                   this platform's probe differs there. Stands in for EPICv2's",
  "#                   Manifest_probe_match, which does not cover rs probes.",
  "# template_strand   the strand the probe anneals to, and so the strand the",
  "#                   single-base extension reads."
)
con <- file(opt$out, "w")
writeLines(header, con)
utils::write.table(out, con, sep = "\t", quote = FALSE, row.names = FALSE,
                   col.names = TRUE)
close(con)
message("    wrote ", opt$out, " (", nrow(out), " probes, ",
        n_distinct(out$rsid), " sites, ",
        n_distinct(out$array_type), " array type(s))")
