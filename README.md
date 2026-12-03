# CNH Multimodal Identity Checker

Checks that a methylation array sample and a sequencing sample came from the
same donor, so mislabelled or swapped samples are caught before they reach
downstream analyses.

## What it does

Illumina methylation arrays carry a small panel of `rs` probes that genotype
common SNPs instead of measuring methylation: 65 on 450k, 59 on EPICv1 and 65
on EPICv2, of which 57 are shared. Those genotypes are the array's fingerprint
of the donor. The pipeline calls the same sites out of the sequencing data,
puts both sides on GRCh38 as VCFs, and compares them genotype by genotype.

Two numbers come out of each comparison:

* **het_agree** — agreement on heterozygous vs homozygous
* **concordance** — exact agreement of the ALT dosages (0, 1, 2), over the
  sites whose orientation could be settled

`het_agree` is the one the verdict is made on, and the one the best match is
ranked by. The array reports allele dosage but cannot say on its own which
homozygote carries the reference allele, so the 0/0 and 1/1 labels have to be
oriented before a dosage means anything; `het_agree` is invariant to that
labelling and `concordance` is not. Orientation is read off the probe
chemistry — see *Orientation, and the bisulfite problem* below — so every
placed site is oriented and `n_sites_oriented` normally equals `n_sites`. A
site whose sequencing `REF`/`ALT` names different alleles from the ones its
probe distinguishes is marked `INFO/FLIP=.` by `02` and left out of
`concordance` by `03` rather than forced.

A true match therefore scores the same on both: on the two known matched
pairs in the test set, `concordance` equals `het_agree` exactly (0.967 and
0.932), every residual disagreement being a real genotype difference rather
than a labelling error. A `concordance` well below `het_agree` now means a
coordinate or panel problem at specific sites, not a failure of the method.

### Orientation, and the bisulfite problem

A beta does not say which allele it counts, and the two possible answers give
opposite homozygotes. This used to be settled per site by asking which
orientation put the array's allele frequency closer to the sequencing
cohort's. That was never better than a guess — on this cohort it agreed with
the chemistry at 105 of 186 sites, which is a coin toss — and at a SNP near
MAF 0.5 the two orientations are indistinguishable by construction.

It is now read off the chemistry instead. An Infinium probe anneals to one
strand of bisulfite-converted DNA, and which strand that is fixes which
allele a high beta reports. Because a probe is the reverse complement of a
converted template it is G-poor in a specific, checkable way, so aligning the
probe sequence back to GRCh38 under that rule recovers the strand outright.
All 189 `rs` probes across the three platforms place at a perfect match.

Polarity then follows from the design type, and it is not uniform: a Type II
probe reads green for a template `G`, so a high beta is a template `G`,
whereas a Type I probe's alleles are built into its two probe sequences and
`minfi` takes `AddressB` as the methylated channel — which runs template-`A`
on 450k, template-`G` on EPICv1 and both on EPICv2. Anything that assumed one
rule for all three would be wrong on two of them.

**The bisulfite confound.** A C/T SNP read on the strand carrying the C
cannot be genotyped after bisulfite treatment at all: an unmethylated C
allele converts to T and reads as the T allele, so the probe measures
methylation and genotype together and separates neither. The escape is that
every `rs` SNP is a transition, so the same SNP presents as A/G on the other
strand, where the chemistry touches neither allele — and Illumina designs the
probe onto that strand. **This is checked rather than assumed**: the
`confounded` column is `FALSE` for all 189 probes on 450k, EPICv1 and EPICv2.
It is kept because a future platform is not bound by what these three did,
and `02` drops a confounded probe unless `--allow_confounded` is passed,
since such a probe cannot be scored as either thing.

The allele-frequency comparison survives as a cross-check rather than a
decision. Where a site carries at least `--min_flip_seq` sequencing genotypes
and clears `--flip_margin`, a disagreement with the chemistry is reported and
marked `INFO/AFCHK=1` — it points at a wrong coordinate or a stale table, and
does not change the call.

#### The chemistry table

`outputs/array_rs_probe_chemistry.tsv` holds the result: one row per probe, with
the strand it anneals to, the plus-strand allele a high beta reports, the
allele pair presented to the extension reaction, and the `confounded` flag.

Every column is a property of the probe design and the chemistry. Nothing in
it depends on a cohort, a sample or a CRAM, so **the same table serves any
450k/EPICv1/EPICv2 dataset** — orientation against a given VCF is derived per
run by comparing `high_beta_allele` to whatever `REF`/`ALT` that VCF names.

It is generated once per platform, not per run:

```
Rscript scripts/lib/make_probe_chemistry.R \
  --sites data/SNP_hg38_liftover_wChr_plus_methyl.bed \
  --ref data/Homo_sapiens_assembly38.fasta \
  --out outputs/array_rs_probe_chemistry.tsv
```

Its header records what it is pinned to, and each of these means regenerate
it: the **genome build** (strand is near-always preserved across a liftover,
but not guaranteed); the **beta definition**, `minfi::getSnpBeta` — a
different upstream extractor such as SeSAMe could invert the polarity; the
**manifest package versions**, since probe membership and the EPICv2 probe
suffixes move between releases; and the **array types covered**, since a new
platform needs a regeneration run rather than an edit. `02` refuses to run if
the table's coordinates disagree with the panel BED, and reports any measured
probe the table does not cover.

Note that the dbSNP allele columns in
`data/SNP_hg38_liftover_wChr_plus_methyl.bed` are **wrong for many of the
appended array sites** (it has `rs845016` as C/A, `rs7746156` as T/A,
`rs11249206` as C/G, where the sequencing data says C/T, T/C and C/T). All 65
array sites are transitions. `02` names alleles from the sequencing VCFs and
falls back to the chemistry table's reference base, never to those columns.

Neither NGSCheckMate nor somalier can do this comparison, even though both are
in the image. Each matches on its own fixed panel, and NGSCheckMate's 20,920
GRCh38 sites overlap the array's 65 `rs` probes at exactly **one** site
(rs3818562). Appending the 64 missing ones to its panel fixes what gets
*called*, which is what `data/SNP_hg38_liftover_wChr_plus_methyl.bed` is, but
their correlation thresholds are calibrated on ~21,000 sites and mean nothing
at 65. So the calling uses their panel and the comparison is done here.

The docker image carries everything both sides need: `bcftools`/`samtools`
for the sequencing side, R with `minfi`, the 450k/EPIC/EPICv2 manifests,
`arrow` and `tidyverse` for the methylation side, and `somalier` and
`NGSCheckMate` for sequencing-to-sequencing work, which this pipeline does
not do.

## To reproduce the code in this repository:

1. Clone the repository
```
git clone git@github.com:childrens-bti/cnh-multimodal-identity-checker.git
```

2. Pull the docker container:
```
docker pull pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest
```
NOTE: if running on a Mac with Apple Silicon chip (M1-M4), please add `--platform linux/amd64`.

3. Start the docker container, from the `cnh-multimodal-identity-checker` folder, run:
```
docker run --platform linux/amd64 --name <CONTAINER_NAME> -d -e PASSWORD=ANYTHING -p 8787:8787 -v $PWD:/home/rstudio/cnh-multimodal-identity-checker pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest
```
NOTE: if running on an EC2 instance and using port 80 for RStudio Server, use `-p 80:8787`.

4. To execute shell within the docker image, from the `cnh-multimodal-identity-checker` folder, run:
```
docker exec -ti <CONTAINER_NAME> bash
```

RStudio Server will be available at `localhost:8787`, or at your EC2 IP if running on an EC2 instance.

## Command line tools in the image

| Tool | Version | Notes |
| --- | --- | --- |
| `somalier` | 0.3.7 | needs a sites VCF and matching reference FASTA, mounted at runtime |
| `ncm`, `ncm_fastq`, `ncm_vaf` | NGSCheckMate v1.0.1 | wrappers around `ncm.py`, `ncm_fastq.py` and `vaf_ncm.py`; SNP panels are at `$NCM_SNP_DIR`. For BAM input, set `NCM_REF` to the reference FASTA |
| `bcftools`, `samtools`, `bgzip`, `tabix` | 1.25 | |

### Below is the level one directory structure listing the analyses and data files used in this repository

```
.
├── data                     # All inputs: the SNP panel BED and chromosome
│                            #   list, the reference FASTA, and the cram/,
│                            #   vcfs/ and methylation-snps/ directories
├── Dockerfile
├── envs                     # Conda environments with tools for local testing
├── main_workflow.cwl        # Main workflow wrapper
├── manifests                # Intermediate manifest files
├── outputs                  # Workflow output files
├── params                   # Workflow input parameter yaml files
├── scripts                  # The three pipeline steps, plus:
│   ├── data                 #   helpers that fetch inputs from S3
│   └── lib                  #   shared readers, sourced not run, plus
│                            #   make_probe_chemistry.R, run once per platform
├── tools                    # CWL CommandLineTool definitions
├── workflows                # CWL workflows/subworkflows
├── LICENSE
└── README.md
```

## Getting the inputs

Everything except the CRAMs is staged in an open-access S3 prefix and can be
pulled in one go.

**The CRAMs are deliberately not there.** That prefix is public, and some of
the CRAMs are germline, so they stay in the private harmonised bucket and are
fetched separately with their own script and an authorised session. Do not
copy them into the open-access prefix.

### Test data and input files

```
aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/ \
  --profile cnh-sso --exclude "*methyl-snp*"

aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/methylation-snps/ \
  --profile cnh-sso --exclude "*" --include "*methyl-snp*"
```

12 objects, 3.0 GiB, almost all of it the reference FASTA:

| Object | Goes to | What it is |
| --- | --- | --- |
| `Homo_sapiens_assembly38.fasta` + `.fai` | `data/` | the alignment reference, 3.2 GB |
| `SNP_hg38_liftover_wChr_plus_methyl.bed` | `data/` | the combined SNP panel |
| `chr_list.txt` | `data/` | contigs to call over |
| `test-*-methyl-snp{s,-p-values}.parquet` | `data/methylation-snps/` | the `rs` probe betas and detection p-values, six files, one pair per array type |
| `vcf_sample_map.tsv` | `data/` | bioassay to donor and assay type, which supplies the `seq_assay` column |

The objects sit flat at the prefix, so the two commands split them: the
parquets into `data/methylation-snps/`, everything else into `data/`. The syncs only transfer what changed, so they
are cheap to re-run.

#### Where the methylation data comes from

The `rs` probe parquets are the identity-SNP panel extracted during
methylation preprocessing, covering the **OpenPedCan test methylation
dataset** plus a number of **Rare Brain Tumor** samples — 43 array samples in
all, 12 on 450k, 14 on EPICv1 and 17 on EPICv2. Producing them from IDATs is
a separate job, handled by the methylation preprocessing tool rather than
here; this pipeline takes the parquet pair as given.

Not in that prefix: the CRAMs, for the reason above.

### Sequencing: CRAMs from S3

These come from the private harmonised bucket, never the open-access prefix.

`scripts/data/fetch_crams.sh` downloads the CRAMs and, where S3 has one, the
`.crai` beside it. It needs a valid SSO session (`aws sso login --profile
cnh-sso`) but no other tooling, so it can be run on the host.

```
bash scripts/data/fetch_crams.sh --dry-run    # resolve and show sizes, download nothing
bash scripts/data/fetch_crams.sh              # fetch
```

The default sample set is listed at the top of the script; `--bioassay
BA_XXXXXXXX` (repeatable) replaces it, and `--dest DIR` moves the destination
from `data/cram`. Anything already complete on disk is skipped, so
re-running is cheap.

Two things the script handles that are easy to get wrong by hand. Some
bioassays have **two** CRAM objects in S3, an earlier one with no index and a
later one — it always resolves the newest. And some have **no CRAM at all**,
only called VCFs and annotation products; those are reported and skipped
rather than silently omitted.

### Indexing

Most CRAMs in the bucket have no `.crai`, and step `01` cannot run without
one: it calls `bcftools mpileup -r <chr>` per chromosome in parallel, which
needs the index to seek. Downloading and indexing are deliberately separate,
so a missing samtools cannot interrupt a long download.

```
scripts/data/index_crams.sh
```

Run it inside the container, since it needs samtools. It skips anything
already indexed, so it is safe to re-run; `--force` rebuilds and `--jobs N`
sets the thread count. Indexing needs no reference FASTA, reads each CRAM
once, and writes a few MB — a couple of minutes for a 20–30 GB file.

### Reference genome

Step `01` needs **`Homo_sapiens_assembly38.fasta`** — the Broad / Kids First
GRCh38 build, including the ALT contigs, about 3.2 GB.

**Get it from the CAVATICA project**, not from a public mirror. The RBT CRAMs
were produced by the Kids First alignment workflow on CAVATICA against the
copy sitting at `/sbgenomics/Projects/<project-id>/Homo_sapiens_assembly38.fasta`,
and that is the copy that is known to match. Download it to `data/`
alongside the CRAMs.

It has to be that exact FASTA, not merely some GRCh38. CRAM is
reference-compressed: the reads are stored as differences from the reference,
so decoding needs the same sequence the aligner used, byte for byte. Each
`@SQ` line in the CRAM header carries an `M5` checksum of its contig, and
`samtools`/`bcftools` will refuse or silently produce wrong bases if those do
not match. A GENCODE or UCSC GRCh38 FASTA differs in contig set, naming and
soft-masking and will not work, even though it is the same assembly.

To see what a CRAM expects:

```
samtools view -H data/cram/<sample>.cram | grep '^@SQ' | head -1
```

The `.fai` index is built automatically on first use if it is missing, which
takes about a minute.

### Chromosome list

`data/chr_list.txt` is one contig per line and sets what step `01` calls
over. It also came from the CAVATICA project. The current list is 23 entries,
`chr1`–`chr22` and `chrX`. No `chrY`, and no ALT contigs — which means the 6
panel sites on `chr1_KI270766v1_alt` and `chr19_KI270938v1_alt` are not
called. That is harmless, and matches how the existing cohort VCFs were
produced.

### Methylation

The `rs` probe betas come from the methylation preprocessing tool as a parquet
pair per array type, currently staged in `data/methylation-snps/`:

```
<prefix>-<array>-methyl-snps.parquet          minfi::getSnpBeta()
<prefix>-<array>-methyl-snp-p-values.parquet  detection p-values
```

They come down with the sync above — see *Where the methylation data comes
from*.

## Why only WGS works

The comparison needs the sequencing data to cover the array's 65 `rs` sites.
WGS does; **WXS and RNA-Seq effectively do not**, and no change of settings
will fix that.

Those 65 probes were chosen by Illumina as common SNPs in CpG contexts across
the genome, with no regard for exons. Intersecting them with five exome
capture manifests, each padded by 100 bp:

| Capture kit | Array `rs` sites covered |
| --- | --- |
| TruSeq exome | 1 / 65 |
| xGen exome research panel | 1 / 65 |
| S07604715 | 1 / 65 |
| Agilent v4 | 1 / 65 |
| Ashion exome v2 | 1 / 65 |

The one site is rs3818562, a missense variant in *EPS8L3* — which is also the
single site NGSCheckMate's panel already shared, for the same reason: it is in
an exon. RNA-Seq is the same or worse, since a site also has to be expressed.
Observed shared-site counts bear this out: WGS samples share 58–62 of 65,
while WXS lands at 1–2 and RNA-Seq at 1–3.

This matters because a one-site comparison agrees perfectly about a third of
the time. Left unguarded, a WXS sample scores `het_agree` 1.0 and outranks a
genuine 60-site WGS match. `--min_sites` exists to stop that: pairs below it
are called `insufficient_sites`, and are set aside *before* the best hit is
chosen rather than after.

The route around it is to go through the sequencing side. The NGSCheckMate
panel *was* selected to sit in exonic sequence — ~93% of its 20,984 sites are
exome-captured — so WXS and RNA-Seq can be compared against a WGS sample on
those sites, and a WGS sample can be compared against the array on the 65.
That chain is not part of this pipeline.

## The pipeline

Three steps, driven by `scripts/00-run-identity-check.sh`.

**Every path the pipeline touches is declared in one block at the top of
`00-run-identity-check.sh`** and passed to the steps explicitly. The steps
have no built-in locations and refuse to run without being told where things
are, so that file is the only one to edit when inputs move.

| Step | Does | Reads | Writes |
| --- | --- | --- | --- |
| `01-call-seq-vcf.sh` | `bcftools mpileup`/`call` over the SNP panel | a CRAM, the reference FASTA, `data/SNP_hg38_liftover_wChr_plus_methyl.bed` and `data/chr_list.txt` | `data/vcfs/<bioassay>.bcf.called.vcf` |
| `02-methyl-snps-to-vcf.R` | calls genotypes from the `rs` probe betas, places them on GRCh38, orients them from the probe chemistry | the `-methyl-snps` / `-methyl-snp-p-values` parquet pair, `outputs/array_rs_probe_chemistry.tsv`, and the sequencing VCFs | `outputs/<array>-methyl-snp-genotypes.hg38.vcf`, `outputs/array_rs_sites.bed` |
| `03-compare-vcfs.R` | calls every array x sequencing pair, and optionally every array pair | both sets of VCFs | `outputs/identity_all_matches.tsv`, `outputs/identity_array_pairs.tsv` |

### Running it

From the repo root, inside the container (it needs `bcftools`, `samtools`
and R):

```
scripts/00-run-identity-check.sh
```

Step `01` is slow, so a CRAM whose VCF already exists in `--vcf-dir` is
skipped. Add a CRAM to `data/cram` and it is picked up on the next run.

**Step `03` exits non-zero if any sequencing VCF yields no usable genotype at
the panel sites**, and refuses to run at all if `bcftools` cannot read one.
A sample that never reaches the comparison has not been identity-checked, and
an absence in the table reads like "not submitted" rather than "never
checked" — which is exactly how a swapped sample clears a QC gate. Such
samples are still written out, with `n_sites = 0` and `call = no_overlap`;
only the exit status says the run failed. Investigate the VCF (contigs, panel,
ploidy, compression) and rerun, or pass `--allow-empty-seq-samples` once you
know why it is empty.

| Flag | Does |
| --- | --- |
| `--assume-homref` | Treat an uncovered site as hom-ref. Off by default: absent sites would otherwise be filled with 0 and agreement manufactured out of missing data. Even when passed it is applied only to samples the manifest calls WGS, and only where the caller emitted no record at all — a `./.` or multi-allelic call is a refusal, not a reference call |
| `--min-depth N` | Set aside a sequencing genotype whose `FORMAT/AD` totals fewer than N reads (default 6; 0 disables). Genotypes with no AD are kept and counted separately |
| `--allow-empty-seq-samples` | Exit 0 even when a sequencing sample produced no usable genotype. Without it that is a failure — see below |
| `--with-call` | Recall every CRAM even if a VCF exists. Needed when a VCF predates the current panel BED — a stale VCF is not detected automatically |
| `--array-vs-array` | Also compare the methylation arrays against each other, which is how a duplicate or relabelled array sample shows up |
| `--probe-chemistry FILE` | Where the probe chemistry table lives (default `outputs/array_rs_probe_chemistry.tsv`). `00` refuses to start without it |
| `--cram FILE` | Call one CRAM instead of everything in `data/cram` |
| `--jobs N` | Chromosomes called in parallel in step `01` (default 8) |

A first run on a new CRAM therefore looks like:

```
# on the host; both only need an SSO session
aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/ \
  --profile cnh-sso --exclude "*methyl-snp*"
aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/methylation-snps/ \
  --profile cnh-sso --exclude "*" --include "*methyl-snp*"
bash scripts/data/fetch_crams.sh

# from here on, inside the container
scripts/data/index_crams.sh
scripts/00-run-identity-check.sh --array-vs-array
```

### Reading the output

`identity_all_matches.tsv` is the whole array-vs-sequencing answer, in one
file: every array sample against every sequencing sample found in
`--vcf-dir` — WGS, WXS and RNA-Seq alike — including samples that produced no
usable genotype, which appear with `n_sites = 0` rather than as missing rows.

Each row carries both bioassay ids, what each sample is (`Methylation
EPICv2`, `WGS`, `WXS`, `RNA-Seq`), the shared site count, `het_agree`,
`n_sites_oriented`, `concordance`, and a call.

Rows are grouped by array sample with the strongest hit first, and `rank`
says where a pair sits within its group:

* **`rank = 1`** is that array sample's best hit, and `margin` beside it is
  its lead in `het_agree` over the runner-up — a thin margin is the
  difference between a real call and a coin toss. Filtering on `rank == 1`
  gives one row per array sample.
* **the rows below it** are the pairs that lost, kept rather than discarded,
  because a sample can legitimately match more than one sequencing sample: a
  tumour and its matched normal are the same donor, and the second hit is a
  finding, not a runner-up.

The site floor is applied *before* ranking, so a one-site pair agreeing
perfectly cannot take `rank = 1` from a genuine 60-site match.

`identity_array_pairs.tsv` is the equivalent for array-vs-array.

The call is made from the numbers alone, so it does not need donor ids:

| Call | Meaning |
| --- | --- |
| `MATCH` | `het_agree` >= `--match_at` (0.8) on at least `--tentative_sites_below` (40) sites, and >= `--tentative_het_below` (0.85) |
| `TENTATIVE_MATCH` | Clears `--match_at` but rests on fewer than 40 sites, or scores below 0.85. Real enough to follow up, not to act on alone |
| `MISMATCH` | `het_agree` below `--match_at` |
| `insufficient_sites` | Fewer than `--min_sites` (30) shared sites; no call attempted |
| `no_overlap` | No shared site at all, usually a sequencing sample with no usable genotype. Nothing has been established either way |

Those defaults are calibrated against a known truth set rather than guessed:
the test manifest contains four donors run on both EPICv1 and EPICv2 (GEO
`GSM9038234`–`41`). All four score `het_agree` 0.863–0.943 over 35–51 shared
sites, while the other 899 array pairs top out at **0.746** — a clean gap, so
0.8 separates them perfectly, and a site floor above 35 would discard a true
pair. Cross-array-type comparisons are limited to the probes both arrays
carry, which is why they share fewer sites than an array-vs-WGS comparison
(58–62 of 65).

That calibration is array-vs-array, and the same thresholds are applied to
array-vs-sequencing pairs, which carry a different error profile. They are
options for that reason: treat a call sitting near a threshold as a question,
not an answer.

`data/SNP_hg38_liftover_wChr_plus_methyl.bed` is the NGSCheckMate GRCh38 panel
(20,920 sites) with the 64 array `rs` sites it was missing appended, 20,984 in
all. The sequencing VCFs have to be called against this combined BED; called
against NGSCheckMate's panel alone they carry one array site and the
comparison has nothing to work with.

## Code Authors

Jessica Daggett ([@jessied2139](https://github.com/jessied2139))
