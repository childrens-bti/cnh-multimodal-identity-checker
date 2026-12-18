# CNH Multimodal Identity Checker

Checks that a methylation array sample and a sequencing sample came from the
same donor, so mislabelled or swapped samples are caught before they reach
downstream analyses.

## What it does

Illumina methylation arrays carry a small panel of `rs` probes that genotype
common SNPs instead of measuring methylation: 65 on 450k, 59 on EPICv1 and 65
on EPICv2, of which 57 are shared. Eight of them (six on EPICv1) are on chrX,
and those are called but not scored — see *chrX is counted, not scored* — so
the panel a pair is actually judged on is 57 sites on 450k, 53 on EPICv1 and
57 on EPICv2, 51 of them shared by all three. Those genotypes are the array's
fingerprint of the donor. The pipeline calls the same sites out of the sequencing data,
puts both sides on GRCh38 as VCFs, and compares them genotype by genotype.

Two numbers come out of each comparison:

* **het_agree** — agreement on heterozygous vs homozygous
* **concordance** — exact agreement of the ALT dosages (0, 1, 2), over the
  sites whose orientation could be settled

A MATCH has to clear a threshold on **both**, and the best match is *ranked*
on `het_agree` alone. The array reports allele dosage but cannot say on its own which
homozygote carries the reference allele, so the 0/0 and 1/1 labels have to be
oriented before a dosage means anything; `het_agree` is invariant to that
labelling and `concordance` is not. Orientation is read off the probe
chemistry — see *Orientation, and the bisulfite problem* below — so every
placed site is oriented and `n_sites_oriented` always equals `n_sites`. A site
whose sequencing `REF`/`ALT` names different alleles from the ones its probe
distinguishes is marked `INFO/FLIP=.` by `02` rather than forced — and since
`02` has no oriented dosage to write there, it writes `./.`, so `03` reads no
genotype at that site and the site is left out of **both** scores, not only
`concordance`. `03` carries an orientation mask that would restrict
`concordance` alone, but no site ever reaches it unoriented, which is why
`n_sites_oriented` and `n_sites` are always equal in the committed tables. If
unoriented sites should count toward `het_agree`, `02` has to keep writing the
unoriented genotype; that is a change to `02`, not to `03`.

A true match therefore scores the same on both, and in the committed run it
does: on all 46 matched array-vs-sequencing pairs — 450k, EPICv1 and EPICv2
alike — `concordance` equals `het_agree` to the digit, every residual
disagreement being a real genotype difference rather than a labelling error.
A `concordance` well below `het_agree` now means a coordinate or panel
problem at specific sites, not a failure of the method. That is why
`concordance` is *required* for a MATCH rather than merely reported: it is
the only one of the two that can see an exclusion (see
*The blind spot, and `n_opposite_hom`*), and it is now trustworthy on all
three platforms.

How both numbers are arrived at, from genotype to score, is set out under
*How a pair is scored* below.

### Orientation, and the bisulfite problem

A beta does not say which allele it counts, and the two possible answers give
opposite homozygotes. This is read off the chemistry. An Infinium probe anneals to one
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

**EPICv1 Type I probes come out of `getSnpBeta` inverted, and are corrected
by hand.** Applying the `AddressB`-is-methylated rule above to EPICv1's 21
Type I `rs` probes gives the wrong allele at every one of them, so
`make_probe_chemistry.R` swaps `ProbeSeqA` and `ProbeSeqB` back for that
platform before reading anything off them.

This is measured, not reasoned. Against matched WGS, 450k is right at all 25
of its Type I probes (5 donors) and EPICv2 at all 24 (3 donors), while EPICv1
was wrong at all 21 (16 donors) — every Type I probe, no Type II probe, and
the same 21 sites in every donor. A second, independent check agrees: for a
donor arrayed on both platforms, the raw betas at these probes sum to about
1.0 (0.87–1.16 across the EPICv1/EPICv2 pairs), which is what an inverted
beta looks like.

What it is **not** is the manifest's A/B column order, which is the first
thing to suspect — EPICv1 is `T/C` at all 21 and EPICv2 is `T/C` at 20 of its
24, the same orientation with opposite outcomes. So it cannot be derived from
the sequences, and until someone establishes why `getSnpBeta` behaves this
way the correction is keyed to the platform. Two consequences worth stating:
the swap is an **empirical patch, not a rule**, so a new manifest release or
a different beta extractor needs it re-checked rather than inherited; and the
EPICv1 evidence is not independent of the correction derived from it, which
is why the 450k and EPICv2 columns — derived, never corrected, and right at
every probe — carry the weight.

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

`panel/array_rs_probe_chemistry.tsv` holds the result: one row per probe, with
the strand it anneals to, the plus-strand allele a high beta reports, the
allele pair presented to the extension reaction, and the `confounded` flag.

Four columns record how far each row has been tested rather than only
derived. `verified` is `wgs_verified` (agreed with matched WGS in every donor
checked — 450k and EPICv2 Type I), `wgs_corrected` (agreed only after the
EPICv1 swap above) or `derived` (Type II, which carries no allele-specific
sequence, so polarity follows from the colour channel and there was never a
per-probe choice to get wrong). `n_donors_checked` says on how many.
`ab_3prime` is the manifest's own A/B 3′ bases *before* any swap, and
`ab_matches_450k` whether this platform's Type I probe is oriented the way
450k's is at the same site — `FALSE` is not a fault (EPICv2 is `FALSE` at 20
of 24 and is correct throughout), it is the flag for "this platform's probe
differs here". Together they stand in for EPICv2's `Manifest_probe_match`
annotation, which does not cover the `rs` identity probes.

Every column is a property of the probe design and the chemistry. Nothing in
it depends on a cohort, a sample or a CRAM, so **the same table serves any
450k/EPICv1/EPICv2 dataset** — orientation against a given VCF is derived per
run by comparing `high_beta_allele` to whatever `REF`/`ALT` that VCF names.

It is generated once per platform, not per run:

```
Rscript scripts/lib/make_probe_chemistry.R \
  --sites panel/array_rs_sites.bed \
  --ref data/Homo_sapiens_assembly38.fasta \
  --out panel/array_rs_probe_chemistry.tsv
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

Note that the dbSNP allele columns in the old combined panel BED
(`SNP_hg38_liftover_wChr_plus_methyl.bed`, kept in the S3 prefix) are
**wrong for many of the appended array sites** (it has `rs845016` as C/A, `rs7746156` as T/A,
`rs11249206` as C/G, where the sequencing data says C/T, T/C and C/T). All 65
array sites are transitions. `02` names alleles from the sequencing VCFs and
falls back to the chemistry table's reference base, never to those columns. 
These ALT alleles were retrieved from Ensembl and can be updated.

## Why not NGSCheckMate or Somalier

Neither NGSCheckMate nor somalier can do this comparison, even though both are
in the image — and the reason is the thresholds, not the panels. Both *can* be
given custom sites (NGSCheckMate via `-bed`, somalier via `extract --sites` or
`find-sites`), so the 65 array probes could be handed to either. But their
match thresholds are calibrated on ~20,000 sites and on read depths, and
neither carries over to 65 array genotypes with no depth behind them.
NGSCheckMate's default 20,920 GRCh38 sites also overlap the array's 65 `rs`
probes at exactly **one** site (rs3818562), so neither tool would have
anything to match on by default either.

So the calling and the comparison are both done here, over the array's own
sites: `panel/array_rs_sites.bed`. `01` does not call the NGSCheckMate panel.
It used to — the sites BED was that panel with the 64 missing array sites
appended — but `03` only ever compares the 65 array sites, and calling the
other ~20,900 meant `bcftools` read every read in a ~50 GB CRAM to keep 65 of
them. Calling the array panel alone with `mpileup -R` seeks to those 65
positions through the `.crai` instead, which takes seconds rather than hours
and gives byte-identical genotypes at every one of them. If you need VCFs
that also feed NGSCheckMate, call that panel separately; do not widen this
one.

The docker image carries everything both sides need: `bcftools`/`samtools`
for calling identity-SNP genotypes off the sequencing data, and R with
`minfi`, the 450k/EPIC/EPICv2 manifests, `arrow` and `tidyverse` for the
methylation side. The comparison itself is this repository's own R code
(`03-compare-vcfs.R`), alongside `SNPRelate`, `omicsPrint` and `ewastools`
for genotype work in R; dedicated concordance tools -- `somalier`,
`NGSCheckMate` and `bcftools gtcheck` -- are out of scope and are not in the
image.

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
| `bcftools`, `samtools`, `bgzip`, `tabix` | 1.25 | installed under `/opt/htslib`, first on `PATH`; built with libcurl, so CRAMs and references can be read straight off a bucket |

### Below is the level one directory structure listing the analyses and data files used in this repository

```
.
├── data                     # Downloaded inputs: the reference FASTA, and the
│                            #   cram/, vcfs/ and
│                            #   methylation-snps/ directories
├── panel                    # Committed: the 65 rs sites BED and the probe
│                            #   chemistry table. Properties of the arrays,
│                            #   not of a cohort, so shared by every run
├── Dockerfile
├── envs                     # Conda environments with tools for local testing
├── manifests                # Intermediate manifest files
├── outputs                  # Workflow output files
├── params                   # Workflow input parameter yaml files
├── scripts                  # The three pipeline steps, plus:
│   ├── data                 #   helpers that fetch inputs from S3
│   └── lib                  #   shared readers, sourced not run, plus
│                            #   make_probe_chemistry.R, run once per platform
├── tools                    # CWL CommandLineTool definitions
├── workflows                # CWL workflows/subworkflows, including multimodal-identity-check.cwl
├── LICENSE
└── README.md
```

## Running with CWL

[`workflows/multimodal-identity-check.cwl`](workflows/multimodal-identity-check.cwl) wraps the analysis scripts as individual
CWL tools, scatters sequencing calls over CRAMs and array conversions over cohort
prefixes, then compares all samples together. See [the CWL guide](workflows/README.md)
for the graph, tool mappings, input requirements, and validation status. Start with
[`params/identity-check.example.yml`](params/identity-check.example.yml).

```bash
cwltool --validate workflows/multimodal-identity-check.cwl
cwltool --parallel --outdir outputs/cwl workflows/multimodal-identity-check.cwl params/identity-check.example.yml
```

Edit the example's input paths before running. The CWL tools use the project Docker
image and bundle only their required scripts and shared R library using `$include`.

## Getting the inputs

Everything except the CRAMs is staged in an open-access S3 prefix and can be
pulled in one go.

**The CRAMs are deliberately not there.** That prefix is public, and some of
the CRAMs are germline, so they stay in the private harmonised bucket and are
fetched separately with their own script and an authorised session. Do not
copy them into the open-access prefix.

### Test data and input files

Two commands split the download so that the methylation SNPs are downloaded into the correct subdirectory: 

```
aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/ \
  --profile cnh-sso --exclude "*methyl-snp*"

aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/methylation-snps/ \
  --profile cnh-sso --exclude "*" --include "*methyl-snp*"
```

12 objects, 3.0 GiB:

| Object | Goes to | What it is |
| --- | --- | --- |
| `Homo_sapiens_assembly38.fasta` + `.fai` | `data/` | the alignment reference, 3.2 GB |
| `test-*-methyl-snp{s,-p-values}.parquet` | `data/methylation-snps/` | the `rs` probe betas and detection p-values, six files, one pair per array type |
| `combined_seq_manifest.tsv` | `data/` | bioassay to assay type, which supplies the `seq_assay` column |

The panel itself is **not** downloaded — it is committed, in `panel/`:

| File | What it is |
| --- | --- |
| `panel/array_rs_sites.bed` | the 65 `rs` identity sites on GRCh38. `01` calls these; `02` places the probes on them |
| `panel/array_rs_probe_chemistry.tsv` | what each probe's beta counts, per platform; `02` orients on it |

Both describe the arrays rather than any cohort, so they are shared by every
run and deliberately independent of `--out-dir`: pointing `--out-dir` at a
fresh directory to keep a new run separate must not make the run unable to
start. Neither is rebuilt per run. `panel/array_rs_probe_chemistry.tsv` is
regenerated only when the platform, manifest, genome build or beta definition
changes, with `scripts/lib/make_probe_chemistry.R`.

`SNP_hg38_liftover_wChr_plus_methyl.bed` and `chr_list.txt` are no longer
used by the pipeline — the first was the NGSCheckMate panel `01` used to
call, the second the contig list it looped over. Both went when `01` switched
to one `mpileup -R` pass over the array sites, and the BED is no longer
carried in `data/`. Both remain in the S3 prefix for anyone reproducing the
older runs.


#### Where the methylation data comes from

The `rs` probe parquets are the identity-SNP panel extracted during
methylation preprocessing, covering the **OpenPedCan test methylation
dataset** plus a number of **Rare Brain Tumor Program** samples — 64 array
samples in all, 17 on 450k, 30 on EPICv1 and 17 on EPICv2. Producing them from IDATs is
a separate job, handled by the methylation preprocessing tool rather than
here; this pipeline takes the parquet pair as given.

Not in that prefix: the CRAMs, for the reason above.

### Sequencing: CRAMs from S3

These come from the private harmonised bucket.

`scripts/data/get_crams.sh` is the only script for this. It resolves the
newest CRAM for each bioassay and then takes one of two routes, decided by
whether S3 has a `.crai` beside that object:

| In S3 | Route | Cost |
|---|---|---|
| `.crai` present | **slice in place** through a presigned URL — only the reads over the panel sites come down | a few hundred KB |
| no `.crai` | **download whole, then index locally** — slicing seeks through the index, so without one there is no way to read just the panel sites | 40–58 GB |

Slicing is the normal case and whole downloads are the exception, not the
other way round. Either way the result is an indexed CRAM in `--dest`, and a
slice is an ordinary CRAM to the rest of the pipeline, so `00` reads both
from one `--cram-dir`.

It needs a valid SSO session (`aws sso login --profile cnh-sso`) and
`docker`, and runs **outside** the container on a **Linux host such as the
EC2 instance**, not on macOS: it uses GNU `stat -c` and `df --block-size`,
which the BSD versions shipped with macOS do not accept, so it stops there
even under `--dry-run`. It checks for them up front rather than failing part
way through a download. The host side does the S3 calls, because htslib
cannot read the SSO credential cache; the `samtools` work — slicing and
indexing both — runs in the project container, which the script starts
itself.

```
bash scripts/data/get_crams.sh --dry-run    # resolve, show the route per sample, transfer nothing
bash scripts/data/get_crams.sh              # slice or download into data/cram
```

With no arguments every bioassay found under the prefixes is taken.
`--bioassay BA_XXXXXXXX` (repeatable) and `--manifest FILE` (a TSV with a
`Bioassay_ID` column) narrow that, and may be combined. `--dest DIR` moves
the destination from `data/cram`, which is also where `00` looks by default, `--bed` names the sites, `--prefix`
(repeatable) replaces the prefix list, and `--jobs` sets how many slices run
at once. Anything already complete on disk is skipped, so re-running is
cheap, and a run that had a failure exits non-zero and names what is missing
rather than leaving a sample silently absent.

`--dry-run` prints the route and size per bioassay and the total still to
download. `--slices-only` takes the cheap route for everything that has an
index and skips the rest; the skipped samples are named, since they will be
absent from the results. The free-space check covers only the whole
downloads.

Three things the script handles that are easy to get wrong by hand.

**The harmonised CRAMs are spread across more than one prefix**, and the same
bioassay can appear under several of them — an earlier alignment in one, a
re-alignment in another. Every prefix in `PREFIXES` at the top of the script
is searched for every bioassay, so nothing is keyed to a particular sample.
(`BA_JE14QK92`, the RR90 normal/germline WGS, is at the bucket-root
`harmonized/` rather than under `rare-brain-tumor-program/`.)

**The newest object wins, and "newest" is the `_YYYYMMDD` stamp in the object
name**, not S3's `LastModified`, which a copy or a restore resets. This
matters beyond tidiness: a superseded alignment can carry an `@RG SM` tag
naming a *different donor*, and `bcftools mpileup` copies `SM` into the VCF,
which reports one donor's genotypes under another's name. `BA_P5G8YSWE` is
the case in this cohort — the 2025-05-03 alignment is tagged
`SM:BA_3QEZG9N8` (RR199's normal), and the current 2025-06-27 Sentieon
re-alignment, which is the one now scored, is tagged correctly.

**Some bioassays have no CRAM at all**, only called VCFs and annotation
products; those are reported and skipped rather than silently omitted.

#### Slicing instead of downloading

A whole WGS CRAM is 40–58 GB and the pipeline only ever pileups at the ~65
panel sites, so for a large cohort there is no reason to hold the CRAMs at
all. The Fisher NF1 set is 38 CRAMs, 1.84 TiB whole, on a 1.5 TB volume;
sliced it is about 10 MB, a few hundred KB per sample. That is why the
`.crai` route is the default and not an option to remember.

**The index decides the route, never which object is the right one.** The
newest CRAM wins whether or not it has an index: an older, indexed CRAM is
never preferred to a newer, unindexed one, because that would trade a 10 MB
download for exactly the `@RG SM` mix-up described above. A bioassay whose
newest CRAM has no `.crai` is downloaded whole and indexed here instead.

Which CRAM belongs to a bioassay is decided in
`scripts/data/lib/s3-crams.sh`, so the rule is in one place and the two
routes cannot end up on different files for one sample.

One thing to keep: the `samtools view` call uses `-M`. Without it `-L`
streams the entire object and filters as it goes — 10m23s and 46 GB of
egress for one sample here. With it the multi-region iterator seeks through
the `.crai` and the same 5,354 reads come out in 25s.

A sliced CRAM is a normal CRAM to the rest of the pipeline. Pass its
directory to `00` as another `--cram-dir`; the flag is repeatable, which is
how a cohort of whole CRAMs and a cohort of slices are scored into one table.

### Indexing

Most CRAMs in the bucket have no `.crai`, and step `01` cannot run without
one. Nothing to do by hand: a CRAM that comes down whole is indexed by
`get_crams.sh` as part of fetching it, and a sliced CRAM is indexed where it
is cut. Either way what lands in `--dest` is already usable by `01`, and the
run's closing listing says `indexed` or `NO INDEX` per file.

### Reference genome

Step `01` needs **`Homo_sapiens_assembly38.fasta`** — the Broad / Kids First
GRCh38 build, including the ALT contigs, about 3.2 GB. 
This came from CAVATICA and is the build the CRAMs were aligned to. 


To see what a CRAM expects:

```
samtools view -H data/cram/<sample>.cram | grep '^@SQ' | head -1
```

The `.fai` index is built automatically on first use if it is missing, which
takes about a minute.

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
Observed shared-site counts bear this out: in the committed run WGS samples
share 38–57 sites, against the 57 autosomal sites a 450k or EPICv2 array can
offer, while the two WXS samples land at 0–1 and are called `no_overlap` or
`insufficient_sites` throughout.

The committed cohort carries no RNA-Seq samples, but the RNA-Seq case was
measured separately on five PBTA libraries and comes out the same way: 0–5
usable sites against the 30 needed, on 49–143M reads at 71–93% unique
alignment, so it is coverage rather than depth. That experiment, its script
and its numbers are in [`rna-scope/`](rna-scope/).

## The pipeline

Three steps, driven by `scripts/00-run-identity-check.sh`.

**Every path the pipeline touches is declared in one block at the top of
`00-run-identity-check.sh`** and passed to the steps explicitly. The steps
have no built-in locations and refuse to run without being told where things
are, so that file is the only one to edit when inputs move.

| Step | Does | Reads | Writes |
| --- | --- | --- | --- |
| `01-call-seq-vcf.sh` | one `bcftools mpileup -R` pass over the rs panel, then `call -c` | a CRAM + `.crai`, the reference FASTA, and `panel/array_rs_sites.bed` | `data/vcfs/<bioassay>.bcf.called.vcf` |
| `02-methyl-snps-to-vcf.R` | calls genotypes from the `rs` probe betas, places them on GRCh38, orients them from the probe chemistry | the `-methyl-snps` / `-methyl-snp-p-values` parquet pair, `panel/array_rs_probe_chemistry.tsv`, and the sequencing VCFs | `outputs/<prefix>-<array>-methyl-snp-genotypes.hg38.vcf`, `outputs/<prefix>-array_genotypes_hg38.tsv`, `outputs/<prefix>-array_rs_sites.bed` (and `outputs/array_rs_sites.bed`, the union over prefixes, which is what `03` scores on) |
| `03-compare-vcfs.R` | calls every array x sequencing pair, and optionally every array pair | both sets of VCFs | `outputs/identity_all_matches.tsv`, `outputs/identity_array_pairs.tsv`, `outputs/identity_opposite_hom_sites.tsv` |

### How a pair is scored

What `03-compare-vcfs.R` does between reading the two sets of VCFs and passing
a verdict. Both sides arrive as GRCh38 VCFs, and nothing about them is assumed
to agree.

**1. Genotypes become ALT dosages.** `0/0` becomes 0, `0/1` becomes 1, `1/1`
becomes 2, and anything that is not a call against a single ALT (`./.`, `1/2`)
becomes `NA`. A haploid call reads as a homozygote — `0` becomes 0 and `1`
becomes **2** — because 8 of the 65 panel sites are on chrX, the cohort VCFs
may have been called with a ploidy file, and the array reads a hemizygote as a
homozygote. Without that branch those sites would go missing for exactly the
male samples, silently. `NA` here means *this record does not state a
genotype*, which `03` keeps strictly apart from *this sample has no record at
this site*. Neither is ever filled in; both simply drop out of the pair.

**2. The site universe is the array panel**, not the subset the sequencing
VCFs happened to cover: the sites the arrays called, intersected with
`panel/array_rs_sites.bed`, less the chrX sites. Intersecting with the
sequencing side as well would make every number in the table depend on which
other VCFs were sitting in the directory — remove one and a site could leave
the universe, changing `n_sites` and `concordance` for pairs that had nothing
to do with it.

**3. Alleles are reconciled rather than assumed.** `02` names the array's
`REF`/`ALT` from the sequencing cohort by majority vote, which leaves a
minority of sequencing records disagreeing with it — and a dosage compared
across a `REF`/`ALT` swap is inverted, not merely noisy. Each sequencing
record is therefore checked against the array's two alleles at that site:

| Sequencing record | Treated as |
| --- | --- |
| same `REF` and `ALT`, or a `REF`-only record with no real `ALT` (`bcftools call -c` writes `.`, `mpileup` writes `<*>`) | kept as it stands |
| the same two alleles named the other way round | dosage inverted, `2 - dose` |
| more than one real `ALT` | dosage dropped |
| any other allele pair | dosage dropped |

The record itself is kept in all four cases, even where its dosage is
dropped: it is evidence that the caller looked at this site in this sample,
which is a different statement from the caller never having reached it. Both
counts are printed at run time.

**4. Thin genotypes are set aside.** A sequencing genotype whose `FORMAT/AD`
totals fewer than `--min-depth` reads (default 6) is dropped to `NA`. A
genotype called off one or two reads is not evidence of identity either way,
and on a 65-site panel a handful of them is enough to move a verdict.
Genotypes carrying no `AD` at all are kept and counted separately, since many
cohort VCFs were called before `AD` was emitted and have no depth to judge.

**5. Every array sample is compared against every sequencing sample.** No
pair is filtered out anywhere: a pair with nothing in common comes back as
`n_sites = 0`, which is a result and belongs in the table. For each pair, over
the sites where both sides carry a dosage:

| Column | Is |
| --- | --- |
| `n_sites` | how many sites both samples called |
| `het_agree` | the fraction of those sites where the two sides agree on heterozygous vs homozygous |
| `n_sites_oriented` | of those sites, how many `02` could orient — equal to `n_sites` in practice, because `02` writes an unoriented site as `./.` and it never reaches this count |
| `n_identical` | of the oriented sites, how many agree on the dosage exactly — the count behind `concordance` |
| `concordance` | the fraction of the **oriented** sites where the dosages are exactly equal; `NA` where a pair shares no oriented site |
| `n_opposite_hom` | of the oriented sites, how many have one side at dosage 0 and the other at 2 — the two samples sharing **no allele at all**. Reported, never judged on; see below |
| `array_chrx_het` / `seq_chrx_het` | each side's heterozygote count over the chrX sites it called, beside `array_chrx_sites` / `seq_chrx_sites`. A sex check, outside the scores entirely — see *chrX is counted, not scored* |

That is the whole of the arithmetic. The only difference between the two
scores is what they compare and over how many sites: `het_agree` collapses
each genotype to het-or-hom, which the array's homozygote labelling cannot
change, and uses every shared site; `concordance` compares 0/1/2 as they
stand, so it is restricted to the sites whose orientation was settled, where
that comparison means something.

#### chrX is counted, not scored

Eight of the 65 panel sites are on chrX (six of the 59 on EPICv1), and a chrX
site is not the same evidence as an autosomal one. A male carries one X, so
he is homozygous at every one of them — on the array and in the sequencing
data alike — and **any two males therefore agree on het-vs-hom at all of
them, same donor or not**. Measured on the committed array genotypes, over
the 2,010 unrelated array-vs-array pairs:

| Unrelated pairs | mean `het_agree` over the chrX sites | max `het_agree`, all sites → autosomes only |
| --- | --- | --- |
| male–male (378) | **1.000** | 0.746 → **0.717** |
| female–female (625) | 0.498 | 0.726 → 0.744 |
| female–male (1,007) | 0.518 | 0.729 → 0.726 |

Sex is inferred from each array's own chrX hets (28 of the 64 arrays have
none), and "unrelated" is every pair scoring below `--match_at` on the
autosomes. So the 0.746 ceiling for unrelated pairs was a male–male pair
lifted by chrX, and male–male pairs agree at **every** chrX site; on the
autosomes alone those pairs stop at 0.717, and the ceiling across all
unrelated pairs is 0.744, set by a female–female pair that chrX was not
helping. No call in the committed
run turns on it — everything stayed below 0.8 either way — but it makes a
score depend on the sex of the two samples and narrows the margin exactly
where the panel is thinnest. Male chrX also carries half the depth, so it
fails `--min-depth` more often, and a tumour that has lost an X reads male at
these sites.

`03` therefore leaves chrX and chrY out of `n_sites`, `het_agree`,
`concordance` and `n_opposite_hom`. `--include-sex-chrom` puts them back for
anyone who wants to look.

The sites are still called by `01`, and still reported: every row carries
`array_chrx_het` / `array_chrx_sites` and `seq_chrx_het` / `seq_chrx_sites`
(`chrx_het_1` / `chrx_het_2` in the array-vs-array table) — each sample's
heterozygote count over the chrX sites it called. That is a **sex check, not
an identity one**: no hets over a reasonable number of called chrX sites
means male, or a sample that has lost an X. Two samples disagreeing there are
worth a second look, but X loss is common in tumours and this cohort is
mostly tumours, so nothing is judged on it. The haploid-to-dosage handling in
`vcf-genotypes.R` is what makes the count readable for male samples called
with a ploidy file.

#### The blind spot, and `n_opposite_hom`

Collapsing to het-or-hom has a cost that is worth stating plainly. A site
where one sample is dosage 0 and the other is dosage 2 — homozygous for
*different* alleles, sharing no allele at all — scores as **agreement** under
`het_agree`, because both sides are homozygous and that is all the metric
asks. Genetically it is the opposite: for one person an opposite homozygote
cannot happen, barring LOH, a CNV or a genotyping error, which makes it the
strongest single piece of evidence *against* identity. `het_agree` is blind to
it by construction, and that blindness is why unrelated samples climb to
around 0.72 on the autosomes rather than stopping somewhere lower. (The
0.746 those pairs used to reach was that blindness plus chrX; see *chrX is
counted, not scored*.)

The blindness is deliberate — it is the same property that makes `het_agree`
immune to the array's arbitrary homozygote labelling, which is what lets the
verdict be trusted before orientation is. But the information should not be
thrown away, so it is counted: `n_opposite_hom`, over the oriented sites, in
both output tables.

It is a **diagnostic, not a second decision rule**, and the reason is the same
orientation problem seen from the other side: a `FLIP` derived the wrong way
round at a site inverts every array sample there, turning a true match's
`0/0` into `1/1` and manufacturing exactly this signal. So a MATCH carrying a
few opposite homozygotes is as likely to be a panel bug as a bad call. Read it
like this:

* `n_opposite_hom = 0` on a MATCH — nothing to explain. Every match in the
  committed run is here, array-vs-sequencing and array-vs-array alike, which
  is also why `concordance` equals `het_agree` on each of them and why
  `outputs/identity_opposite_hom_sites.tsv` currently holds nothing but its
  header;
* a handful on **one** tumour array — suspect LOH, which turns germline hets
  into apparent homozygotes;
* **the same rsID recurring across unrelated matched pairs** — that is the
  panel's fault, not the samples'. Look up the probe in
  `panel/array_rs_probe_chemistry.tsv`: if it is Type I, the polarity
  derivation is the first suspect.

The sites behind every non-zero count are written to
`outputs/identity_opposite_hom_sites.tsv`, for pairs called MATCH or
TENTATIVE_MATCH only — a MISMATCH is full of opposite homozygotes and says
nothing by having them. One row per site per pair, carrying the rsID,
coordinate, alleles, `FLIP`, the platform and both sides' dosages, plus the
array beta behind each call so a genotype sitting just past `--het_min` or
`--het_max` can be told from one at 0.02. The file is written even when empty,
since "no matched pair has one" is itself the result.

Array-vs-array pairs are the sharper test of a site: both samples carry the
same labelling, so it cancels between them, and a same-donor array pair
showing an opposite homozygote cannot be blamed on the sequencing side at
all.

Array-vs-array uses no orientation mask at all. Two array samples carry the
same labelling at a site, arbitrary or not, so it cancels between them — which
means `concordance` in `identity_array_pairs.tsv` is over every shared site,
not over an oriented subset as it is in `identity_all_matches.tsv`.

### Running it

From the repo root, inside the container (it needs `bcftools`, `samtools`
and R):

```
scripts/00-run-identity-check.sh
```

A CRAM whose VCF already exists in `--vcf-dir` is skipped; `--with-call`
forces a recall. Add a CRAM to `data/cram` and it is picked up on the next
run. `01` seeks to the 65 panel sites through the `.crai`, so a ~30 GB WGS
CRAM takes seconds, not hours — the CRAM has to be indexed for that, which
`scripts/data/get_crams.sh` has already done for anything it put there.

**Step `03` exits non-zero if any sample — sequencing or array — yields no
usable genotype at the panel sites**, and refuses to run at all if `bcftools`
cannot read a VCF. A sample that never reaches the comparison has not been
identity-checked, and an absence in the table reads like "not submitted"
rather than "never checked" — which is exactly how a swapped sample clears a
QC gate. Such samples are still written out, with `n_sites = 0` and
`call = no_overlap`; only the exit status says the run failed. For a
sequencing sample, investigate the VCF (contigs, panel, ploidy, compression);
for an array sample, the probe betas and detection p-values behind it — an
array sample masked at every site is usually a failed array rather than a
failed script. Then rerun, or pass `--allow-empty-seq-samples` /
`--allow-empty-array-samples` once you know why it is empty.

| Flag | Does |
| --- | --- |
| `--concordance-at F` | `concordance` at or above this is required for a MATCH, alongside `--match_at` on `het_agree` (default 0.8). Lower it only with a reason: it is the check that can see an exclusion |
| `--min-depth N` | Set aside a sequencing genotype whose `FORMAT/AD` totals fewer than N reads (default 6; 0 disables). Genotypes with no AD are kept and counted separately |
| `--allow-empty-seq-samples` | Exit 0 even when a sequencing sample produced no usable genotype. Without it that is a failure — see below |
| `--allow-empty-array-samples` | The same, for an array sample whose genotypes were all masked |
| `--with-call` | Recall every CRAM even if a VCF exists. Needed when a VCF predates the current sites BED — a stale *VCF* is not detected automatically |
| `--array-vs-array` | Also compare the methylation arrays against each other, which is how a duplicate or relabelled array sample shows up |
| `--include-sex-chrom` | Score the chrX/chrY sites too. Off by default: two male samples agree on het-vs-hom at every chrX site whether or not they are the same donor. The sites are called either way and reported as the `chrx_het` columns |
| `--gzip-out` | Write the three output tables gzipped, `.gz` appended to each path. Off by default so an ordinary run stays plain TSV; a cohort of thousands on each side is millions of pairs and around a gigabyte of table |
| `--probe-chemistry FILE` | Where the probe chemistry table lives (default `panel/array_rs_probe_chemistry.tsv`). `00` refuses to start without it |
| `--sites-bed FILE` | The rs sites to call and compare (default `panel/array_rs_sites.bed`) |
| `--cram FILE` | Call one CRAM instead of everything in `data/cram` |
| `--cram-dir DIR` | Where to look for CRAMs (default `data/cram`). **Repeatable** — every CRAM in every directory given is called. Point it at an empty directory to score VCFs you already have |
| `--snp-dir DIR` / `--prefix P` | Where the methylation parquets are, and the prefix they share. `--prefix` is **repeatable**: `02` runs once per prefix into the same `--out-dir`, and `03` then scores every array against every sequencing sample in one table. The array VCFs and tidy tables carry the prefix in their names, so two cohorts do not overwrite each other |
| `--vcf-dir DIR` / `--out-dir DIR` | Where sequencing VCFs are read/written, and where results go |

**There is no `--assume-homref` flag, by design.** A site with no sequencing
record is left missing and never filled as hom-ref. `01` runs `bcftools call
-c` without `-v`, and so did the CAVATICA command that produced the
`*.bcf.called.vcf` cohort files, which means a record is written at every
*covered* panel site, `0/0` included. A site with no record therefore had no
reads — not a reference call. Filling those would also bypass the
`--min-depth` check, and on a VCF called against some other panel it would
fabricate dozens of sites of agreement and score the sample as a full
comparison.

The asymmetry is what settles it: filling can only ever create agreement,
never disagreement, so every error it makes pushes the verdict toward MATCH —
the one error this pipeline exists to prevent. Absence could only be read as
reference given something that independently establishes the site was
*covered* — a gVCF, whose reference blocks carry depth, or a variant-only VCF
plus a callable-region mask. This pipeline reads neither, and nothing in the
code could tell them apart from a `call -c` VCF anyway.

Where a CRAM exists the better answer is to call the panel from it, which is
what `01` does: real genotypes with real depths at all 65 sites, in seconds.
The case that originally motivated filling — the RR90 normal, `BA_JE14QK92`,
where only a cohort VCF was to hand — now has a CRAM in S3.

A first run on a new CRAM therefore looks like:

```
# on the host; both only need an SSO session
aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/ \
  --profile cnh-sso --exclude "*methyl-snp*"
aws s3 sync s3://bti-openaccess-us-east-1-bti-bfx/tmp-methyl-snps/ data/methylation-snps/ \
  --profile cnh-sso --exclude "*" --include "*methyl-snp*"
bash scripts/data/get_crams.sh

# from here on, inside the container
scripts/00-run-identity-check.sh --array-vs-array
```

**The command behind the committed outputs** is the two-cohort one, which
reads both the test CRAMs and the Fisher NF1 slices and scores all of them
into one table:

```
scripts/00-run-identity-check.sh \
  --prefix test \
  --cram-dir data/cram \
  --array-vs-array \
  --allow-empty-seq-samples
```

`--allow-empty-seq-samples` is needed for this set and is not a formality:
two WXS samples, `BA_01CEJ746` and `BA_DM2WHGM0`, reach no usable panel site
against most arrays, and without the flag `03` exits non-zero rather than let
a sample that was never checked pass as a sample that was. They are still in
the table, with `n_sites` of 0 or 1 and the call `no_overlap` or
`insufficient_sites` — 128 rows, which is every WXS row in the table. Read
the flag as "yes, I know which samples those are" — which here means those
two, listed in the run's own output, not a blanket permission. The first-run
command above does not pass it, because a first run should stop and show you
the list.

Neither is a stale VCF: both were called by `01` from their own indexed
CRAMs in `data/cram`. Exome capture simply does not target the `rs` identity
probes, which sit largely outside coding exons — see *Why only WGS works*
above. Nothing about these two samples' identity has been established, and
re-calling them will not change that; only WGS or an array would.

### Running on your own samples

Nothing above is specific to the test cohort. A run needs three things: the
methylation parquets, something on the sequencing side, and a fresh output
directory.

**1. The methylation side.** `02` reads a parquet pair per array type, named
exactly:

```
<prefix>-IlluminaHumanMethylation450k-methyl-snps.parquet
<prefix>-IlluminaHumanMethylation450k-methyl-snp-p-values.parquet
<prefix>-IlluminaHumanMethylationEPIC-methyl-snps.parquet       # EPICv1
<prefix>-IlluminaHumanMethylationEPIC-methyl-snp-p-values.parquet
<prefix>-IlluminaHumanMethylationEPICv2-methyl-snps.parquet
<prefix>-IlluminaHumanMethylationEPICv2-methyl-snp-p-values.parquet
```

Point `--snp-dir` at the directory holding them and `--prefix` at the shared
prefix. A platform your cohort does not have is simply absent and is skipped;
you do not need all three. The filenames are matched exactly rather than
globbed, so a prefix cannot quietly pull in another batch.

These come from the OpenPedCan **methylation-preprocessing** module
(`01-preprocess-illumina-arrays.R`), which writes them beside the beta/m-value
parquets — `methyl-snps` is `minfi::getSnpBeta()` over the `rs` probes, and
`methyl-snp-p-values` the matching detection p-values. Producing them from
IDATs is that module's job, not this one's; this pipeline takes the pair as
given.

**2. The sequencing side.** Either:

* **CRAMs** — put them in a directory and pass `--cram-dir`, with `.crai`
  beside each one (`scripts/data/get_crams.sh` indexes whatever it fetches;
  for CRAMs from elsewhere, `samtools index` any that are
  missing). `01` calls each into `--vcf-dir`.
* **VCFs you already have** — put them in `--vcf-dir` and pass an empty
  `--cram-dir`, so `01` has nothing to do. They must carry records at the
  array sites (a VCF called against some other panel will overlap at
  rs3818562 and nothing else, and those samples land in `insufficient_sites`),
  and the filename must start `BA_<id>` or `BS_<id>` (Kids First biospecimen
  ids) so the bioassay can be parsed out. A name carrying neither is scored
  under the file name instead, and two files for one sample are then no
  longer recognised as one sample.

Only WGS works in practice — see *Why only WGS works*. WXS and RNA-Seq samples
are still run and reported, they just land in `insufficient_sites`.

**3. Optionally, a manifest.** `--seq-manifest` takes a TSV supplying
`experimental_strategy` per bioassay, which fills the `seq_assay` column. It
is reporting only — the MATCH/MISMATCH call is made from the data — so
`--seq-manifest ""` runs without one.

**4. A fresh `--vcf-dir` and `--out-dir` per run.** Both directories are read
back as well as written: `03` scores every array VCF in `--out-dir` against
every sequencing VCF in `--vcf-dir`, so a stale file from an earlier run on
different samples is silently included. The panel in `panel/` is shared and
does not move, so a fresh output directory costs nothing.

Putting it together:

```
scripts/00-run-identity-check.sh \
  --snp-dir data/methylation-snps --prefix my-cohort \
  --cram-dir data/my-crams \
  --vcf-dir data/my-vcfs \
  --out-dir outputs-my-cohort \
  --array-vs-array
```

### Large cohorts

Nothing here is specific to a cohort of a few dozen, but two things change
shape at a few thousand samples a side — millions of pairs rather than
thousands.

**Scoring** is a few matrix products over the sites, not a loop over pairs,
so the pair table is built once rather than copied per pair: about a second
at five million pairs. There is nothing to turn on.

**Reading the sequencing side** starts `bcftools` once per VCF, which is the
slow part when there are thousands of files. `03` already handles a
multi-sample VCF, so merging them at the end of the calling step is the
cheaper shape:

```
for v in vcfs/*.vcf; do bgzip -f "$v" && bcftools index -f "$v.gz"; done
bcftools merge -m none -Oz -o array-sites.vcf.gz vcfs/*.vcf.gz
bcftools index array-sites.vcf.gz
```

With thousands of files, pass them in through a list — `bcftools merge -l
files.txt ...` — rather than on the command line, which has a length limit.
Each sample keeps its own column, and `03` reports it as `file:sample`, so
`seq_sample` still names exactly one sample per row.

**The output tables** are around a gigabyte of TSV at that size. `--gzip-out`
writes all three gzipped; it is off by default so ordinary runs stay plain.

### Reading the output

`identity_all_matches.tsv` is the whole array-vs-sequencing answer, in one
file: every array sample against every sequencing sample found in
`--vcf-dir` — WGS, WXS and RNA-Seq alike — including samples that produced no
usable genotype, which appear with `n_sites = 0` rather than as missing rows.

Each row names exactly one array sample and one sequencing sample. The
sequencing side carries three columns rather than one: `seq_bioassay` is the
bioassay the VCF belongs to, `seq_sample` is the sample column inside it, and
`seq_vcf` is the file it was read from. For the single-sample VCFs this
pipeline produces those are nearly redundant, but a joint-called VCF holds
several samples under one bioassay-derived name, and without `seq_sample` two
different donors would be reported under the same identifier and the winning
row would not say which of them won.

Each row carries both bioassay ids, what each sample is (`Methylation
EPICv2`, `WGS`, `WXS`, `RNA-Seq`), the shared site count, `het_agree`,
`n_sites_oriented`, `n_identical`, `concordance`, `n_opposite_hom`, the chrX
het counts, and a call.

Rows are grouped by array sample with the strongest hit first, and `rank`
says where a pair sits within its group:

* **`rank = 1`** is that array sample's best hit, and `margin` beside it is
  its lead in `het_agree` over the runner-up — a thin margin is the
  difference between a real call and a coin toss, **unless rank 2 is also a
  MATCH**, in which case the two are likely the same donor and the margin to
  read is the one down to the first non-matching row. `margin` is computed
  against rank 2 whoever that is, so a donor with more than one sequencing
  sample — a tumour and its matched normal, or a resequenced sample — gives
  `margin` ~0 on a perfectly correct call. RR199 here: `BA_K6FWGWCA` matches
  `BA_3QEZG9N8` and `BA_Y7YGHM4N` at 0.9615 each, so `margin` is 0. Filtering
  on `rank == 1` gives one row per array sample.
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
| `MATCH` | **Both** `het_agree` >= `--match_at` (0.8) and `concordance` >= `--concordance_at` (0.8), on at least `--tentative_sites_below` (40) sites, and with `het_agree` >= `--tentative_het_below` (0.85) |
| `TENTATIVE_MATCH` | Clears both thresholds but rests on fewer than 40 sites, or scores below 0.85 on `het_agree`. Real enough to follow up, not to act on alone |
| `MISMATCH` | Either score below its threshold. A pair with no oriented site in common has `concordance` `NA`, which is not evidence of a match and so cannot clear it |
| `insufficient_sites` | Fewer than `--min_sites` (30) shared sites; no call attempted |
| `no_overlap` | No shared site at all, usually a sequencing sample with no usable genotype. Nothing has been established either way |

Those defaults are calibrated against a known truth set rather than guessed,
and the truth set is now on both sides of the comparison.

**Array vs array.** The test manifest contains four donors run on both
EPICv1 and EPICv2 (GEO `GSM9038234`–`41`). All four score `het_agree`
0.891–0.969 over 32–46 shared sites, while the other array pairs top out at
**0.744** over the autosomes — a clean gap, so 0.8 separates them perfectly.
The thinnest of the four rests on 32 sites, only two above `--min_sites`
(30), so a site floor above 32 would discard a true pair; that pair is also
the one called `TENTATIVE_MATCH` rather than `MATCH`, since 32 sites is below
the 40-site floor. (With chrX counted as well the unrelated pairs reach
0.746, a male–male pair; see *chrX is counted, not scored*.)
Cross-array-type comparisons are limited to the probes both arrays carry,
which is why they share fewer sites than an array-vs-WGS comparison (49–57
on the matched pairs).

**Array vs sequencing.** This is the comparison the thresholds actually gate,
and the set to read first. The committed run scores 64 array samples against
44 sequencing samples, 2,816 pairs. 46 of them are called MATCH, covering 24
distinct array samples across all three platforms — 10 on 450k, 32 on EPICv1,
4 on EPICv2. They run from `het_agree` **0.887 to 1.000** over 49–57 sites;
the highest non-matching pair in the whole table is **0.737**. The gap is
wider here than on the array side, and 0.8 sits inside it with room either
way. Every one of the 46 carries `n_opposite_hom = 0` and `concordance`
equal to `het_agree`, which is what makes requiring the second score cost
nothing.

**All the figures above are from the committed tables as they stand**, which
are scored on the autosomes alone — chrX and chrY left out, the current
default, see *chrX is counted, not scored*. Leaving chrX in changes no call
anywhere: the same 46 array-vs-sequencing pairs and the same six array pairs
clear both thresholds, over 56–65 sites rather than 49–57. The numbers move as you would
expect once the easy agreement is added back: matched pairs run 0.898–1.000
instead of 0.887–1.000, and the highest non-matching pair sits at 0.729
instead of 0.737. 0.8 is clear of both by about 0.15 either way.

Two things that were open in earlier runs are closed by this: 450k and
EPICv1, which previously had no matched sequencing at all, now each have
array-vs-WGS matches, so orientation is checked against ground truth on all
three platforms rather than EPICv2 only; and the opposite-homozygote sites
that used to appear at Type I probes in the EPICv1/EPICv2 calibration pairs
are gone, those four pairs now scoring `concordance` exactly equal to
`het_agree`.

The two sets carry different error profiles, and the same thresholds are
applied to both. They are options for that reason: treat a call sitting near
a threshold as a question, not an answer.

**Most of these arrays are tumours, and the calibration set cannot see what
that does.** LOH turns a germline heterozygote into an apparent homozygote,
and low tumour purity pulls heterozygote betas toward 0 or 1, past the
`--het_min` / `--het_max` cut-offs. Both drop `het_agree` for a tumour array
scored against its donor's *normal* WGS, and neither shows up in the four
calibration pairs, because each of those is one sample run on two platforms —
any LOH is shared between them and cancels. So a near-threshold MISMATCH on a
tumour array means *check further*, not *different donor*; `n_opposite_hom`
is the column to read next, since LOH produces exclusions at the sites it
hits. Some of the array-vs-WGS matches here are tumour arrays against a
normal WGS — RR199 at 0.9615 against both tumour and normal, RR90 at 0.9231
against the germline — and those sit at the low end of the matched range,
which is the expected direction. Tumour status is not a column in these
tables, so the set cannot be summarised beyond that; a near-threshold
MISMATCH on an array known to be a tumour is the case to look at by hand.

`panel/array_rs_sites.bed` is the 65 array `rs` sites on GRCh38, and is what
the sequencing VCFs are called against. A sample reaching almost none of
them lands in `insufficient_sites`, which happens two ways: an exome, whose
capture kit targets one of the 65 sites (rs3818562), which is where the two
WXS samples in the committed run end up; or a VCF called against
NGSCheckMate's own panel, which meets the array panel at that same single
exonic site. Neither has anything for the comparison to work with.

## Code Authors

Jessica Daggett ([@jessied2139](https://github.com/jessied2139))
