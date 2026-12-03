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

A true match therefore scores the same on both: on the two known matched
pairs in the test set, `concordance` equals `het_agree` exactly (0.967 and
0.932), every residual disagreement being a real genotype difference rather
than a labelling error. A `concordance` well below `het_agree` now means a
coordinate or panel problem at specific sites, not a failure of the method.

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
These ALT alleles were retrieved from Ensembl and can be updated.

## Why not NGSCheckMate or Somalier

Neither NGSCheckMate nor somalier can do this comparison, even though both are
in the image — and the reason is the thresholds, not the panels. Both *can* be
given custom sites (NGSCheckMate via `-bed`, somalier via `extract --sites` or
`find-sites`), so the 65 array probes could be handed to either. But their
match thresholds are calibrated on ~20,000 sites and on read depths, and
neither carries over to 65 array genotypes with no depth behind them.
NGSCheckMate's default 20,920 GRCh38 sites also overlap the array's 65 `rs`
probes at exactly **one** site (rs3818562), so appending the 64 missing ones
is what makes the sites get *called* at all — that is what
`data/SNP_hg38_liftover_wChr_plus_methyl.bed` is. So the calling uses their
panel and the comparison is done here.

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
| `SNP_hg38_liftover_wChr_plus_methyl.bed` | `data/` | the combined SNP panel |
| `chr_list.txt` | `data/` | contigs to call over |
| `test-*-methyl-snp{s,-p-values}.parquet` | `data/methylation-snps/` | the `rs` probe betas and detection p-values, six files, one pair per array type |
| `vcf_sample_map.tsv` | `data/` | bioassay to donor and assay type, which supplies the `seq_assay` column |


#### Where the methylation data comes from

The `rs` probe parquets are the identity-SNP panel extracted during
methylation preprocessing, covering the **OpenPedCan test methylation
dataset** plus a number of **Rare Brain Tumor Program** samples — 43 array samples in
all, 12 on 450k, 14 on EPICv1 and 17 on EPICv2. Producing them from IDATs is
a separate job, handled by the methylation preprocessing tool rather than
here; this pipeline takes the parquet pair as given.

Not in that prefix: the CRAMs, for the reason above.

### Sequencing: CRAMs from S3

These come from the private harmonised bucket.

`scripts/data/fetch_crams.sh` downloads the CRAMs and, where S3 has one, the
`.crai` beside it. It needs a valid SSO session (`aws sso login --profile
cnh-sso`) but no other tooling, so it runs outside the container — on a
**Linux host such as the EC2 instance**, not on macOS. It uses GNU `stat -c`
and `df --block-size`, which the BSD versions shipped with macOS do not
accept, so it stops there even under `--dry-run`; it checks for them up front
and says so rather than failing part way through a download.

```
bash scripts/data/fetch_crams.sh --dry-run    # resolve and show sizes, download nothing
bash scripts/data/fetch_crams.sh              # fetch
```

The default sample set is listed at the top of the script; `--bioassay
BA_XXXXXXXX` (repeatable) replaces it, and `--dest DIR` moves the destination
from `data/cram`. Anything already complete on disk is skipped, so
re-running is cheap.

Three things the script handles that are easy to get wrong by hand. Some
bioassays have **two** CRAM objects in S3, an earlier one with no index and a
later one — it always resolves the newest. Some have **no CRAM at all**,
only called VCFs and annotation products; those are reported and skipped
rather than silently omitted. And a few sit **outside the
`rare-brain-tumor-program/harmonized/` prefix** — the RR90 normal/germline WGS
(`BA_JE14QK92`) is at the bucket-root `harmonized/` instead. Those are listed
in the `PREFIX_OVERRIDE` map at the top of the script, which replaces the
prefix for that bioassay only.

### Indexing

Most CRAMs in the bucket have no `.crai`, and step `01` cannot run without
one. Call this from INSIDE the docker container: 

```
scripts/data/index_crams.sh
```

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

### Chromosome list

`data/chr_list.txt` is one contig per line and sets what step `01` calls
over. It also came from the CAVATICA project. 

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
this site*; only the second is an absence `--assume-homref` may fill.

**2. The site universe is the array panel**, not the subset the sequencing
VCFs happened to cover: the sites the arrays called, intersected with
`outputs/array_rs_sites.bed`. Intersecting with the sequencing side as well
would make every number in the table depend on which other VCFs were sitting
in the directory — remove one and a site could leave the universe, changing
`n_sites` and `concordance` for pairs that had nothing to do with it.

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
which is what stops `--assume-homref` filling a site the caller actually
emitted a refusal for. Both counts are printed at run time.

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
| `concordance` | the fraction of the **oriented** sites where the dosages are exactly equal; `NA` where a pair shares no oriented site |
| `n_opposite_hom` | of the oriented sites, how many have one side at dosage 0 and the other at 2 — the two samples sharing **no allele at all**. Reported, never judged on; see below |

That is the whole of the arithmetic. The only difference between the two
scores is what they compare and over how many sites: `het_agree` collapses
each genotype to het-or-hom, which the array's homozygote labelling cannot
change, and uses every shared site; `concordance` compares 0/1/2 as they
stand, so it is restricted to the sites whose orientation was settled, where
that comparison means something.

#### The blind spot, and `n_opposite_hom`

Collapsing to het-or-hom has a cost that is worth stating plainly. A site
where one sample is dosage 0 and the other is dosage 2 — homozygous for
*different* alleles, sharing no allele at all — scores as **agreement** under
`het_agree`, because both sides are homozygous and that is all the metric
asks. Genetically it is the opposite: for one person an opposite homozygote
cannot happen, barring LOH, a CNV or a genotyping error, which makes it the
strongest single piece of evidence *against* identity. `het_agree` is blind to
it by construction, and that blindness is why unrelated samples climb to 0.746
rather than stopping somewhere lower.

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

* `n_opposite_hom = 0` on a MATCH — nothing to explain. All four matches in
  the committed run are here, which is also why `concordance` equals
  `het_agree` exactly on each of them;
* a handful on **one** tumour array — suspect LOH, which turns germline hets
  into apparent homozygotes;
* **the same rsID recurring across unrelated matched pairs** — that is the
  panel's fault, not the samples'. Look up the probe in
  `outputs/array_rs_probe_chemistry.tsv`: if it is Type I, the polarity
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

Step `01` is slow, so a CRAM whose VCF already exists in `--vcf-dir` is
skipped. Add a CRAM to `data/cram` and it is picked up on the next run.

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
| `--assume-homref` | Treat an uncovered site as hom-ref. **Off by default, and not safe for the VCFs this pipeline reads** — see below. Even when passed it is applied only to samples the manifest calls WGS, and only where the caller emitted no record at all — a `./.` or multi-allelic call is a refusal, not a reference call |
| `--min-depth N` | Set aside a sequencing genotype whose `FORMAT/AD` totals fewer than N reads (default 6; 0 disables). Genotypes with no AD are kept and counted separately |
| `--allow-empty-seq-samples` | Exit 0 even when a sequencing sample produced no usable genotype. Without it that is a failure — see below |
| `--allow-empty-array-samples` | The same, for an array sample whose genotypes were all masked |
| `--with-call` | Recall every CRAM even if a VCF exists. Needed when a VCF predates the current panel BED — a stale *VCF* is not detected automatically, though stale pileup parts are: `01` stamps `outputs/pileup-parts/<sample>/` with the BED, chromosome list, reference and CRAM it built them from, reuses them only on a match, and clears them otherwise |
| `--array-vs-array` | Also compare the methylation arrays against each other, which is how a duplicate or relabelled array sample shows up |
| `--probe-chemistry FILE` | Where the probe chemistry table lives (default `outputs/array_rs_probe_chemistry.tsv`). `00` refuses to start without it |
| `--cram FILE` | Call one CRAM instead of everything in `data/cram` |
| `--jobs N` | Chromosomes called in parallel in step `01` (default 8) |

**Do not pass `--assume-homref` to a run over these VCFs.** `01` runs
`bcftools call -c` without `-v`, and so did the CAVATICA command that produced
the `*.bcf.called.vcf` cohort files, which means a record is written at every
*covered* panel site, `0/0` included. A site with no record therefore had no
reads — not a reference call — and the flag turns each of those into a 0/0
that also skips the `--min-depth` check. On a VCF called against the
NGSCheckMate-only panel, where about 1 of the 65 array sites is present, that
fabricates roughly 60 sites of agreement and scores the sample as a full
comparison.

**When filling is defensible.** Absence may be read as hom-ref only where
something independent establishes that the site was *covered*. Two inputs
qualify:

* a **gVCF**, whose reference blocks carry depth and genotype quality across
  the intervals between variants. Absence inside a covered block is a positive
  statement about the site, not a gap, and the depth is there to filter on;
* a **variant-only VCF together with a callable-region mask** — `CallableLoci`,
  a `mosdepth` or `bedtools genomecov` threshold BED, or whatever the caller
  emits — that lists the panel site as covered at the depth a real genotype
  would have had to clear.

A bare variant-only VCF does **not** qualify, even from deep WGS. "No record"
there conflates *covered and reference* with *not covered*, and the sites that
drop out are not a random sample of the panel: they concentrate in repeats,
high-GC and segmental duplications, which is also where mapping artefacts
live. Nor does a high mean depth rescue it — a 30× genome still has sites at
zero, and identity is decided on the handful of sites a sample happens to
share, not on the average.

The asymmetry is the reason to be strict. Filling can only ever create
agreement, never disagreement, so every error it introduces pushes the verdict
toward MATCH — the one error this pipeline exists to prevent. On a 65-site
panel, filling 60 sites means the verdict rests on the assumption rather than
on the data, and those sites bypass `--min-depth` as well.

Where a CRAM exists, the better answer is to call the panel from it rather
than to fill: that is what `01` does, and it yields real genotypes with real
depths at all 65 sites. The case that motivated the flag — the RR90 normal,
`BA_JE14QK92`, where only a cohort VCF was to hand — now has a CRAM in S3, so
it no longer needs filling either.

None of this is checked by the code. `03` verifies only that the manifest
calls the sample WGS and that something was observed in it; it cannot tell a
gVCF from a `call -c` VCF, and it does not look for a coverage mask.
Establishing that absence means reference is the caller's job, and passing the
flag is the assertion that it has been done.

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
`n_sites_oriented`, `concordance`, `n_opposite_hom`, and a call.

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
  `BA_3QEZG9N8` and `BA_Y7YGHM4N` at 0.9667 each, so `margin` is 0. Filtering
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

**Most of these arrays are tumours, and the calibration set cannot see what
that does.** LOH turns a germline heterozygote into an apparent homozygote,
and low tumour purity pulls heterozygote betas toward 0 or 1, past the
`--het_min` / `--het_max` cut-offs. Both drop `het_agree` for a tumour array
scored against its donor's *normal* WGS, and neither shows up in the four
calibration pairs, because each of those is one sample run on two platforms —
any LOH is shared between them and cancels. So a near-threshold MISMATCH on a
tumour array means *check further*, not *different donor*; `n_opposite_hom`
is the column to read next, since LOH produces exclusions at the sites it
hits. Two of the three true array-vs-WGS matches here are tumour arrays
against a normal WGS (RR199 at 0.9667 against both tumour and normal, RR90 at
0.9333 against the germline), which is reassuring but is two donors. When
more tumour-array vs normal-WGS pairs are available they are the right set to
re-check these thresholds on.

`data/SNP_hg38_liftover_wChr_plus_methyl.bed` is the NGSCheckMate GRCh38 panel
(20,920 sites) with the 64 array `rs` sites it was missing appended, 20,984 in
all. The sequencing VCFs have to be called against this combined BED; called
against NGSCheckMate's panel alone they carry one array site and the
comparison has nothing to work with.

## Code Authors

Jessica Daggett ([@jessied2139](https://github.com/jessied2139))
