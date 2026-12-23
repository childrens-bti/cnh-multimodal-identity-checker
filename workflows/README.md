# CWL identity workflow

[`multimodal-identity-check.cwl`](multimodal-identity-check.cwl) replaces the orchestration in
`00-run-identity-check.sh`. Each analysis script is a `CommandLineTool`; CWL
owns the dependencies, per-sample jobs, isolated working directories, and outputs.
The analysis scripts retain their caller settings and scoring behavior. A preflight step
validates input names before any analysis job runs.

```mermaid
flowchart LR
    I["Validate prefixes, parquets, VCF extensions and output_basename"] --> S
    I --> A
    C["CRAMs + CRAIs"] --> S["01-call-seq-vcf.sh\nscatter per CRAM"]
    R["GRCh38 FASTA + FAI"] --> S
    B["Panel BED"] --> S
    S --> A["02-methyl-snps-to-vcf.R\nscatter per prefix"]
    V["Existing sequencing VCFs"] --> A
    P["Beta + detection p-value parquets"] --> A
    B --> A
    H["Probe chemistry TSV"] --> A
    A --> U["Union placed BEDs\nin reference order"]
    R --> U
    A --> M["03-compare-vcfs.R\nall samples together"]
    U --> M
    S --> M
    V --> M
    M --> N["Prefix reports and array outputs"]
    S --> N
    A --> N
    U --> N
    N --> O["Named workflow outputs"]
```

## Tools

| Definition in `tools/` | Script or operation | Role |
| --- | --- | --- |
| `validate-identity-inputs.cwl` | Input-name checks | Reject incomplete or unsupported inputs before calling |
| `call-seq-vcf.cwl` | `scripts/01-call-seq-vcf.sh` | One sequencing VCF per CRAM |
| `methyl-snps-to-vcf.cwl` | `scripts/02-methyl-snps-to-vcf.R` | Array VCF directory, placed BED, and genotype TSV per prefix |
| `union-placed-sites.cwl` | The BED union from `00` | Deduplicate sites and sort using the reference FAI |
| `compare-vcfs.cwl` | `scripts/03-compare-vcfs.R` | One comparison across all sequencing and array samples |
| `prefix-outputs.cwl` | `scripts/04-prefix-outputs.sh` | Prefix reports and array outputs; preserve sequencing VCF names |
| `combine-methyl-snp-parquets.cwl` | `scripts/combine-methyl-snp-parquets.R` | Optional preparation, run separately |
| `make-probe-chemistry.cwl` | `scripts/lib/make_probe_chemistry.R` | Optional reference preparation, run separately |

`00` becomes the workflow. Each tool bundles its own script using `$include`
in `InitialWorkDirRequirement`. The array conversion and comparison tools also
bundle `scripts/lib/vcf-genotypes.R` with an explicit `entryname` of
`lib/vcf-genotypes.R`, preserving the relative path used by their R `source()`
calls. This avoids CAVATICA staging the embedded library at the working directory
root and leaving `lib/` empty. Main script contents are staged as CWL `File` objects
so shell substitutions remain literal. No `scripts` Directory input is required.
`scripts/data/get_crams.sh` handles authenticated input acquisition on a Linux host and starts
Docker itself; stage its resulting indexed CRAMs before running CWL. Prefer its
panel slices: these are ordinary indexed CRAMs of a few hundred KB each. Without
an index the acquisition script can download whole 40–58 GB CRAMs instead. CWL
stages the complete input file even though the caller seeks only to panel sites.
The caller requests one CPU, 2 GiB RAM, 1 GiB temporary space, and output/staging
space equal to the CRAM, reference and index sizes plus 1 GiB (CWL sizes are MiB).
Whole CRAMs therefore require much more disk per scattered job. These are minimum
requests, not measured peak usage. Comparison still uses runner defaults; size
its memory for your cohort using observed task peaks, since a five-million-pair
report alone is about 1 GiB and does not establish peak RAM.
`rna-scope/call-rna-crams.sh` is an exploratory RNA coverage experiment, documented
in that directory, rather than a step in the identity analysis.

Combining cohorts is optional: the workflow can process multiple prefixes
independently and compare their samples together. The committed chemistry table
is a reference input; regenerate it only when its underlying definitions change.
Standalone preparation tools also bundle only their required script and accept
the data inputs declared in their CWL.

## Run

Install `cwltool` (for example with `envs/cwl_env.yml`) and Docker. The tools use
`pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0`;
the image supplies R, its packages, bcftools, samtools, and the panel BED and
chemistry TSV under `/opt/cnh-multimodal-identity-checker/panel/`. CWL loads the required
scripts from this checkout through `$include` and stages them for each tool.
Packing the workflow embeds those scripts; the Docker image need not contain them.
Registry access and, on Apple Silicon, support for the Linux amd64 image are needed.
Use an immutable image digest when pinning a production release.

From the repository root:

```bash
cwltool --validate workflows/multimodal-identity-check.cwl
# Copy and edit the example with your actual input paths.
cwltool --parallel --outdir outputs/cwl workflows/multimodal-identity-check.cwl params/identity-check.example.yml
```

The example names placeholder CRAM data and the expected test parquet filenames;
it is a template, not a bundled test dataset. File paths in the job YAML resolve
relative to that YAML file. `sites` and `probe_chemistry` are optional file overrides;
when omitted, the tools use the panel files bundled inside Docker. No CWL `File`
defaults are declared, so CAVATICA does not try to stage those container paths.
To override either file on CAVATICA, upload it to project storage and select it
as a task input. The published `v1.0.0` image contains both default panel files
with checksums matching this checkout. Pass only the parquet
pairs for array types present in your data. Their basenames must follow the
existing script's `<prefix>-<manifest-name>-methyl-snp{s,-p-values}.parquet` convention.

Every CRAM requires a `.cram.crai` secondary file. The reference requires an
adjacent `.fai`, which also determines placed-site ordering. Keep the panel's
`.bed` suffix. Prefixes must be unique and nonempty, with at least one prefix; use only letters,
digits, `.`, `_` and `-`. Preflight rejects any parquet not claimed by a listed
prefix and supported array type, prefixes without beta files, and missing p-value
pairs when detection masking is enabled.
Files staged into the same input directory must have unique basenames; the tools
reject duplicates. The workflow exposes all calling and comparison thresholds
with the scripts' defaults, including depth 6, minimum 30 sites, and both match
thresholds 0.8. Sex chromosomes remain excluded from scores by default.
Every workflow input with a default has an optional CWL type and can be omitted
from the job YAML; its declared default is used when omitted.

To use existing sequencing VCFs, set `crams: []` and supply
`existing_seq_vcfs` as a list of `File` objects ending in `.vcf` or `.vcf.gz`.
Other extensions (including `.bcf` and `.vcf.bgz`) are rejected before calling.
Sequencing readers recover BA_/BS_ identifiers at the start of VCF basenames;
retain those names when using a manifest or deduplicating samples. New CRAMs and existing VCFs may
also be combined. Avoid supplying both a CRAM and an existing VCF for the same
sample. This initial workflow requires the reference FASTA and FAI even in a
VCF-only run. It does not implement `00`'s output-directory skip logic; supplied
VCFs are explicit inputs and job reuse belongs to the CWL runner's cache.

By default, a sequencing or array sample with no usable genotypes fails comparison
and the workflow returns no output files, even though comparison wrote tables in
its job directory. Empty sample names remain in the job log. After reviewing cohort
QC, set `allow_empty_seq_samples: true` and/or `allow_empty_array_samples: true` to
retain zero-site samples in successful reports. These flags do not turn insufficient
data into a match; ordinary R errors still fail the workflow.

The outputs are called sequencing VCFs, one array VCF directory and genotype TSV
per prefix, the union BED, `identity_all_matches.tsv`, and
`identity_opposite_hom_sites.tsv`. `array_vs_array: true` also produces
`identity_array_pairs.tsv`; otherwise that output is null. `gzip_out: true`
appends `.gz` to all report filenames.

Set `output_basename: my-cohort` to prepend `my-cohort_` to report and array output filenames
in a final step, for example `my-cohort_identity_all_matches.tsv`. This includes
genotype tables, the union BED, optional and compressed reports,
and files inside array VCF directories. Exported directory names also receive
the prefix. Omit the input or leave it empty to retain the original names.
Sequencing VCF basenames stay unchanged so they can be reused in `existing_seq_vcfs`.
The value may contain only letters, digits, `.`, `_` and `-`; preflight rejects
spaces, path separators and glob metacharacters before analysis starts. A CommandLineTool copies the completed
outputs to their prefixed names, including files inside directories. Report contents,
including recorded VCF filenames, retain the names used during analysis.

## Validation performed

All tool definitions and the workflow pass `cwltool --validate` and pack with
embedded scripts and shared R code. Workflow validation retains the existing
warnings about optional workflow ports connected to required tool ports and
CAVATICA reference suggestions. Run `python3 scripts/tests/check-cwl-review.py`
for the review regressions: input validation, failure before CRAM calling,
supported VCF extensions, filename reuse, and optional/compressed output collection.
These orchestration checks use temporary copies without Docker requirements.

The [CAVATICA test run](https://cavatica.sbgenomics.com/u/sicklera/methylation-dev/tasks/86def322-ca0b-4928-9bec-d77f89be59d1/#)
linked in PR #5 used the real sample pairs described in the main README. Reviewers
also ran PR head `de7da28` end to end using synthetic inputs and the published
`v1.0.0` image: two prefixes, supplied VCFs, an output prefix and array-versus-array
reports, with each array ranking its sequencing partner first. The image's bundled
panel checksums were independently rechecked while addressing the review. These
runs establish the original analysis wiring; the new preflight and naming behavior
are covered by the local regression checks above.
