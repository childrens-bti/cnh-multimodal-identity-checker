# CWL identity workflow

[`multimodal-identity-check.cwl`](multimodal-identity-check.cwl) replaces the orchestration in
`00-run-identity-check.sh`. Each analysis script is a `CommandLineTool`; CWL
owns the dependencies, per-sample jobs, isolated working directories, and outputs.
The scripts themselves are unchanged.

```mermaid
flowchart LR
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
    M --> N["Prefix all output filenames"]
    S --> N
    A --> N
    U --> N
    N --> O["Named workflow outputs"]
```

## Tools

| Definition in `tools/` | Script or operation | Role |
| --- | --- | --- |
| `call-seq-vcf.cwl` | `scripts/01-call-seq-vcf.sh` | One sequencing VCF per CRAM |
| `methyl-snps-to-vcf.cwl` | `scripts/02-methyl-snps-to-vcf.R` | Array VCF directory, placed BED, and genotype TSV per prefix |
| `union-placed-sites.cwl` | The BED union from `00` | Deduplicate sites and sort using the reference FAI |
| `compare-vcfs.cwl` | `scripts/03-compare-vcfs.R` | One comparison across all sequencing and array samples |
| `prefix-outputs.cwl` | CWL ExpressionTool | Final filename prefix for every workflow output |
| `combine-methyl-snp-parquets.cwl` | `scripts/combine-methyl-snp-parquets.R` | Optional preparation, run separately |
| `make-probe-chemistry.cwl` | `scripts/lib/make_probe_chemistry.R` | Optional reference preparation, run separately |

`00` becomes the workflow. Each tool bundles its own script using `$include`
in `InitialWorkDirRequirement`. The array conversion and comparison tools also
bundle `scripts/lib/vcf-genotypes.R` with an explicit `entryname` of
`lib/vcf-genotypes.R`, preserving the relative path used by their R `source()`
calls. This avoids CAVATICA staging the embedded library at the working directory
root and leaving `lib/` empty. Main script contents are staged as CWL `File` objects
so shell substitutions remain literal. No `scripts` Directory input is required.
`get_crams.sh` handles authenticated input acquisition on a Linux host and starts
Docker itself; stage its resulting indexed CRAMs before running CWL.
`rna-scope/call-rna-crams.sh` is an exploratory RNA coverage experiment, documented
in that directory, rather than a step in the identity analysis.

Combining cohorts is optional: the workflow can process multiple prefixes
independently and compare their samples together. The committed chemistry table
is a reference input; regenerate it only when its underlying definitions change.
Standalone preparation tools also bundle only their required script and accept
the data inputs declared in their CWL.

## Run

Install `cwltool` (for example with `envs/cwl_env.yml`) and Docker. The tools use
`pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest`;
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
as a task input. Rebuild and publish the image with the bundled panel files and
update the app revision before using this behavior on CAVATICA. Pass only the parquet
pairs for array types present in your data. Their basenames must follow the
existing script's `<prefix>-<manifest-name>-methyl-snp{s,-p-values}.parquet` convention.

Every CRAM requires a `.cram.crai` secondary file. The reference requires an
adjacent `.fai`, which also determines placed-site ordering. Keep the panel's
`.bed` suffix. Prefixes must be unique and nonempty, with at least one prefix.
Files staged into the same input directory must have unique basenames; the tools
reject duplicates. The workflow exposes all calling and comparison thresholds
with the scripts' defaults, including depth 6, minimum 30 sites, and both match
thresholds 0.8. Sex chromosomes remain excluded from scores by default.
Every workflow input with a default has an optional CWL type and can be omitted
from the job YAML; its declared default is used when omitted.

To use existing sequencing VCFs, set `crams: []` and supply
`existing_seq_vcfs` as a list of `File` objects. New CRAMs and existing VCFs may
also be combined. Avoid supplying both a CRAM and an existing VCF for the same
sample. This initial workflow requires the reference FASTA and FAI even in a
VCF-only run. It does not implement `00`'s output-directory skip logic; supplied
VCFs are explicit inputs and job reuse belongs to the CWL runner's cache.

The outputs are called sequencing VCFs, one array VCF directory and genotype TSV
per prefix, the union BED, `identity_all_matches.tsv`, and
`identity_opposite_hom_sites.tsv`. `array_vs_array: true` also produces
`identity_array_pairs.tsv`; otherwise that output is null. `gzip_out: true`
appends `.gz` to all report filenames.

Set `output_basename: my-cohort` to prepend `my-cohort_` to every output filename
in a final step, for example `my-cohort_identity_all_matches.tsv`. This includes
sequencing VCFs, genotype tables, the union BED, optional and compressed reports,
and files inside array VCF directories. Exported directory names also receive
the prefix. Omit the input or leave it empty to retain the original names.
The value must not contain path separators. An ExpressionTool sets file basenames
and builds directory listings with renamed files; the CWL runner materializes
these names when exporting the outputs. This step requires no container or shell
script. Report contents, including recorded VCF filenames, retain the names used
during analysis.

## Validation performed

The final prefix step passes local CWL executions with multiple sequencing VCFs,
nested array VCF files and empty directories, an omitted prefix, a prefix containing
spaces, compressed reports, an optional array-pair report, and no newly called VCFs.
These checks run the ExpressionTool directly and verify exported output names and
unchanged file contents. A prefix containing a path separator fails.

All tool definitions and the workflow pass `cwltool --validate`. Mock executions
of a temporary copy with container requirements removed exercise two CRAM jobs,
two prefix jobs, merging supplied VCFs, script-library staging, reference-order
BED deduplication, R logical arguments, and optional/compressed report paths.
The workflow and all five script wrappers also pack successfully, embedding their
required code. Temporary staging checks using each wrapper's packed code verify
the exact file contents and relative library paths, including literal Bash
substitutions. Workflow validation still reports warnings about optional workflow
ports connected to required tool ports. These checks cover CWL orchestration and
code packaging; the analysis has not yet been run through CWL using real inputs
and the project Docker image.
