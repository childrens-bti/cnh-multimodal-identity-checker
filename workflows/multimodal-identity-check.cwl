# Main identity workflow: CWL replaces scripts/00-run-identity-check.sh.
# Keep label/doc metadata with each port so CWL runners can display its purpose.
cwlVersion: v1.2
class: Workflow
$namespaces:
  sbg: https://sevenbridges.com
"sbg:links":
- id: 'https://github.com/childrens-bti/cnh-multimodal-identity-checker/releases/tag/v1.0.0'
  label: github-release
label: Methylation array versus sequencing identity check
doc: CWL replacement for scripts/00-run-identity-check.sh. Calls each CRAM and converts each prefix independently,
  unions placed sites, compares all samples together, then optionally prefixes reports and array outputs. Sequencing VCF basenames remain reusable.
requirements:
  ScatterFeatureRequirement: {}
  MultipleInputFeatureRequirement: {}
  StepInputExpressionRequirement: {}
  InlineJavascriptRequirement: {}
inputs:
  output_basename:
    type: string?
    default: ''
    label: Output filename prefix
    doc: Final step prepends this value plus an underscore to report and array output filenames, including files
      inside array VCF directories, and exported directory names. Omit or leave empty to retain
      existing names. Only letters, digits, dot, underscore and hyphen are allowed. Checked before analysis.
      Sequencing VCF filenames are preserved for reuse. Report contents retain the analysis filenames.
  crams:
    type: File[]?
    default: []
    secondaryFiles:
    - pattern: .crai
      required: true
    label: Sequencing CRAMs
    doc: Indexed sequencing CRAMs to genotype at the array panel sites. Each file requires an adjacent
      <name>.cram.crai. Set to an empty list when supplying existing_seq_vcfs instead; CRAMs and supplied
      VCFs can also be combined without duplicating samples.
  existing_seq_vcfs:
    type: File[]?
    default: []
    label: Existing sequencing VCFs
    doc: Sequencing VCFs called separately at the array panel sites using the same GRCh38 reference. These
      join newly called VCFs for array orientation and comparison. Basenames must end in .vcf or .vcf.gz
      and start with the original BA_/BS_ identifier when using a sequencing manifest. Retain FORMAT/AD for depth filtering,
      and avoid supplying a CRAM for a sample already represented here.
  reference:
    type: File
    secondaryFiles:
    - pattern: .fai
      required: true
    label: Reference Fasta
    sbg:suggestedValue:
      class: File
      path: 60639014357c3a53540ca7a3
      name: Homo_sapiens_assembly38.fasta
      secondaryFiles:
      - class: File
        path: 60639016357c3a53540ca7af
        name: Homo_sapiens_assembly38.fasta.fai
    doc: Reference FASTA matching the sequencing alignments and panel coordinates. Requires an adjacent
      <reference>.fai. The workflow also uses that index to order placed sites and currently requires
      the FASTA even when all sequencing VCFs are supplied.
  parquets:
    type: File[]
    label: Methylation SNP parquet files
    doc: SNP beta and detection p-value parquet pairs from methylation preprocessing. Preserve the <prefix>-<manifest-name>-methyl-snps.parquet
      and <prefix>-<manifest-name>-methyl-snp-p-values.parquet basenames. Supply the pairs for the array
      types present in your data; files staged together must have unique basenames. Preflight rejects
      files not claimed by a listed prefix and supported array type.
  prefixes:
    type: string[]
    doc: Unique, nonempty cohort prefixes using letters, digits, dot, underscore or hyphen and matching the parquet basenames. Supply at least one prefix.
      The workflow runs the array conversion once per prefix and compares all resulting samples together.
    label: Cohort prefixes
  sites:
    type: File?
    label: Array SNP panel BED
    doc: GRCh38 BED containing the array rs identity SNP sites. Keep the .bed suffix so bcftools interprets
      coordinates correctly. The chemistry table must agree with these coordinates. When omitted, uses
      /opt/cnh-multimodal-identity-checker/panel/array_rs_sites.bed inside Docker. Extra sites not measured
      by the arrays do not contribute to matching.
  probe_chemistry:
    type: File?
    label: Probe chemistry table
    doc: Probe chemistry TSV describing strand, high-beta allele, and bisulfite confounding per probe
      and platform. Used to orient array genotypes against sequencing REF/ALT. Must follow the repository
      schema and agree with the panel BED. When omitted, uses
      /opt/cnh-multimodal-identity-checker/panel/array_rs_probe_chemistry.tsv inside Docker.
  het_min:
    type: double?
    default: 0.25
    label: Lower SNP beta cutoff
    doc: Betas at or below this value have high-beta allele dosage 0 before orientation. Betas above this
      value and at or below het_max are heterozygous. Require 0 <= het_min < het_max <= 1.
  het_max:
    type: double?
    default: 0.75
    label: Upper SNP beta cutoff
    doc: Betas above this value have high-beta allele dosage 2 before orientation. Betas above het_min
      and at or below this value are heterozygous. Require 0 <= het_min < het_max <= 1.
  min_detp:
    type: double?
    default: 0.01
    label: Detection p-value cutoff
    doc: Mask SNP measurements whose detection p-value exceeds this cutoff. Despite the script option
      name, this is an upper cutoff. Require 0 < min_detp <= 1; setting 1 disables detection p-value masking
      and permits missing p-value files.
  min_flip_seq:
    type: int?
    default: 8
    label: Minimum sequencing genotypes for orientation cross-check
    doc: Minimum number of sequencing genotypes at a site before the allele-frequency cross-check can
      report a disagreement with probe chemistry. At least 1; this check reports disagreement and does
      not change the chemistry-based orientation.
  flip_margin:
    type: double?
    default: 0.15
    label: Orientation cross-check margin
    doc: Required advantage in allele-frequency agreement for the alternative orientation before reporting
      a chemistry disagreement. Value between 0 and 1; this is a diagnostic threshold and does not flip
      genotypes.
  allow_confounded:
    type: boolean?
    default: false
    label: Allow bisulfite-confounded probes
    doc: Keep probes whose extension reaction is confounded by bisulfite conversion. By default these
      probes are dropped; the supported 450k, EPICv1, and EPICv2 identity probes are not confounded.
  seq_manifest:
    type: File?
    label: Optional sequencing assay manifest
    doc: Optional TSV supplying experimental_strategy as the seq_assay report column. Assay labels do
      not affect identity scores or verdicts. Omit this input to run without assay annotations.
  min_depth:
    type: int?
    default: 6
    label: Minimum sequencing genotype depth
    doc: Set aside sequencing genotypes whose summed FORMAT/AD is below this depth. Set 0 to disable the
      filter. Genotypes without AD are retained and counted separately.
  concordance_at:
    type: double?
    default: 0.8
    label: Minimum exact genotype concordance
    doc: Minimum concordance required for a match, alongside match_at on heterozygous-versus-homozygous
      agreement. Both thresholds must be met; pairs below the shared-site minimum receive an insufficient-sites
      verdict.
  match_at:
    type: double?
    default: 0.8
    label: Minimum heterozygosity agreement
    doc: Minimum het_agree required for a match, alongside concordance_at on exact genotype concordance.
      Candidate sequencing partners are ranked by het_agree.
  min_sites:
    type: int?
    default: 30
    label: Minimum shared genotype sites
    doc: Minimum number of shared called sites required for a MATCH or MISMATCH verdict. Pairs with fewer
      sites receive insufficient_sites.
  tentative_sites_below:
    type: int?
    default: 40
    label: Tentative match site cutoff
    doc: A pair that clears the match thresholds but shares fewer sites than this receives TENTATIVE_MATCH.
  tentative_het_below:
    type: double?
    default: 0.85
    label: Tentative match agreement cutoff
    doc: A pair that clears the match thresholds but has het_agree below this receives TENTATIVE_MATCH,
      even if enough sites are shared.
  array_vs_array:
    type: boolean?
    default: false
    label: Compare arrays with each other
    doc: Also score array-versus-array pairs and write identity_array_pairs.tsv. When false, the array_pairs
      output is null.
  allow_empty_seq_samples:
    type: boolean?
    default: false
    label: Allow sequencing samples with no usable genotypes
    doc: Allow successful exit when an individual sequencing sample has no usable panel genotypes. It
      remains represented in the report with zero sites. By default such samples fail the run and no workflow outputs are returned; sample names remain
      in the job log. Enable this flag after reviewing cohort QC. This option
      does not make insufficient data a match.
  allow_empty_array_samples:
    type: boolean?
    default: false
    label: Allow array samples with no usable genotypes
    doc: Allow successful exit when an individual array sample has all its genotypes masked. It remains
      represented in the report with zero sites. By default such samples fail the run and no workflow outputs are returned; sample names remain
      in the job log. Enable this flag after reviewing cohort QC. This option does
      not make insufficient data a match.
  include_sex_chrom:
    type: boolean?
    default: false
    label: Score sex chromosome sites
    doc: Include chrX and chrY sites in identity scores. By default these sites are excluded from scores
      because unrelated males can agree at homozygous chrX sites; chrX genotype counts are still reported.
  gzip_out:
    type: boolean?
    default: false
    label: Compress report tables
    doc: Write report TSVs with gzip compression and append .gz to their filenames. Applies to all_matches,
      opposite_hom_sites, and array_pairs when enabled.
# output_basename prefixes reports and array outputs; sequencing VCF names are preserved.
outputs:
  sequencing_vcfs:
    type: File[]
    outputSource: prefix_outputs/sequencing_vcfs
    label: Newly called sequencing VCFs
    doc: One <CRAM-basename>.bcf.called.vcf per input CRAM. This output contains newly called VCFs only;
      existing_seq_vcfs remain inputs. Empty when no CRAMs are supplied.
  array_vcf_dirs:
    type: Directory[]
    outputSource: prefix_outputs/array_vcf_dirs
    label: Per-prefix array VCF directories
    doc: One <prefix>-array-vcfs directory per cohort prefix, containing oriented GRCh38 genotype VCFs
      for the supported array types present in that cohort.
  array_genotypes:
    type: File[]
    outputSource: prefix_outputs/array_genotypes
    label: Per-prefix array genotype tables
    doc: One <prefix>-array_genotypes_hg38.tsv per cohort prefix, recording oriented array SNP calls and
      diagnostic fields.
  placed_sites:
    type: File
    outputSource: prefix_outputs/placed_sites
    label: Placed array SNP sites
    doc: Array sites actually placed during conversion. The workflow output is array_rs_sites.bed, the
      deduplicated union across cohort prefixes in reference contig and position order; the conversion
      tool emits its per-prefix BED.
  all_matches:
    type: File
    outputSource: prefix_outputs/all_matches
    label: Array-versus-sequencing identity report
    doc: identity_all_matches.tsv containing every array-versus-sequencing pair, genotype agreement scores,
      site counts, partner rankings, and identity verdicts. The filename ends in .tsv.gz when gzip_out
      is true.
  opposite_hom_sites:
    type: File
    outputSource: prefix_outputs/opposite_hom_sites
    label: Opposite homozygote site details
    doc: identity_opposite_hom_sites.tsv detailing opposite-homozygote disagreements behind n_opposite_hom
      for MATCH and TENTATIVE_MATCH pairs. The filename ends in .tsv.gz when gzip_out is true.
  array_pairs:
    type: File?
    outputSource: prefix_outputs/array_pairs
    label: Optional array-versus-array identity report
    doc: identity_array_pairs.tsv containing array-versus-array comparisons when array_vs_array is true.
      Null otherwise. The filename ends in .tsv.gz when gzip_out is true.
# Scatter independent calls/conversions, then gather all samples for comparison.
steps:
  validate_inputs:
    run: ../tools/validate-identity-inputs.cwl
    in:
      prefixes: prefixes
      parquet_basenames:
        source: parquets
        valueFrom: $(self.map(function(f) { return f.basename; }))
      seq_vcf_basenames:
        source: existing_seq_vcfs
        valueFrom: $((self || []).map(function(f) { return f.basename; }))
      output_basename: output_basename
      min_detp: min_detp
    out: [validated, checked_prefixes, checked_output_basename]
    label: Reject incomplete or unsupported inputs before calling CRAMs
  call_seq:
    run: ../tools/call-seq-vcf.cwl
    scatter: cram
    in:
      validated: validate_inputs/validated
      cram: crams
      sites: sites
      reference: reference
    out:
    - vcf
    label: Call sequencing SNP genotypes
    doc: Run the existing sequencing caller independently for each CRAM. An empty CRAM list skips these
      jobs; supplied sequencing VCFs are connected to later steps.
  convert_arrays:
    run: ../tools/methyl-snps-to-vcf.cwl
    scatter: prefix
    in:
      parquets: parquets
      prefix: validate_inputs/checked_prefixes
      # Flatten newly called and supplied VCFs into one collection.
      seq_vcfs:
        source:
        - call_seq/vcf
        - existing_seq_vcfs
        linkMerge: merge_flattened
      sites: sites
      probe_chemistry: probe_chemistry
      het_min: het_min
      het_max: het_max
      min_detp: min_detp
      min_flip_seq: min_flip_seq
      flip_margin: flip_margin
      allow_confounded: allow_confounded
    out:
    - array_vcf_dir
    - placed_sites
    - genotypes
    label: Convert array SNP measurements
    doc: Run array conversion independently for each cohort prefix using all supplied and newly called
      sequencing VCFs. Each job writes a separate VCF directory, placed-site BED, and genotype table.
  # Preserve the shell orchestrator's placed-site union before scoring.
  union_sites:
    run: ../tools/union-placed-sites.cwl
    in:
      reference: reference
      beds: convert_arrays/placed_sites
    out:
    - sites
    label: Union placed array sites
    doc: 'Reproduce the BED union from the shell orchestrator: deduplicate sites across prefixes and sort
      them using the reference FAI before comparison.'
  compare:
    run: ../tools/compare-vcfs.cwl
    in:
      array_vcf_dirs: convert_arrays/array_vcf_dir
      # Flatten newly called and supplied VCFs into one collection.
      seq_vcfs:
        source:
        - call_seq/vcf
        - existing_seq_vcfs
        linkMerge: merge_flattened
      sites: union_sites/sites
      seq_manifest: seq_manifest
      min_depth: min_depth
      concordance_at: concordance_at
      match_at: match_at
      min_sites: min_sites
      tentative_sites_below: tentative_sites_below
      tentative_het_below: tentative_het_below
      array_vs_array: array_vs_array
      allow_empty_seq_samples: allow_empty_seq_samples
      allow_empty_array_samples: allow_empty_array_samples
      include_sex_chrom: include_sex_chrom
      gzip_out: gzip_out
    out:
    - all_matches
    - opposite_hom_sites
    - array_pairs
    label: Compare all samples together
    doc: Collect all cohort array VCFs and all supplied/new sequencing VCFs for one comparison run using
      the combined placed-site BED.
  prefix_outputs:
    run: ../tools/prefix-outputs.cwl
    in:
      output_basename: validate_inputs/checked_output_basename
      sequencing_vcfs_in: call_seq/vcf
      array_vcf_dirs_in: convert_arrays/array_vcf_dir
      array_genotypes_in: convert_arrays/genotypes
      placed_sites_in: union_sites/sites
      all_matches_in: compare/all_matches
      opposite_hom_sites_in: compare/opposite_hom_sites
      array_pairs_in: compare/array_pairs
    out: [sequencing_vcfs, array_vcf_dirs, array_genotypes, placed_sites, all_matches, opposite_hom_sites, array_pairs]
    label: Prefix reports and array outputs
    doc: Copy completed reports and array outputs with the requested filename prefix after comparison.
      Preserve sequencing VCF basenames for reuse.
