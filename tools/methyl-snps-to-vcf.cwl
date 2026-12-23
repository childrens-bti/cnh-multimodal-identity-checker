# CWL wrapper for an existing repository script or orchestrator command.
# Keep label/doc metadata with each port so CWL runners can display its purpose.
cwlVersion: v1.2
class: CommandLineTool
requirements:
  InlineJavascriptRequirement:
    expressionLib:
    - |-
      function stage(name, files) {
        var seen = {};
        files.forEach(function(f) {
          if (name === "seq-vcfs" && !/\.vcf(\.gz)?$/.test(f.basename))
            throw new Error("Unsupported VCF name: " + f.basename + "; expected .vcf or .vcf.gz");
          if (seen[f.basename]) throw new Error("Duplicate staged basename: " + f.basename);
          seen[f.basename] = true;
        });
        return {class: "Directory", basename: name, listing: files};
      }
  # Use the same project image documented in the repository README.
  DockerRequirement:
    dockerPull: pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0
  # The R interfaces enumerate directories; stage explicit files together.
  # The stage() helper rejects duplicate basenames rather than overwriting them.
  InitialWorkDirRequirement:
    listing:
    - class: File
      basename: 02-methyl-snps-to-vcf.R
      contents:
        $include: ../scripts/02-methyl-snps-to-vcf.R
    # Name the destination explicitly; CAVATICA flattens embedded Directory files.
    - entryname: lib/vcf-genotypes.R
      entry:
        $include: ../scripts/lib/vcf-genotypes.R
    - entry: $(stage("parquets", inputs.parquets))
    - entry: $(stage("seq-vcfs", inputs.seq_vcfs))
baseCommand: Rscript
arguments:
- position: -1
  valueFrom: 02-methyl-snps-to-vcf.R
- --snp_dir
- parquets
- --seq_vcf_dir
- seq-vcfs
- --vcf_out_dir
- $(inputs.prefix + "-array-vcfs")
- --sites_out
- $(inputs.prefix + "-array_rs_sites.bed")
- --tidy_out
- $(inputs.prefix + "-array_genotypes_hg38.tsv")
- prefix: --sites
  valueFrom: >-
    $(inputs.sites ? inputs.sites.path : "/opt/cnh-multimodal-identity-checker/panel/array_rs_sites.bed")
- prefix: --probe_chemistry
  valueFrom: >-
    $(inputs.probe_chemistry ? inputs.probe_chemistry.path : "/opt/cnh-multimodal-identity-checker/panel/array_rs_probe_chemistry.tsv")
inputs:
  parquets:
    type: File[]
    label: Methylation SNP parquet files
    doc: SNP beta and detection p-value parquet pairs from methylation preprocessing. Preserve the <prefix>-<manifest-name>-methyl-snps.parquet
      and <prefix>-<manifest-name>-methyl-snp-p-values.parquet basenames. Supply the pairs for the array
      types present in your data; files staged together must have unique basenames.
  prefix:
    type: string
    inputBinding:
      prefix: --prefix
    label: Cohort prefix
    doc: Nonempty cohort prefix matching the supplied parquet basenames. This tool processes all available
      supported array types for that prefix and includes it in output filenames.
  seq_vcfs:
    type: File[]
    label: Sequencing VCFs
    doc: Sequencing VCFs at the array SNP panel sites, with unique basenames ending in .vcf or .vcf.gz. They are staged together
      into a directory for the existing R readers. Array conversion uses them to name alleles and cross-check
      orientation; comparison uses them to score identity.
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
    type: double
    inputBinding:
      prefix: --het_min
    default: 0.25
    label: Lower SNP beta cutoff
    doc: Betas at or below this value have high-beta allele dosage 0 before orientation. Betas above this
      value and at or below het_max are heterozygous. Require 0 <= het_min < het_max <= 1.
  het_max:
    type: double
    inputBinding:
      prefix: --het_max
    default: 0.75
    label: Upper SNP beta cutoff
    doc: Betas above this value have high-beta allele dosage 2 before orientation. Betas above het_min
      and at or below this value are heterozygous. Require 0 <= het_min < het_max <= 1.
  min_detp:
    type: double
    inputBinding:
      prefix: --min_detp
    default: 0.01
    label: Detection p-value cutoff
    doc: Mask SNP measurements whose detection p-value exceeds this cutoff. Despite the script option
      name, this is an upper cutoff. Require 0 < min_detp <= 1; setting 1 disables detection p-value masking
      and permits missing p-value files.
  min_flip_seq:
    type: int
    inputBinding:
      prefix: --min_flip_seq
    default: 8
    label: Minimum sequencing genotypes for orientation cross-check
    doc: Minimum number of sequencing genotypes at a site before the allele-frequency cross-check can
      report a disagreement with probe chemistry. At least 1; this check reports disagreement and does
      not change the chemistry-based orientation.
  flip_margin:
    type: double
    inputBinding:
      prefix: --flip_margin
    default: 0.15
    label: Orientation cross-check margin
    doc: Required advantage in allele-frequency agreement for the alternative orientation before reporting
      a chemistry disagreement. Value between 0 and 1; this is a diagnostic threshold and does not flip
      genotypes.
  allow_confounded:
    type: boolean
    inputBinding:
      prefix: --allow_confounded
    default: false
    label: Allow bisulfite-confounded probes
    doc: Keep probes whose extension reaction is confounded by bisulfite conversion. By default these
      probes are dropped; the supported 450k, EPICv1, and EPICv2 identity probes are not confounded.
outputs:
  array_vcf_dir:
    type: Directory
    outputBinding:
      glob: $(inputs.prefix + "-array-vcfs")
      loadListing: shallow_listing
    label: Array VCF directory
    doc: Directory containing one oriented GRCh38 genotype VCF per array type present in this cohort.
      Filenames retain the cohort prefix and manifest name for downstream readers.
  placed_sites:
    type: File
    outputBinding:
      glob: $(inputs.prefix + "-array_rs_sites.bed")
    label: Placed array SNP sites
    doc: Array sites actually placed during conversion. The workflow output is array_rs_sites.bed, the
      deduplicated union across cohort prefixes in reference contig and position order; the conversion
      tool emits its per-prefix BED.
  genotypes:
    type: File
    outputBinding:
      glob: $(inputs.prefix + "-array_genotypes_hg38.tsv")
    label: Array genotype table
    doc: Readable <prefix>-array_genotypes_hg38.tsv recording oriented array SNP calls and diagnostic
      fields for this cohort.
label: Convert one methylation cohort prefix to oriented GRCh38 VCFs
doc: Wraps scripts/02-methyl-snps-to-vcf.R for one cohort prefix. Converts methylation SNP betas to GRCh38
  VCFs using probe chemistry for allele orientation, with sequencing VCFs providing REF/ALT and an allele-frequency
  cross-check.
