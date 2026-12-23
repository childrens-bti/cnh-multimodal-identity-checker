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
      basename: 03-compare-vcfs.R
      contents:
        $include: ../scripts/03-compare-vcfs.R
    # Name the destination explicitly; CAVATICA flattens embedded Directory files.
    - entryname: lib/vcf-genotypes.R
      entry:
        $include: ../scripts/lib/vcf-genotypes.R
    - entry: ${ var files = []; inputs.array_vcf_dirs.forEach(function(d) { files = files.concat(d.listing.filter(function(f)
        { return f.class === "File" && /-methyl-snp-genotypes\.hg38\.vcf$/.test(f.basename); })); });
        return stage("array-vcfs", files); }
    - entry: $(stage("seq-vcfs", inputs.seq_vcfs))
  # Load directory members before collecting per-prefix VCFs for comparison.
  LoadListingRequirement:
    loadListing: shallow_listing
baseCommand: Rscript
arguments:
- position: -1
  valueFrom: 03-compare-vcfs.R
- --array_vcf_dir
- array-vcfs
- --seq_vcf_dir
- seq-vcfs
- --all_matches_out
- identity_all_matches.tsv
- --opposite_hom_out
- identity_opposite_hom_sites.tsv
- --array_pairs_out
- identity_array_pairs.tsv
inputs:
  array_vcf_dirs:
    type: Directory[]
    loadListing: shallow_listing
    label: Array VCF directories
    doc: Per-prefix directories produced by methyl-snps-to-vcf.cwl. Their *-methyl-snp-genotypes.hg38.vcf
      files are collected into one directory so all array samples are compared together. Duplicate VCF
      basenames are rejected.
  seq_vcfs:
    type: File[]
    label: Sequencing VCFs
    doc: Sequencing VCFs at the array SNP panel sites, with unique basenames ending in .vcf or .vcf.gz. They are staged together
      into a directory for the existing R readers. Array conversion uses them to name alleles and cross-check
      orientation; comparison uses them to score identity.
  sites:
    type: File
    inputBinding:
      prefix: --sites
    label: Placed array SNP BED
    doc: Combined placed-site BED from union-placed-sites.cwl, defining the array site universe for identity
      comparisons.
  seq_manifest:
    type: File?
    inputBinding:
      prefix: --seq_manifest
    label: Optional sequencing assay manifest
    doc: Optional TSV supplying experimental_strategy as the seq_assay report column. Assay labels do
      not affect identity scores or verdicts. Omit this input to run without assay annotations.
  min_depth:
    type: int
    inputBinding:
      prefix: --min_depth
    default: 6
    label: Minimum sequencing genotype depth
    doc: Set aside sequencing genotypes whose summed FORMAT/AD is below this depth. Set 0 to disable the
      filter. Genotypes without AD are retained and counted separately.
  concordance_at:
    type: double
    inputBinding:
      prefix: --concordance_at
    default: 0.8
    label: Minimum exact genotype concordance
    doc: Minimum concordance required for a match, alongside match_at on heterozygous-versus-homozygous
      agreement. Both thresholds must be met; pairs below the shared-site minimum receive an insufficient-sites
      verdict.
  match_at:
    type: double
    inputBinding:
      prefix: --match_at
    default: 0.8
    label: Minimum heterozygosity agreement
    doc: Minimum het_agree required for a match, alongside concordance_at on exact genotype concordance.
      Candidate sequencing partners are ranked by het_agree.
  min_sites:
    type: int
    inputBinding:
      prefix: --min_sites
    default: 30
    label: Minimum shared genotype sites
    doc: Minimum number of shared called sites required for a MATCH or MISMATCH verdict. Pairs with fewer
      sites receive insufficient_sites.
  tentative_sites_below:
    type: int
    inputBinding:
      prefix: --tentative_sites_below
    default: 40
    label: Tentative match site cutoff
    doc: A pair that clears the match thresholds but shares fewer sites than this receives TENTATIVE_MATCH.
  tentative_het_below:
    type: double
    inputBinding:
      prefix: --tentative_het_below
    default: 0.85
    label: Tentative match agreement cutoff
    doc: A pair that clears the match thresholds but has het_agree below this receives TENTATIVE_MATCH,
      even if enough sites are shared.
  # R optparse logical options take explicit TRUE/FALSE values.
  array_vs_array:
    type: boolean
    default: false
    inputBinding:
      prefix: --array_vs_array
      valueFrom: '$(self ? "TRUE" : "FALSE")'
    label: Compare arrays with each other
    doc: Also score array-versus-array pairs and write identity_array_pairs.tsv. When false, the array_pairs
      output is null.
  allow_empty_seq_samples:
    type: boolean
    default: false
    inputBinding:
      prefix: --allow_empty_seq_samples
      valueFrom: '$(self ? "TRUE" : "FALSE")'
    label: Allow sequencing samples with no usable genotypes
    doc: Allow successful exit when an individual sequencing sample has no usable panel genotypes. It
      remains represented in the report with zero sites. By default such samples fail the run; this option
      does not make insufficient data a match.
  allow_empty_array_samples:
    type: boolean
    default: false
    inputBinding:
      prefix: --allow_empty_array_samples
      valueFrom: '$(self ? "TRUE" : "FALSE")'
    label: Allow array samples with no usable genotypes
    doc: Allow successful exit when an individual array sample has all its genotypes masked. It remains
      represented in the report with zero sites. By default such samples fail the run; this option does
      not make insufficient data a match.
  include_sex_chrom:
    type: boolean
    default: false
    inputBinding:
      prefix: --include_sex_chrom
      valueFrom: '$(self ? "TRUE" : "FALSE")'
    label: Score sex chromosome sites
    doc: Include chrX and chrY sites in identity scores. By default these sites are excluded from scores
      because unrelated males can agree at homozygous chrX sites; chrX genotype counts are still reported.
  gzip_out:
    type: boolean
    default: false
    inputBinding:
      prefix: --gzip_out
      valueFrom: '$(self ? "TRUE" : "FALSE")'
    label: Compress report tables
    doc: Write report TSVs with gzip compression and append .gz to their filenames. Applies to all_matches,
      opposite_hom_sites, and array_pairs when enabled.
outputs:
  all_matches:
    type: File
    outputBinding:
      glob: '$("identity_all_matches.tsv" + (inputs.gzip_out ? ".gz" : ""))'
    label: Array-versus-sequencing identity report
    doc: identity_all_matches.tsv containing every array-versus-sequencing pair, genotype agreement scores,
      site counts, partner rankings, and identity verdicts. The filename ends in .tsv.gz when gzip_out
      is true.
  opposite_hom_sites:
    type: File
    outputBinding:
      glob: '$("identity_opposite_hom_sites.tsv" + (inputs.gzip_out ? ".gz" : ""))'
    label: Opposite homozygote site details
    doc: identity_opposite_hom_sites.tsv detailing opposite-homozygote disagreements behind n_opposite_hom
      for MATCH and TENTATIVE_MATCH pairs. The filename ends in .tsv.gz when gzip_out is true.
  # This report is absent when array_vs_array is false.
  array_pairs:
    type: File?
    outputBinding:
      glob: '$(inputs.array_vs_array ? "identity_array_pairs.tsv" + (inputs.gzip_out ? ".gz" : "") : [])'
    label: Optional array-versus-array identity report
    doc: identity_array_pairs.tsv containing array-versus-array comparisons when array_vs_array is true.
      Null otherwise. The filename ends in .tsv.gz when gzip_out is true.
label: Compare all array samples against all sequencing samples
doc: Wraps scripts/03-compare-vcfs.R. Compares all staged array samples with all sequencing samples over
  the placed-site BED and optionally compares arrays with each other. Both heterozygosity agreement and
  exact concordance gate match verdicts.
