cwlVersion: v1.2
class: CommandLineTool
label: Prefix workflow output filenames
doc: Copy the completed analysis outputs and prepend output_basename plus an underscore to report and array
  filenames and exported directory name. Files inside array VCF directories are also prefixed.
requirements:
  DockerRequirement:
    dockerPull: pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0
  InlineJavascriptRequirement: {}
  InitialWorkDirRequirement:
    listing:
    - class: File
      basename: 04-prefix-outputs.sh
      contents:
        $include: ../scripts/04-prefix-outputs.sh
baseCommand: bash
arguments:
- position: -1
  valueFrom: 04-prefix-outputs.sh
inputs:
  output_basename:
    type: string?
    default: ''
    inputBinding:
      position: 0
      valueFrom: $(self || "")
    label: Output filename prefix
    doc: Prepend this value plus an underscore to output filenames. Omit or leave empty to retain
      existing names. Only letters, digits, dot, underscore and hyphen are allowed.
      Sequencing VCF basenames are preserved for reuse.
  sequencing_vcfs_in:
    type: File[]
    inputBinding: {position: 1}
    label: Newly called sequencing VCFs
    doc: Sequencing VCFs produced by the calling step; may be empty. Copied with their original basenames.
  array_vcf_dirs_in:
    type: Directory[]
    inputBinding: {position: 2}
    label: Per-prefix array VCF directories
    doc: Array VCF directories to copy, prefixing each directory name and every contained filename.
  array_genotypes_in:
    type: File[]
    inputBinding: {position: 3}
    label: Per-prefix array genotype tables
    doc: Array genotype TSVs produced by conversion.
  placed_sites_in:
    type: File
    inputBinding: {position: 4}
    label: Placed array SNP sites
    doc: Combined placed-site BED produced by the union step.
  all_matches_in:
    type: File
    inputBinding: {position: 5}
    label: Array-versus-sequencing identity report
    doc: Plain or gzip-compressed identity report.
  opposite_hom_sites_in:
    type: File
    inputBinding: {position: 6}
    label: Opposite homozygote site details
    doc: Plain or gzip-compressed opposite homozygote report.
  array_pairs_in:
    type: File?
    inputBinding: {position: 7}
    label: Optional array-versus-array identity report
    doc: Optional plain or gzip-compressed report; remains null when absent.
outputs:
  sequencing_vcfs:
    type: File[]
    outputBinding:
      glob: >-
        $(inputs.sequencing_vcfs_in.map(function(f) { return f.basename; }))
  array_vcf_dirs:
    type: Directory[]
    outputBinding:
      glob: >-
        $(inputs.array_vcf_dirs_in.map(function(f) { return (inputs.output_basename ? inputs.output_basename + "_" : "") + f.basename; }))
  array_genotypes:
    type: File[]
    outputBinding:
      glob: >-
        $(inputs.array_genotypes_in.map(function(f) { return (inputs.output_basename ? inputs.output_basename + "_" : "") + f.basename; }))
  placed_sites:
    type: File
    outputBinding:
      glob: >-
        $((inputs.output_basename ? inputs.output_basename + "_" : "") + inputs.placed_sites_in.basename)
  all_matches:
    type: File
    outputBinding:
      glob: >-
        $((inputs.output_basename ? inputs.output_basename + "_" : "") + inputs.all_matches_in.basename)
  opposite_hom_sites:
    type: File
    outputBinding:
      glob: >-
        $((inputs.output_basename ? inputs.output_basename + "_" : "") + inputs.opposite_hom_sites_in.basename)
  array_pairs:
    type: File?
    outputBinding:
      glob: >-
        $(inputs.array_pairs_in ? [(inputs.output_basename ? inputs.output_basename + "_" : "") + inputs.array_pairs_in.basename] : [])
