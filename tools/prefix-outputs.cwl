cwlVersion: v1.2
class: ExpressionTool
label: Prefix workflow output filenames
doc: Set output basenames to output_basename plus an underscore and the original name. The CWL
  runner materializes renamed files and directory listings when exporting the workflow outputs.
requirements:
  InlineJavascriptRequirement: {}
  LoadListingRequirement:
    loadListing: deep_listing
inputs:
  output_basename:
    type: string?
    default: ''
    label: Output filename prefix
    doc: Prepend this value plus an underscore to output filenames. Omit or leave empty to retain
      existing names. Path separators are not allowed.
  sequencing_vcfs_in:
    type: File[]
    label: Newly called sequencing VCFs
    doc: Sequencing VCFs produced by the calling step; may be empty.
  array_vcf_dirs_in:
    type: Directory[]
    label: Per-prefix array VCF directories
    doc: Array VCF directories whose exported names and contained filenames receive the prefix.
  array_genotypes_in:
    type: File[]
    label: Per-prefix array genotype tables
    doc: Array genotype TSVs produced by conversion.
  placed_sites_in:
    type: File
    label: Placed array SNP sites
    doc: Combined placed-site BED produced by the union step.
  all_matches_in:
    type: File
    label: Array-versus-sequencing identity report
    doc: Plain or gzip-compressed identity report.
  opposite_hom_sites_in:
    type: File
    label: Opposite homozygote site details
    doc: Plain or gzip-compressed opposite homozygote report.
  array_pairs_in:
    type: File?
    label: Optional array-versus-array identity report
    doc: Optional plain or gzip-compressed report; remains null when absent.
outputs:
  sequencing_vcfs:
    type: File[]
  array_vcf_dirs:
    type: Directory[]
  array_genotypes:
    type: File[]
  placed_sites:
    type: File
  all_matches:
    type: File
  opposite_hom_sites:
    type: File
  array_pairs:
    type: File?

expression: |
  ${
    var basename = inputs.output_basename || "";
    if (/[\/\\]/.test(basename)) {
      throw new Error("output_basename must not contain path separators");
    }
    var prefix = basename ? basename + "_" : "";
    function rename(entry, topLevel) {
      if (entry === null) { return null; }
      if (Array.isArray(entry)) {
        return entry.map(function(item) { return rename(item, topLevel); });
      }
      if (entry.class === "Directory") {
        // Anonymous directories let the runner materialize the renamed listing,
        // rather than copy the original directory with its original filenames.
        return {
          "class": "Directory",
          basename: (topLevel ? prefix : "") + entry.basename,
          listing: (entry.listing || []).map(function(item) { return rename(item, false); })
        };
      }
      var file = JSON.parse(JSON.stringify(entry));
      file.basename = prefix + entry.basename;
      // Keep the source location and let the runner recompute path-derived fields.
      delete file.path;
      delete file.dirname;
      delete file.nameroot;
      delete file.nameext;
      if (file.secondaryFiles) {
        file.secondaryFiles = rename(file.secondaryFiles, false);
      }
      return file;
    }
    return {
      sequencing_vcfs: rename(inputs.sequencing_vcfs_in, true),
      array_vcf_dirs: rename(inputs.array_vcf_dirs_in, true),
      array_genotypes: rename(inputs.array_genotypes_in, true),
      placed_sites: rename(inputs.placed_sites_in, true),
      all_matches: rename(inputs.all_matches_in, true),
      opposite_hom_sites: rename(inputs.opposite_hom_sites_in, true),
      array_pairs: rename(inputs.array_pairs_in, true)
    };
  }
