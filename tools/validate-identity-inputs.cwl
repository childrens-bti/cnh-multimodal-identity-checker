# Validate names without staging CRAMs, reference data or parquets.
cwlVersion: v1.2
class: CommandLineTool
label: Validate identity workflow inputs before analysis
requirements:
  DockerRequirement:
    dockerPull: pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0
  InlineJavascriptRequirement: {}
baseCommand: [bash, -c]
arguments:
- ${
    if (!/^[A-Za-z0-9._-]*$/.test(inputs.output_basename))
      throw new Error("output_basename may contain only letters, digits, dot, underscore and hyphen");
    if (!inputs.prefixes.length) throw new Error("Supply at least one cohort prefix");
    var seen = {};
    inputs.prefixes.forEach(function(p) {
      if (!/^[A-Za-z0-9._-]+$/.test(p)) throw new Error("Invalid cohort prefix " + p);
      if (seen[p]) throw new Error("Duplicate cohort prefix " + p);
      seen[p] = true;
    });
    var names = {};
    inputs.seq_vcf_basenames.forEach(function(n) {
      if (!/\.vcf(\.gz)?$/.test(n)) throw new Error("Unsupported VCF name " + n + "; expected .vcf or .vcf.gz");
      if (names[n]) throw new Error("Duplicate sequencing VCF basename " + n);
      names[n] = true;
    });
    var manifests = ["IlluminaHumanMethylation450k", "IlluminaHumanMethylationEPIC", "IlluminaHumanMethylationEPICv2"];
    var claimed = {};
    var parquets = {};
    inputs.parquet_basenames.forEach(function(n) {
      if (parquets[n]) throw new Error("Duplicate parquet basename " + n);
      parquets[n] = true;
    });
    inputs.prefixes.forEach(function(p) {
      var found = false;
      manifests.forEach(function(m) {
        var stem = p + "-" + m;
        var beta = stem + "-methyl-snps.parquet";
        var detp = stem + "-methyl-snp-p-values.parquet";
        if (parquets[beta]) {
          found = true;
          claimed[beta] = true;
          if (inputs.min_detp < 1 && !parquets[detp]) throw new Error("Missing detection p-value file " + detp);
          if (parquets[detp]) claimed[detp] = true;
        }
      });
      if (!found) throw new Error("No supported beta parquets for cohort prefix " + p);
    });
    var unclaimed = inputs.parquet_basenames.filter(function(n) { return !claimed[n]; });
    if (unclaimed.length) throw new Error("Parquets not claimed by any listed prefix or supported beta pair " + unclaimed.join(", "));
    return "true";
  }
inputs:
  prefixes: string[]
  parquet_basenames: string[]
  seq_vcf_basenames: string[]
  output_basename:
    type: string
    default: ''
  min_detp:
    type: double
    default: 0.01
outputs:
  validated:
    type: boolean
    outputBinding:
      outputEval: $(true)
  checked_prefixes:
    type: string[]
    outputBinding:
      outputEval: $(inputs.prefixes)
  checked_output_basename:
    type: string
    outputBinding:
      outputEval: $(inputs.output_basename)
