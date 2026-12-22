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
      basename: combine-methyl-snp-parquets.R
      contents:
        $include: ../scripts/combine-methyl-snp-parquets.R
    - entry: $(stage("parquets", inputs.parquets))
baseCommand: Rscript
arguments:
- position: -1
  valueFrom: combine-methyl-snp-parquets.R
- --snp_dir
- parquets
- --out_dir
- combined-parquets
inputs:
  parquets:
    type: File[]
    label: Methylation SNP parquet files
    doc: SNP beta and detection p-value parquet pairs from methylation preprocessing. Preserve the <prefix>-<manifest-name>-methyl-snps.parquet
      and <prefix>-<manifest-name>-methyl-snp-p-values.parquet basenames. Supply the pairs for the array
      types present in your data; files staged together must have unique basenames.
  prefixes:
    type: string[]
    default: []
    inputBinding:
      prefix: --prefix
      itemSeparator: ','
    label: Cohort prefixes
    doc: Cohort prefixes to merge. An empty list selects all discovered prefixes except out_prefix. The
      script accepts these values as a comma-separated list.
  out_prefix:
    type: string
    inputBinding:
      prefix: --out_prefix
    default: combined
    label: Combined cohort prefix
    doc: Prefix used in the merged parquet filenames. Use the same prefix when passing these files to
      the array conversion tool or workflow.
outputs:
  parquets:
    type: File[]
    outputBinding:
      glob: combined-parquets/*.parquet
    label: Combined methylation SNP parquets
    doc: Merged SNP beta and detection p-value parquet pairs per supported array type, using out_prefix
      in the filenames. Feed these files to array conversion with that prefix.
label: 'Optional preparation: combine cohort parquet pairs'
doc: Optional standalone wrapper for scripts/combine-methyl-snp-parquets.R. Merges cohort SNP parquet
  pairs per array type. The main workflow can instead process prefixes separately and does not invoke
  this tool.
