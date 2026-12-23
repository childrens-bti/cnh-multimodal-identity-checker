# CWL wrapper for an existing repository script or orchestrator command.
# Keep label/doc metadata with each port so CWL runners can display its purpose.
cwlVersion: v1.2
class: CommandLineTool
requirements:
  InlineJavascriptRequirement: {}
  # Use the same project image documented in the repository README.
  DockerRequirement:
    dockerPull: pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0
  # File contents keep shell substitutions literal during CWL staging.
  InitialWorkDirRequirement:
    listing:
    - class: File
      basename: make_probe_chemistry.R
      contents:
        $include: ../scripts/lib/make_probe_chemistry.R
baseCommand: Rscript
arguments:
- position: -1
  valueFrom: make_probe_chemistry.R
- --out
- array_rs_probe_chemistry.tsv
- prefix: --sites
  valueFrom: >-
    $(inputs.sites ? inputs.sites.path : "/opt/cnh-multimodal-identity-checker/panel/array_rs_sites.bed")
inputs:
  sites:
    type: File?
    label: Array SNP panel BED
    doc: GRCh38 BED containing the array rs identity SNP sites. Keep the .bed suffix so bcftools interprets
      coordinates correctly. The chemistry table must agree with these coordinates. When omitted, uses
      /opt/cnh-multimodal-identity-checker/panel/array_rs_sites.bed inside Docker. Extra sites not measured
      by the arrays do not contribute to matching.
  reference:
    type: File
    inputBinding:
      prefix: --ref
    secondaryFiles:
    - pattern: .fai
      required: true
    label: Reference Fasta
    doc: Indexed GRCh38 reference FASTA used to place the probe sequences. Requires an adjacent <reference>.fai
      and coordinates consistent with the panel BED.
  min_score:
    type: double
    inputBinding:
      prefix: --min_score
    default: 0.9
    label: Minimum probe alignment score
    doc: Minimum fraction of matching probe bases required to place a probe against the reference when
      regenerating the chemistry table.
outputs:
  probe_chemistry:
    type: File
    outputBinding:
      glob: array_rs_probe_chemistry.tsv
    label: Regenerated probe chemistry table
    doc: array_rs_probe_chemistry.tsv describing probe strand, high-beta allele, confounding, and provenance
      for supported arrays. Reuse as a reference input; regenerate when the platform, manifest, build,
      or beta definition changes.
label: 'Optional preparation: regenerate probe chemistry for the panel'
doc: Optional standalone wrapper for scripts/lib/make_probe_chemistry.R. Regenerates the reference chemistry
  table by placing supported array probes against GRCh38. The main workflow normally reuses the committed
  table and does not invoke this tool.
