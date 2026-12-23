# CWL wrapper for an existing repository script or orchestrator command.
# Keep label/doc metadata with each port so CWL runners can display its purpose.
cwlVersion: v1.2
class: CommandLineTool
requirements:
  InlineJavascriptRequirement: {}
  # Use the same project image documented in the repository README.
  DockerRequirement:
    dockerPull: pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0
  ResourceRequirement:
    coresMin: 1
    ramMin: 2048
    # MiB: staged CRAM/reference/index sizes plus 1 GiB for small outputs.
    tmpdirMin: 1024
    outdirMin: ${ var bytes = (inputs.cram.size || 0) + (inputs.reference.size || 0);
      [inputs.cram, inputs.reference].forEach(function(f) {
        (f.secondaryFiles || []).forEach(function(s) { bytes += s.size || 0; });
      }); return Math.ceil(bytes / 1048576) + 1024; }
  # File contents keep shell substitutions literal during CWL staging.
  InitialWorkDirRequirement:
    listing:
    - class: File
      basename: 01-call-seq-vcf.sh
      contents:
        $include: ../scripts/01-call-seq-vcf.sh
baseCommand: bash
arguments:
- position: -1
  valueFrom: 01-call-seq-vcf.sh
- --out
- $(inputs.cram.nameroot + ".bcf.called.vcf")
- prefix: --bed
  valueFrom: >-
    $(inputs.sites ? inputs.sites.path : "/opt/cnh-multimodal-identity-checker/panel/array_rs_sites.bed")
inputs:
  validated:
    type: boolean
    default: true
    doc: Workflow dependency on successful preflight validation; no command-line argument.
  cram:
    type: File
    inputBinding:
      prefix: --cram
    secondaryFiles:
    - pattern: .crai
      required: true
    label: Sequencing CRAM
    doc: One indexed sequencing CRAM. An adjacent <name>.cram.crai is required for indexed access to the
      panel sites. The CRAM basename determines the output VCF filename.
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
    doc: Reference FASTA matching the sequencing alignments and panel coordinates. Requires an adjacent
      <reference>.fai. The workflow also uses that index to order placed sites and currently requires
      the FASTA even when all sequencing VCFs are supplied.
outputs:
  vcf:
    type: File
    outputBinding:
      glob: $(inputs.cram.nameroot + ".bcf.called.vcf")
    label: Sequencing genotype VCF
    doc: Sequencing genotypes called by bcftools mpileup -I and call -c at the array panel sites. Filename
      is <CRAM-basename>.bcf.called.vcf; FORMAT/AD supports downstream depth filtering.
label: Call sequencing genotypes at the array panel (one CRAM)
doc: Wraps scripts/01-call-seq-vcf.sh without changing its caller settings. Uses indexed access to call
  the array rs SNP panel from one CRAM; the workflow scatters this tool over CRAMs.
