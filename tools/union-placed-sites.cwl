# CWL wrapper for an existing repository script or orchestrator command.
# Keep label/doc metadata with each port so CWL runners can display its purpose.
cwlVersion: v1.2
class: CommandLineTool
label: Union placed sites in reference contig order
requirements:
  # Use the same project image documented in the repository README.
  DockerRequirement:
    dockerPull: pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:v1.0.0
  InlineJavascriptRequirement: {}
baseCommand:
- bash
- -c
# bash -c receives the FAI as $1 and placed BEDs as the remaining arguments.
# Positional arguments keep file paths separate from the shell command text.
arguments:
- position: -3
  valueFrom: |-
    set -euo pipefail
    fai="$1"
    shift
    sort -u "$@" | awk 'NR==FNR{o[$1]=FNR; next} {print o[$1]"\t"$0}' "$fai" - | sort -k1,1n -k3,3n | cut -f2- > array_rs_sites.bed
- position: -2
  valueFrom: union-placed-sites
inputs:
  beds:
    type: File[]
    inputBinding:
      position: 1
    label: Per-prefix placed-site BEDs
    doc: BED files produced by array conversion for each cohort prefix. Rows are unioned and deduplicated
      before sorting in reference contig and position order.
  reference:
    type: File
    secondaryFiles:
    - pattern: .fai
      required: true
    inputBinding:
      position: 0
      valueFrom: $(self.secondaryFiles.filter(function(f) { return f.basename === self.basename + ".fai";
        })[0].path)
    label: Reference Fasta
    doc: Reference FASTA with an adjacent .fai. This tool reads the FAI to sort contigs in reference order;
      it does not read FASTA sequence.
outputs:
  sites:
    type: File
    outputBinding:
      glob: array_rs_sites.bed
    label: Combined placed-site BED
    doc: array_rs_sites.bed containing the deduplicated union of per-prefix placed sites, sorted by reference
      contig order and position. This is the site universe passed to comparison.
doc: Extracts the existing placed-BED union command from scripts/00-run-identity-check.sh. Combines per-prefix
  sites before comparison; this adds no new analysis algorithm.
