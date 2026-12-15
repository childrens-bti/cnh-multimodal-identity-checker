# Can RNA-Seq be identity-checked against the methylation array?

**No.** Not with this panel, and not with a change of settings. This directory
is the evidence, kept so the experiment does not get run a third time.

The pipeline compares genotypes at the 65 Illumina `rs` probes. A sequencing
sample is only usable if it carries a confident genotype at `--min_sites` (30)
of them. WGS manages 38–57. RNA-Seq manages **0–5**.

## The result

Five PBTA samples, called 2026-12-11 with the same command `01` uses for WGS
(`bcftools mpileup -I -R panel/array_rs_sites.bed | bcftools call -c`), then
counted through the screens `03` applies. Full table in
[`results/rna5-panel-site-counts.tsv`](results/rna5-panel-site-counts.tsv):

| Sample | Library | Input reads | Uniquely mapped | Records | Depth >= 6 | Autosomal | Het | Usable (needs 30) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| BS_FEYMKEK8 | total RNA stranded | 109.6M | 83.5% | 37 | 5 | 5 | 1 | no |
| BS_GMDQK06Q | total RNA stranded | 139.6M | 80.5% | 34 | 2 | 2 | 0 | no |
| BS_31TF0P1N | total RNA stranded | 84.0M | 70.6% | 31 | 1 | 1 | 1 | no |
| BS_2CW8AGZ2 | poly-A stranded | 142.9M | 92.9% | 32 | 1 | 1 | 1 | no |
| BS_EAHR4JSD | poly-A stranded | 49.5M | 89.7% | 23 | 0 | 0 | 0 | no |

The gap between *records* and *depth >= 6* is the whole story. `mpileup`
emits a line at 23–37 of the 65 sites, which looks encouraging until the depth
screen is applied: nearly all of those lines rest on one or two stray reads.
At most five sites in any sample carry enough reads to call a genotype on, and
across the five samples only three heterozygous sites were seen at all —
`het_agree`, the score the matching runs on, would have almost nothing to work
with even if the site floor were dropped.

**This is not a depth problem.** These are deep libraries, 49–143M reads at
71–93% unique alignment, and the best of them reaches five sites. It is a
coverage problem: Illumina chose those 65 probes as common SNPs in CpG
contexts across the genome, with no regard for exons, so a probe is covered
only where it happens to fall in a transcript that this tumour expresses.
Lowering `--min_depth` trades the screen for genotypes called off one read,
which is worse than no answer. The same argument, measured against five exome
capture kits, is in the main README under *Why only WGS works*; RNA-Seq is
that case plus the requirement that the site also be expressed.

Library type is visible but not the deciding factor: the three total-RNA
samples reach 1–5 sites and the two poly-A samples 0–1, both far below 30.

## What would change the answer

Only a different panel. Identity checking from RNA-Seq is a solved problem
with exonic sites — NGSCheckMate's own panel, or a set chosen for expression
across tissues. None of that helps here, because the array side of this
comparison can only ever offer these 65 probes. An RNA-vs-WGS or RNA-vs-RNA
check is a separate tool, not a setting on this one.

## Files

| Path | What |
| --- | --- |
| `call-rna-crams.sh` | Calls a directory of RNA CRAMs at the panel sites and writes the site-count summary. Takes `--cram-dir` / `--vcf-dir` |
| `manifests/rna-test5-seq-manifest.tsv` | The five samples, with CAVATICA file ids and mount paths |
| `results/rna5-panel-site-counts.tsv` | The table above, as written by the script |

## Reproducing it

The CRAMs stayed on the CAVATICA mount and were never copied — the script
takes symlinks. Note that the mount is not visible from inside the container,
so the symlinks must resolve to a path the container can see.

```bash
mkdir -p data/cram-rna5
while IFS=$'\t' read -r ba _ _ _ _ _ _ _ cram crai; do
  [[ $ba == Bioassay_ID ]] && continue
  ln -sf "$cram" "data/cram-rna5/${ba}.cram"
  ln -sf "$crai" "data/cram-rna5/${ba}.cram.crai"
done < rna-scope/manifests/rna-test5-seq-manifest.tsv

docker exec <CONTAINER_NAME> bash rna-scope/call-rna-crams.sh \
  --cram-dir data/cram-rna5 --vcf-dir data/vcfs-rna5
```

The VCFs are germline genotypes and are not committed; they land in
`data/vcfs-rna5/`, which is gitignored. Only the per-sample counts are kept
here.
