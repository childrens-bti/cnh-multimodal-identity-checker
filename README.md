# CNH Multimodal Identity Checker

Checks that WGS/WXS samples and methylation array samples came from the same
donor. Identity SNP genotypes called from Illumina methylation arrays (IDATs,
via the `methyl-snp-genotypes` work in
[OpenPedCan-Project-CNH](https://github.com/childrens-bti/OpenPedCan-Project-CNH))
are compared against genotypes from sequencing data, so mislabeled or swapped
samples are caught before they reach downstream analyses.

The docker image carries both sides of that comparison: `bcftools`/`samtools`
for calling identity-SNP genotypes off the sequencing data, and R with `minfi`,
the 450k/EPIC/EPICv2 manifests, `arrow` and `tidyverse` for the methylation
side. The genotype comparison itself is done in R (`SNPRelate`, `omicsPrint`,
`ewastools`); dedicated concordance tools -- `somalier`, `NGSCheckMate` and
`bcftools gtcheck` -- are out of scope.

## To reproduce the code in this repository:

1. Clone the repository
```
git clone git@github.com:childrens-bti/cnh-multimodal-identity-checker.git
```

2. Pull the docker container:
```
docker pull pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest
```
NOTE: if running on a Mac with Apple Silicon chip (M1-M4), please add `--platform linux/amd64`.

3. Start the docker container, from the `cnh-multimodal-identity-checker` folder, run:
```
docker run --platform linux/amd64 --name <CONTAINER_NAME> -d -e PASSWORD=ANYTHING -p 8787:8787 -v $PWD:/home/rstudio/cnh-multimodal-identity-checker pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest
```
NOTE: if running on an EC2 instance and using port 80 for RStudio Server, use `-p 80:8787`.

4. To execute shell within the docker image, from the `cnh-multimodal-identity-checker` folder, run:
```
docker exec -ti <CONTAINER_NAME> bash
```

RStudio Server will be available at `localhost:8787`, or at your EC2 IP if running on an EC2 instance.

## Command line tools in the image

| Tool | Version | Notes |
| --- | --- | --- |
| `bcftools`, `samtools`, `bgzip`, `tabix` | 1.25 | installed under `/opt/htslib`, first on `PATH`; built with libcurl, so CRAMs and references can be read straight off a bucket |

### Below is the level one directory structure listing the analyses and data files used in this repository

```
.
├── data                     # Input data to run on
├── Dockerfile
├── envs                     # Conda environments with tools for local testing
├── main_workflow.cwl        # Main workflow wrapper
├── manifests                # Intermediate manifest files
├── outputs                  # Workflow output files
├── params                   # Workflow input parameter yaml files
├── scripts                  # R/python scripts for the identity check tools
├── tools                    # CWL CommandLineTool definitions
├── workflows                # CWL workflows/subworkflows
├── LICENSE
└── README.md
```

## Code Authors

Jessica Daggett ([@jessied2139](https://github.com/jessied2139))
