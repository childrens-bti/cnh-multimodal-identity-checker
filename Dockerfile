# Image for multimodal sample identity checking: methylation array identity SNPs
# (IDATs -> minfi -> parquet -> genotypes/VCF) against genomic data (BAM/CRAM/VCF).
#
# The comparison itself is done in R (SNPRelate IBS, omicsPrint), so the
# image carries no dedicated concordance tool: somalier, NGSCheckMate and
# `bcftools gtcheck` are all out of scope. bcftools/samtools stay because the
# sequencing side starts from alignments and the identity-SNP genotypes have
# to be called off them.
#
# Layered on openpedcanverse-base, which already carries the pieces the
# OpenPedCan-Project-CNH `methyl-snp-genotypes` branch needs to run
# analyses/methylation-preprocessing end to end: R 4.4.0 + RStudio Server,
# tidyverse, arrow, qs2, optparse, R.utils, minfi, illuminaio, BiocParallel and
# the 450k/EPIC/EPICv2 manifest and annotation packages. Pinning the dated base
# tag keeps this image's methylation stack identical to the one those scripts
# were developed against.
#
# Pinned by digest as well as by tag, so a republished tag cannot silently
# change the build. To move to a newer base, re-resolve the digest with:
#   docker buildx imagetools inspect \
#     pgc-images.sbgenomics.com/rokita-lab/openpedcanverse-base:<new-tag>
FROM pgc-images.sbgenomics.com/rokita-lab/openpedcanverse-base:2025-12-01@sha256:89205ed9798421339c02441b02c0909080e7c4b2d923033cc312a4dc809d5847

LABEL maintainer="jdaggett@childrensnational.org" \
      org.opencontainers.image.title="cnh-multimodal-identity-checker" \
      org.opencontainers.image.description="bcftools/samtools and the methylation array identity-SNP R stack"

ENV DEBIAN_FRONTEND=noninteractive
WORKDIR /rocker-build/

# Every third-party artifact below is pinned: release tarballs by sha256, git
# sources by commit SHA, Bioconductor by release version.
ARG HTSLIB_VERSION=1.25
ARG HTSLIB_SHA256=158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730
ARG SAMTOOLS_VERSION=1.25
ARG SAMTOOLS_SHA256=8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1
ARG BCFTOOLS_VERSION=1.25
ARG BCFTOOLS_SHA256=f96e583d2315998645bb56756f1c8f230c489512db2655b0f623198ebc8a2d99
ARG EWASTOOLS_SHA=aa8b179ec39514aa65e2504a9f9ea8b6b6e54dbb

### System packages
###################

# Build dependencies for htslib/samtools/bcftools that the base image does not
# already carry.
RUN apt-get update -qq && apt-get install -y --no-install-recommends \
    autoconf \
    automake \
    libcurl4-openssl-dev \
    libdeflate-dev \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

### HTSlib, SAMtools and BCFtools
#################################

# Installed under /opt/htslib rather than /usr/local so the base image's
# htslib 1.9 (and the bgzip/tabix built from it) is left alone. PATH puts these
# first, so `bcftools`, `samtools`, `bgzip` and `tabix` all resolve to 1.25.
# samtools comes along for indexing and CRAM/BAM subsetting ahead of
# `bcftools mpileup`. --enable-libcurl gets htslib https/S3 access, for
# reading CRAMs and references straight off a bucket.
RUN cd /tmp && \
    curl -fsSL -O "https://github.com/samtools/htslib/releases/download/${HTSLIB_VERSION}/htslib-${HTSLIB_VERSION}.tar.bz2" && \
    echo "${HTSLIB_SHA256}  htslib-${HTSLIB_VERSION}.tar.bz2" | sha256sum -c - && \
    tar -jxf "htslib-${HTSLIB_VERSION}.tar.bz2" && \
    cd "htslib-${HTSLIB_VERSION}" && \
    ./configure --prefix=/opt/htslib --enable-libcurl && \
    make -j"$(nproc)" && make install && \
    cd /tmp && rm -rf "htslib-${HTSLIB_VERSION}" "htslib-${HTSLIB_VERSION}.tar.bz2" && \
    echo "/opt/htslib/lib" > /etc/ld.so.conf.d/htslib.conf && ldconfig

RUN cd /tmp && \
    curl -fsSL -O "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2" && \
    echo "${SAMTOOLS_SHA256}  samtools-${SAMTOOLS_VERSION}.tar.bz2" | sha256sum -c - && \
    tar -jxf "samtools-${SAMTOOLS_VERSION}.tar.bz2" && \
    cd "samtools-${SAMTOOLS_VERSION}" && \
    ./configure --prefix=/opt/htslib --with-htslib=/opt/htslib && \
    make -j"$(nproc)" && make install && \
    cd /tmp && rm -rf "samtools-${SAMTOOLS_VERSION}" "samtools-${SAMTOOLS_VERSION}.tar.bz2"

RUN cd /tmp && \
    curl -fsSL -O "https://github.com/samtools/bcftools/releases/download/${BCFTOOLS_VERSION}/bcftools-${BCFTOOLS_VERSION}.tar.bz2" && \
    echo "${BCFTOOLS_SHA256}  bcftools-${BCFTOOLS_VERSION}.tar.bz2" | sha256sum -c - && \
    tar -jxf "bcftools-${BCFTOOLS_VERSION}.tar.bz2" && \
    cd "bcftools-${BCFTOOLS_VERSION}" && \
    ./configure --prefix=/opt/htslib --with-htslib=/opt/htslib && \
    make -j"$(nproc)" && make install && \
    cd /tmp && rm -rf "bcftools-${BCFTOOLS_VERSION}" "bcftools-${BCFTOOLS_VERSION}.tar.bz2"

ENV PATH=/opt/htslib/bin:${PATH} \
    BCFTOOLS_PLUGINS=/opt/htslib/libexec/bcftools

### R packages for the identity comparison
##########################################

# The methylation side (tidyverse, arrow, qs2, minfi and the array manifests)
# is inherited from the base image. These are what the comparison itself needs
# on top:
#   VariantAnnotation  - read the genotype VCFs 03-call-snp-genotypes.R emits,
#                        and the genomic VCFs they are matched against
#   gdsfmt / SNPRelate - IBS and relatedness from a genotype matrix
#   omicsPrint         - genotype concordance across omics data types
RUN R -e "options(repos = BiocManager::repositories()); \
  BiocManager::install(c( \
    'VariantAnnotation', \
    'gdsfmt', \
    'SNPRelate', \
    'omicsPrint' \
  ), version = '3.19', ask = FALSE, update = FALSE)"

# ewastools: identity SNP genotype calling and agreement checking straight off
# IDATs (call_genotypes, check_snp_agreement, enumerate_sample_donors), as a
# cross-check on the fixed beta cutoffs 03-call-snp-genotypes.R uses. Not on
# CRAN or Bioconductor, so pinned to a commit.
RUN R -e "remotes::install_github('hhhh5/ewastools', \
  ref = '${EWASTOOLS_SHA}', dependencies = TRUE)"

# Reference panel used when CWL file overrides are omitted.
COPY panel/array_rs_sites.bed panel/array_rs_probe_chemistry.tsv /opt/cnh-multimodal-identity-checker/panel/

### Build-time checks
#####################

# Fail the build rather than the workflow if the base image ever stops carrying
# the methylation stack, or if arrow lands without its Parquet bindings and the
# SNP beta and detection p-value parquet files become unreadable.
RUN R -q -e "pkgs <- c('arrow', 'tidyverse', 'minfi', 'qs2', 'optparse', \
    'VariantAnnotation', 'SNPRelate', 'ewastools', \
    'IlluminaHumanMethylation450kmanifest', \
    'IlluminaHumanMethylationEPICmanifest', \
    'IlluminaHumanMethylationEPICv2manifest'); \
  missing <- setdiff(pkgs, rownames(installed.packages())); \
  if (length(missing)) stop('missing: ', paste(missing, collapse = ', ')); \
  stopifnot(arrow::arrow_with_parquet())"

RUN bcftools --version && \
    samtools --version | head -2

RUN test -s /opt/cnh-multimodal-identity-checker/panel/array_rs_sites.bed && \
    test -s /opt/cnh-multimodal-identity-checker/panel/array_rs_probe_chemistry.tsv

EXPOSE 8787

ENV DEBIAN_FRONTEND=

WORKDIR /home/rstudio/

ADD Dockerfile .
