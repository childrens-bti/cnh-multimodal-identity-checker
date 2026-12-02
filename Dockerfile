# Image for multimodal sample identity checking: methylation array identity SNPs
# (IDATs -> minfi -> parquet -> genotypes/VCF) against genomic data (BAM/CRAM/VCF).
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
      org.opencontainers.image.description="somalier, NGSCheckMate, bcftools/samtools and the methylation array identity-SNP R stack"

ENV DEBIAN_FRONTEND=noninteractive
WORKDIR /rocker-build/

# Every third-party artifact below is pinned: release tarballs and the somalier
# binary by sha256, git sources by commit SHA, Bioconductor by release version.
ARG HTSLIB_VERSION=1.25
ARG HTSLIB_SHA256=158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730
ARG SAMTOOLS_VERSION=1.25
ARG SAMTOOLS_SHA256=8bbd2b3cb447953149a74ab0b00e3ec4e88a789a27b8373a31fa6b5b2dee02b1
ARG BCFTOOLS_VERSION=1.25
ARG BCFTOOLS_SHA256=f96e583d2315998645bb56756f1c8f230c489512db2655b0f623198ebc8a2d99
ARG SOMALIER_VERSION=v0.3.7
ARG SOMALIER_SHA256=c4495dbd6f549d3923bed4eda578967cd19043241d115c64bfbda13275dd4345
# NGSCheckMate v1.0.1
ARG NGSCHECKMATE_SHA=ef7a38c51dadbd4ef5b6b6db60775f239926f0a8
ARG EWASTOOLS_SHA=aa8b179ec39514aa65e2504a9f9ea8b6b6e54dbb

### System packages
###################

# python2 (2.7.18-3 is the version in the jammy archive the base image is built
# on) because NGSCheckMate v1.0.1 is Python 2 only: ncm.py and ncm_fastq.py use
# print statements and mix tabs with spaces, so they do not parse under
# python3. The rest are build dependencies for htslib/samtools/bcftools that
# the base image does not already carry.
RUN apt-get update -qq && apt-get install -y --no-install-recommends \
    autoconf \
    automake \
    libcurl4-openssl-dev \
    libdeflate-dev \
    python2=2.7.18-3 \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/*

### HTSlib, SAMtools and BCFtools
#################################

# Installed under /opt/htslib rather than /usr/local so the base image's
# htslib 1.9 (and the bgzip/tabix built from it) is left alone. PATH puts these
# first, so `bcftools`, `samtools`, `bgzip` and `tabix` all resolve to 1.25.
# samtools comes along because NGSCheckMate shells out to it for the pileups
# behind its BAM mode. --enable-libcurl gets htslib https/S3 access, for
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

### somalier
############

# Single statically linked binary from the GitHub release. At runtime it needs
# a sites VCF and the matching reference FASTA, which are deliberately not
# baked in: mount them and pass --sites/--fasta, or set SOMALIER_SITES and
# SOMALIER_FASTA in the workflow. Sites VCFs are published alongside the
# somalier releases (sites.hg38.vcf.gz, sites.hg19.vcf.gz).
RUN curl -fsSL -o /usr/local/bin/somalier \
      "https://github.com/brentp/somalier/releases/download/${SOMALIER_VERSION}/somalier" && \
    echo "${SOMALIER_SHA256}  /usr/local/bin/somalier" | sha256sum -c - && \
    chmod 0755 /usr/local/bin/somalier

### NGSCheckMate
################

# Cloned and checked out at a pinned commit rather than unpacked from a
# generated tarball, so the pin is on content. The SNP panels ship with the
# repo at $NCM_SNP_DIR (GRCh37 with and without chr prefixes, GRCh38).
#
# The two makefiles are driven directly instead of through install_ncmfastq.sh
# so that DFLAGS can carry -fcommon. ngscheckmate.h and functions.h define
# their globals (nthread, pth, index_array, ...) without `extern`, which only
# links under the -fcommon default that GCC dropped in GCC 10; without it the
# link fails with "multiple definition of `nthread'". patternconvert.h.gch is
# a precompiled header committed to the repo, removed here so GCC rebuilds it
# rather than reading one built by another compiler.
RUN git clone --no-checkout https://github.com/parklab/NGSCheckMate.git /opt/NGSCheckMate && \
    cd /opt/NGSCheckMate && \
    git checkout -q "${NGSCHECKMATE_SHA}" && \
    rm -f ngscheckmate_fastq-source/patternconvert.h.gch && \
    make -C ngscheckmate_fastq-source DFLAGS=-fcommon && \
    cp ngscheckmate_fastq-source/ngscheckmate_fastq . && \
    make -C patterngenerator DFLAGS=-fcommon && \
    chown -R rstudio:rstudio /opt/NGSCheckMate

ENV NCM_HOME=/opt/NGSCheckMate \
    NCM_SNP_DIR=/opt/NGSCheckMate/SNP

# ncm.py reads SAMTOOLS, BCFTOOLS and REF out of $NCM_HOME/ncm.conf. REF is
# per-run while $NCM_HOME is shared, so the `ncm` wrapper writes a throwaway
# ncm.conf from $NCM_REF and points NCM_HOME at it for that call only. The
# checked-in ncm.conf keeps the tool paths with REF blank, for anyone calling
# ncm.py directly.
RUN printf 'SAMTOOLS=/opt/htslib/bin/samtools\nBCFTOOLS=/opt/htslib/bin/bcftools\nREF=\n' \
      > /opt/NGSCheckMate/ncm.conf && \
    chown rstudio:rstudio /opt/NGSCheckMate/ncm.conf && \
    printf '%s\n' \
      '#!/bin/bash' \
      '# NGSCheckMate BAM/VCF mode. Set NCM_REF to the reference FASTA for BAM input.' \
      'set -euo pipefail' \
      'conf_dir="$(mktemp -d)"' \
      'trap '"'"'rm -rf "$conf_dir"'"'"' EXIT' \
      'printf "SAMTOOLS=%s\nBCFTOOLS=%s\nREF=%s\n" \' \
      '  "${NCM_SAMTOOLS:-/opt/htslib/bin/samtools}" \' \
      '  "${NCM_BCFTOOLS:-/opt/htslib/bin/bcftools}" \' \
      '  "${NCM_REF:-}" > "$conf_dir/ncm.conf"' \
      'export NCM_HOME="$conf_dir"' \
      '# Not exec, so the trap still runs and the temp conf is cleaned up.' \
      'python2 /opt/NGSCheckMate/ncm.py "$@"' \
      > /usr/local/bin/ncm && \
    printf '%s\n' \
      '#!/bin/bash' \
      '# NGSCheckMate FASTQ mode; finds ngscheckmate_fastq through NCM_HOME.' \
      'set -euo pipefail' \
      'export NCM_HOME=/opt/NGSCheckMate' \
      'exec python2 /opt/NGSCheckMate/ncm_fastq.py "$@"' \
      > /usr/local/bin/ncm_fastq && \
    printf '%s\n' \
      '#!/bin/bash' \
      '# NGSCheckMate VAF mode (vaf_ncm.py), for VCF-derived allele fractions.' \
      'set -euo pipefail' \
      'export NCM_HOME=/opt/NGSCheckMate' \
      'exec python2 /opt/NGSCheckMate/vaf_ncm.py "$@"' \
      > /usr/local/bin/ncm_vaf && \
    chmod 0755 /usr/local/bin/ncm /usr/local/bin/ncm_fastq /usr/local/bin/ncm_vaf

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
    samtools --version | head -2 && \
    test -x /usr/local/bin/somalier && \
    test -x /opt/NGSCheckMate/ngscheckmate_fastq && \
    test -f "${NCM_SNP_DIR}/SNP_GRCh38_hg38_wChr.bed" && \
    python2 -c "import py_compile; py_compile.compile('/opt/NGSCheckMate/ncm.py', cfile='/tmp/ncm.pyc', doraise=True)" && \
    rm -f /tmp/ncm.pyc

EXPOSE 8787

ENV DEBIAN_FRONTEND=

WORKDIR /home/rstudio/

ADD Dockerfile .
