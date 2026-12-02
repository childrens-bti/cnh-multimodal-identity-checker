#!/usr/bin/env bash
# Run a command inside the project image with the repo bind-mounted.
#
# The image runs as root by default; we pass the calling uid/gid so files
# written into outputs/ are owned by you and not by root.
#
#   scripts/docker-run.sh Rscript scripts/01-extract-snp-betas.R
set -euo pipefail
IMAGE="${IDENTITY_IMAGE:-pgc-images.sbgenomics.com/childrens-bti/cnh-multimodal-identity-checker:latest}"
REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

docker run --rm \
  -u "$(id -u):$(id -g)" \
  -v "${REPO}:/work" \
  -w /work \
  -e HOME=/tmp \
  --entrypoint "" \
  "$IMAGE" "$@"
