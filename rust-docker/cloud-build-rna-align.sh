#!/usr/bin/env bash
# Build the RNA alignment image (rna-align.Dockerfile: STAR + markdups-rs) on Google Cloud Build from the files
# committed at HEAD and push it.
#
#   rust-docker/cloud-build-rna-align.sh <region>-docker.pkg.dev/<project>/<repository>/hmftools-rust-rna-align[:tag]
#
# The tag defaults to <STAR version>-<short commit id>, e.g. 2.7.3a-0123456789. STAR=<biocontainers tag> picks another
# STAR build. Uses the active gcloud project.
set -euo pipefail

if [ $# -ne 1 ]; then
    echo "usage: $0 <registry path>[:tag]" >&2
    exit 2
fi

root=$(cd "$(dirname "$0")/.." && pwd)
star=${STAR:-2.7.3a--0}
image=$1
case "${image##*/}" in
    *:*) ;;
    *) image="$image:${star%%--*}-$(git -C "$root" rev-parse --short=10 HEAD)" ;;
esac
if [ -n "$(git -C "$root" status --porcelain -- hmf-common-rs markdups-rs rust-docker)" ]; then
    echo "note: uncommitted changes are not part of the build; it uses HEAD" >&2
fi

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git -C "$root" archive HEAD \
    hmf-common-rs/Cargo.toml hmf-common-rs/Cargo.lock hmf-common-rs/build.rs hmf-common-rs/src hmf-common-rs/resources \
    markdups-rs/Cargo.toml markdups-rs/Cargo.lock markdups-rs/src \
    rust-docker/rna-align.Dockerfile rust-docker/rna-align.Dockerfile.dockerignore | tar -x -C "$tmp"

echo "building $image (STAR $star)"
gcloud builds submit "$tmp" --config "$root/rust-docker/cloudbuild.yaml" \
    --substitutions "_IMAGE=$image,_DOCKERFILE=rust-docker/rna-align.Dockerfile,_BUILD_ARGS=--build-arg=STAR=$star"
