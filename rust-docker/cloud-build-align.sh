#!/usr/bin/env bash
# Build the DNA alignment image (align.Dockerfile: bwa-mem3 + bamsort-rs) on Google Cloud Build from the files
# committed at HEAD and push it.
#
#   rust-docker/cloud-build-align.sh <region>-docker.pkg.dev/<project>/<repository>/hmftools-rust-align[:tag]
#
# The tag defaults to <bwa-mem3 version>-<short commit id>, e.g. 0.18.0-0123456789. BWA_MEM3=<biocontainers tag>
# picks another bwa-mem3 build. Uses the active gcloud project.
set -euo pipefail

if [ $# -ne 1 ]; then
    echo "usage: $0 <registry path>[:tag]" >&2
    exit 2
fi

root=$(cd "$(dirname "$0")/.." && pwd)
bwa=${BWA_MEM3:-0.18.0--h8d53bd0_0}
image=$1
case "${image##*/}" in
    *:*) ;;
    *) image="$image:${bwa%%--*}-$(git -C "$root" rev-parse --short=10 HEAD)" ;;
esac
if [ -n "$(git -C "$root" status --porcelain -- bamsort-rs rust-docker)" ]; then
    echo "note: uncommitted changes are not part of the build; it uses HEAD" >&2
fi

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
git -C "$root" archive HEAD bamsort-rs/Cargo.toml bamsort-rs/Cargo.lock bamsort-rs/src \
    rust-docker/align.Dockerfile rust-docker/align.Dockerfile.dockerignore | tar -x -C "$tmp"

echo "building $image (bwa-mem3 $bwa)"
gcloud builds submit "$tmp" --config "$root/rust-docker/cloudbuild.yaml" \
    --substitutions "_IMAGE=$image,_DOCKERFILE=rust-docker/align.Dockerfile,_BUILD_ARGS=--build-arg=BWA_MEM3=$bwa"
