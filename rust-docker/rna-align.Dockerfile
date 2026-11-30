# The RNA alignment image of the fork's STAR_ALIGN_MARKDUPS (oncoanalyser `--rna_star_markdups_pipe`): STAR as the
# pipeline's STAR_ALIGN image has it (the biocontainer), and markdups-rs, which reads STAR's unsorted BAM from a pipe
# (`STAR --outStd BAM_Unsorted ... | markdups-rs SortAndMarkDuplicates --INPUT /dev/stdin`), so that the uncompressed
# BAM is neither written nor copied. Commands: STAR, markdups-rs.
# Build from the repository root (rust-docker/cloud-build-rna-align.sh does this on Cloud Build):
#   docker build --platform linux/amd64 -f rust-docker/rna-align.Dockerfile -t hmftools-rust-rna-align:dev .
# The STAR build is chosen with --build-arg STAR=<biocontainers tag>.
ARG STAR=2.7.3a--0

# markdups-rs is linked statically (glibc included), so it needs nothing from the biocontainer's minimal base;
# toolchain and libraries as in the main image (Dockerfile)
FROM rust:1.97-bookworm AS build
RUN apt-get update && apt-get install -y --no-install-recommends \
        clang libclang-dev cmake libbz2-dev liblzma-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY hmf-common-rs hmf-common-rs
COPY markdups-rs markdups-rs
RUN rustc --version \
    && cd markdups-rs \
    && cargo test --release --locked \
    && RUSTFLAGS="-C target-feature=+crt-static" cargo build --release --locked --target x86_64-unknown-linux-gnu \
    && install -m 755 target/x86_64-unknown-linux-gnu/release/markdups-rs /usr/local/bin/ \
    && (ldd /usr/local/bin/markdups-rs 2>&1 || true) | grep -q 'statically linked\|not a dynamic executable'

FROM quay.io/biocontainers/star:${STAR}
COPY --from=build /usr/local/bin/markdups-rs /usr/local/bin/
RUN STAR --version && markdups-rs --version
