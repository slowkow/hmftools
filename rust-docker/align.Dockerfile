# The DNA alignment image of the fork's bamsort-rs route (oncoanalyser `--bwamem3_sorter bamsort-rs`, profile
# rust_bamsort): bwa-mem3 as bioconda builds it (clang, -O3, full LTO, its bundled mimalloc; the biocontainer
# image), and bamsort-rs, which takes bwa-mem3's `--bam=0` stream and writes the sorted BAM with its index, in
# place of `sambamba view | sambamba sort`. Commands: bwa-mem3, bamsort-rs.
# Build from the repository root (rust-docker/cloud-build-align.sh does this on Cloud Build):
#   docker build --platform linux/amd64 -f rust-docker/align.Dockerfile -t hmftools-rust-align:dev .
# The bwa-mem3 build is chosen with --build-arg BWA_MEM3=<biocontainers tag>.
ARG BWA_MEM3=0.18.0--h8d53bd0_0

# bamsort-rs is linked statically (glibc included), so it needs nothing from the biocontainer's minimal base;
# toolchain pinned as in the main image (Dockerfile)
FROM rust:1.97-bookworm AS build
WORKDIR /src
COPY bamsort-rs bamsort-rs
RUN rustc --version \
    && cd bamsort-rs \
    && cargo test --release --locked \
    && RUSTFLAGS="-C target-feature=+crt-static" cargo build --release --locked --target x86_64-unknown-linux-gnu \
    && install -m 755 target/x86_64-unknown-linux-gnu/release/bamsort-rs /usr/local/bin/ \
    && (ldd /usr/local/bin/bamsort-rs 2>&1 || true) | grep -q 'statically linked\|not a dynamic executable'

FROM quay.io/biocontainers/bwa-mem3:${BWA_MEM3}
COPY --from=build /usr/local/bin/bamsort-rs /usr/local/bin/
RUN bwa-mem3 version && bamsort-rs --version
