# bamsort-rs

The coordinate sort of oncoanalyser's DNA alignment step, in Rust: what `bwa-mem3 mem ... | sambamba view
--sam-input -f bam -l 0 | sambamba sort` does, as `bwa-mem3 mem --bam=0 ... | bamsort-rs --out lane.bam`, writing the
sorted BAM and its index (`lane.bam.bai`).

In oncoanalyser: the fork's `rust_bamsort` profile (part of `rust_ports`), in the alignment image
`rust-docker/align.Dockerfile` (bwa-mem3 0.18.0 and a static bamsort-rs).

## Use

```
bwa-mem3 mem --bam=0 -Y -K 100000000 -R '@RG\t...' -t 64 ref.fa R1.fq.gz R2.fq.gz | bamsort-rs --threads 64 --out lane.bam
bamsort-rs --out sorted.bam input.bam            # any BAM, any order
bamsort-rs compare A.bam B.bam                   # the same records in the same coordinate order? (counts only)
```

Options: `--threads N` (default: the CPUs the process may use), `--level N` (deflate level of the output, default 6,
as sambamba sort writes), `--run-mb N` (records sorted per run, default 1024), `--memory-mb N` (compressed runs held
in memory before further runs go to `--tmp-dir`, default 65536), `--tmp-dir DIR` (default: the output's folder),
`--no-index`, `--keep-integer-types` (below).

## What it writes

- **Order:** the reference as an unsigned number (records without one last), the position, the reverse strand after
  the forward one; records equal in all three keep their input order. This is samtools sort's order, and sambamba
  sort's when the input fits in one of its memory chunks. With several chunks (a whole lane under the pipeline's
  `--memory-limit=48GB`), sambamba interleaves equal records from different chunks in an order that depends on its
  memory limit; bamsort-rs's order does not depend on its settings (REPORT.md).
- **Records:** copied, except that each integer tag is stored in the narrowest type that holds its value, as htslib's
  SAM parser stores a SAM `i` value (and so `sambamba view --sam-input`: its records are byte-identical to htslib's).
  bwa-mem3's BAM writer stores every integer tag as int32, so this gives the records the SAM-text route gives.
  `--keep-integer-types` copies them as stored.
- **Header:** the input's, with `@HD SO:coordinate` (GO and SS removed; `@HD VN:1.6 SO:coordinate` added when there is
  none) and a `@PG` line for itself after the last one. sambamba sort adds no @PG line and rewrites the @PG fields'
  order; sambamba view adds its own @PG line.
- **Index:** `<out>.bai`, built while writing from the blocks' addresses (the builder of `markdups-rs`, as htsjdk's
  writer does); samtools reads it (idxstats and region counts as with sambamba's index).

## How it works

The records are read (BGZF, any level; bwa-mem3 `--bam=0` writes level 0) into runs of `--run-mb`. Each full run is
sorted and compressed at deflate level 1 into memory by one of a few worker threads while the input goes on, so the
aligner never waits for the sort; the last run stays as read. At the end the runs are merged (each inflated on its
own thread) and written at `--level` with the index. Memory: the compressed runs (about a third of the records'
size) plus a few runs being sorted.

## Tests

`cargo test --release`: header, order, record and index units. The comparisons (REPORT.md) against sambamba 1.0.1 on
a public HG008 slice and a whole public HG008 lane.

`bgzf.rs` and `bai.rs` are markdups-rs's (BGZF with libdeflate; the index builder).
