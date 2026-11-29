# bamsort-rs: report

## Why

oncoanalyser's DNA alignment task runs `bwa-mem3 mem ... | sambamba view --sam-input -f bam -l 0 -t 64 /dev/stdin |
sambamba sort --memory-limit=48GB -t 64`. Measured on Google Batch (n2-standard-64, on-demand) on one public HG008
lane (HG008-N-D H5M33DSXC_L001: 2 x 6.9 GB FASTQ.gz, 182.5 M records, 90.4 GB of SAM text), bwa-mem3 0.15.0 in its
own mode with the pipeline's options, index and FASTQs on the local disk:

| run | consumer of bwa-mem3's output | wall | bwa-mem3 | after bwa-mem3 |
|---|---|---|---|---|
| 1 | `wc -c` | 523 s | 523 s | |
| 1 | `sambamba view` (SAM to BAM level 0) | 475 s | 475 s | |
| 1 | `sambamba view \| sambamba sort` (the pipeline) | 652 s | 543 s | 110 s |
| 2 | none (`> /dev/null`) | 380 s | 380 s | |
| 2 | view \| sort `--memory-limit=150GB` | 835 s | 618 s | 218 s |
| 3 | none, SAM text | 329 s | 329 s | |
| 3 | none, `--bam=0` | 327 s | 327 s | |
| 3 | `--bam=0 \| sambamba sort` | 518 s | 387 s | 132 s |
| 4 | none, SAM text | 324 s | 324 s | |
| 4 | the pipeline | 680 s | 552 s | 128 s |
| 4 | **`--bam=0 \| bamsort-rs --threads 64`** | **392 s** | **328 s** | **64 s** |

Each run was one VM; machines of the same type differ by up to 15% (runs 2 and 3), so compare within a run.
sambamba view parses SAM on one core and holds bwa-mem3 back; sambamba sort's chunk writes hold it back further, and
its merge of the chunks takes about two minutes after bwa-mem3 ends. A larger sambamba buffer is slower (one 62 GB
chunk written on its main thread). With bamsort-rs bwa-mem3 runs as fast as with no consumer, and the tail halves:
the lane takes 42% less time (run 4). bamsort-rs used 1,390 CPU seconds and 18.5 GB (16 GB of compressed runs in
memory, 69 runs), sambamba 3,549 CPU seconds and 42 GB.

## Checks

- **Whole lane (run 4):** `bamsort-rs compare` of the pipeline's lane BAM and bamsort-rs's (from `--bam=0`, before the
  integer narrowing was added): the same 182,504,575 records in the same 155,279,121 coordinate groups, none with
  different content; 3,187,480 groups (11.4 M records) hold the same records in another order, which is sambamba's
  chunk interleaving (next point); every record of bwa-mem3's BAM stores its integer tags as int32, every record of
  the SAM route the narrowest type.
- **sambamba's order** (public HG008 HLA slice, one read group, 340,615 records in read-name order, sambamba 1.0.1 in
  the pipeline's image): with `--memory-limit=2GB` (one chunk) its output is exactly a stable sort by (reference
  unsigned, position, strand); with `--memory-limit=20MB` (several chunks) 12,272 of 100,164 adjacent equal pairs are
  out of input order. bamsort-rs equals the one-chunk output byte for byte in the records (uncompressed), with one
  run, 25 runs, 127 runs, runs spilled to disk, and from a compressed input.
- **Integer tags:** sambamba view's records are byte-identical to htslib's (`samtools view -b` of the same SAM). With
  every integer tag widened to int32 (as bwa-mem3 `--bam` writes them), bamsort-rs's narrowing gives records
  byte-identical to sambamba's again; `--keep-integer-types` keeps them wide.
- **Index:** `samtools idxstats` and region counts through bamsort-rs's index equal those through sambamba's.

## Open points

- Records that are equal in reference, position and strand come out in input order, where sambamba (with several
  chunks) gives an order set by its memory limit. Steps that depend on the order of such records (REDUX's choice
  among tied reads: redux-rs R41) can therefore differ from a sambamba run; a whole-genome pipeline run would show by
  how much.
- Not yet wired into the pipeline: the alignment task needs an image with bwa-mem3 and bamsort-rs, and the module's
  command `bwa-mem3 mem --bam=0 ... | bamsort-rs`.
