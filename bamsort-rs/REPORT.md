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

### bwa-mem3 0.18.0 (2026-11-29)

bwa-mem3 0.15.1 to 0.18.0 change no default output (their release notes; 0.17.0 also gives `--bam` the SAM text's
header, whose bwa-mem3 `@PG` line had an empty `VN`), and bioconda's builds from 0.15.1 build 1 on are compiled at
`-O3` with full LTO (0.15.0's at `-O2`). The alignment image (`rust-docker/align.Dockerfile`) has bioconda's 0.18.0
and a static bamsort-rs. Both versions on one n2-highcpu-64 (64 GB) with the same lane, index and FASTQs on the
local disk (0.15.0 from the pipeline's mulled image):

| command | 0.15.0 | 0.18.0 |
|---|---|---|
| `bwa-mem3 --bam=0 > /dev/null` (twice each) | 382 s, 384 s (23,800 CPU s) | 286 s, 283 s (17,280 CPU s) |
| `bwa-mem3 --bam=0 \| bamsort-rs --threads 64 --memory-mb 30720` | 483 s | **379 s** |

The two sorted BAMs hold the same 182,504,575 records in the same order (all 155,279,121 coordinate groups
identical); the headers differ only in bwa-mem3's `@PG` line. Peak memory with 0.18.0: bwa-mem3 19.3 GB, bamsort-rs
18.3 GB (15.9 GB of compressed runs in memory), at least 23.7 GB of the machine's 63 GB free throughout, so a
64 GB machine (n2-highcpu-64, 26% cheaper per hour than n2-standard-64) holds the task. bamsort-rs's read phase
kept pace with the faster aligner (292 s); its merge took 81 s after bwa-mem3 ended, now a fifth of the task.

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

## The whole HG008 pair in the pipeline (2026-11-29)

The fork's `rust_bamsort` route (`bwa-mem3 0.18.0 mem --bam=0 ... | bamsort-rs --threads 64 --memory-mb <task memory
- 28 GB> --tmp-dir .`, alignment image 0.18.0-0379c9586d) on the public HG008 pair from FASTQ (12 lanes), every later
step pinned as in the fork's HG008 rerun 18, against the first HG008 run (bwa-mem3 0.15.0 | sambamba view | sambamba
sort, 2026-11-26):

| | sambamba run | bamsort-rs run |
|---|---|---|
| alignment task, per lane | 13.2-16.6 min, 61 GB | 5.3-9.4 min, 38-44 GB |
| 12 lanes, five n2-standard-64 at a time | 53 min, 3.4 VM hours, $11.09 | 34 min, 2.0 VM hours, $6.56 |

- **Lane BAMs** (`bamsort-rs compare`, all 12): the same records (174-246 million per lane), none with different
  content; 2-3.5% of the coordinate groups in another order (sambamba's chunk interleaving).
- **REDUX BAMs:** REDUX's choice among tied reads follows their order (redux-rs R41), so a few duplicate groups resolve
  differently: the normal's 789.7 million records in 578.3 million coordinate groups, 33,959 groups (0.006%) with
  different records; the tumor's 2,075.8 million records in 1,258.8 million groups, 118,434 groups (0.009%); one
  duplicate read fewer of 79.4 million in the normal (BamTools); the tumor's BamTools summary is identical.
- **Calls:** PURPLE purity, ploidy, QC, drivers and the PASS small-variant (10,849), germline (841) and SV (381) sets
  identical; copy numbers within 0.0007; one more SAGE PASS indel before PURPLE; COBALT read depths identical; AMBER,
  LILAC, CHORD, CUPPA, SIGS, PEACH and Virus Interpreter outputs byte-identical (fork `RUST_PORTS.md`, "DNA alignment
  through bamsort-rs").

## Open points

- Records that are equal in reference, position and strand come out in input order, where sambamba (with several
  chunks) gives an order set by its memory limit. Steps that depend on the order of such records (REDUX's choice
  among tied reads: redux-rs R41) can therefore differ from a sambamba run; a whole-genome pipeline run would show by
  how much.
- Records that are equal in reference, position and strand keep bwa-mem3's order, so REDUX's result no longer depends
  on the sort's memory setting (sambamba's does).
- The merge after the aligner ends (81 s of 379 on a lane) is one thread choosing records from a heap; merging
  disjoint coordinate ranges on several threads and joining their BGZF output would shorten it.
