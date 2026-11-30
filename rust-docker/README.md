# Running the Rust ports in oncoanalyser

The Rust ports of SAGE, REDUX, ESVEE, AMBER, COBALT, the BamTools metrics, TEAL, LILAC,
CIDER, PAVE, PURPLE, LINX, SIGS, Virus Interpreter, PEACH, CHORD, NEO, CUPPA, qsee, ORANGE and ISOFOX, packaged for use in
place of the Java tools in oncoanalyser
(https://github.com/slowkow/oncoanalyser, branch `rust-ports`, profile `rust_ports`). Two forms:

**A folder on the host**, for running these steps without a container (oncoanalyser's
`--rust_ports_bin`). The ports need nothing beyond the operating system. This builds them and copies
them with the wrappers into one folder:

```bash
rust-docker/install.sh ~/rust-ports
```

**A container image**, for executors that run every task in a container (Google Cloud Batch, AWS
Batch, Kubernetes). Batch machines are x86-64, so build it for linux/amd64. On Google Cloud, Cloud
Build does that and pushes the image to Artifact Registry, without Docker on your machine:

```bash
rust-docker/cloud-build.sh <region>-docker.pkg.dev/<project>/<repository>/hmftools-rust
```

It uploads only the committed files the image needs (about 6 MB; no build folders, nothing
uncommitted), tags the image with the commit id, and takes about 3 minutes on the 32-CPU builder set
in `cloudbuild.yaml`. With Docker, from the repository root:

```bash
docker build --platform linux/amd64 -f rust-docker/Dockerfile -t hmftools-rust:dev .
```

`Dockerfile.dockerignore` limits the build context to the crates, the Java test resources their tests
read, and the wrappers. The build
runs every crate's unit tests on Linux and fails if one fails; the first Linux build found a crash
that macOS hid (rust-htslib's `fetch_seq` freeing htslib's buffer with the Rust allocator), now fixed.
For AWS, build the same Dockerfile and push it to ECR.

**The alignment image** (`align.Dockerfile`), for the DNA alignment step of oncoanalyser's bamsort-rs route
(`--bwamem3_sorter bamsort-rs`, profile `rust_bamsort`): bwa-mem3 from its biocontainer (bioconda's build) and
`bamsort-rs`, linked statically, in place of the sambamba pair. It is a separate image so that a new build of the
ports does not change the alignment task (and its cache):

```bash
rust-docker/cloud-build-align.sh <region>-docker.pkg.dev/<project>/<repository>/hmftools-rust-align
```

The tag defaults to the bwa-mem3 version and the commit id (`0.18.0-<commit>`); `BWA_MEM3=<biocontainers tag>`
picks another bwa-mem3 build.

**The RNA alignment image** (`rna-align.Dockerfile`), for oncoanalyser's STAR_ALIGN_MARKDUPS
(`--rna_star_markdups_pipe`, on in the `rust_markdups` and `rust_ports` profiles): STAR from the biocontainer that
the pipeline's STAR_ALIGN runs (2.7.3a) and `markdups-rs`, linked statically. STAR writes its unsorted BAM to
stdout and markdups-rs sorts it and marks duplicates from the pipe (`SortAndMarkDuplicates --INPUT /dev/stdin
--INPUT_NAME Aligned.out.bam`), so the uncompressed BAM is never written:

```bash
rust-docker/cloud-build-rna-align.sh <region>-docker.pkg.dev/<project>/<repository>/hmftools-rust-rna-align
```

The tag defaults to the STAR version and the commit id (`2.7.3a-<commit>`); `STAR=<biocontainers tag>` picks
another STAR build.

## Contents

| Command | What it is |
|---|---|
| `sage-rs`, `redux-rs`, `esvee-rs`, `amber-rs`, `cobalt-rs`, `bam-tools-rs`, `teal-rs`, `lilac-rs`, `cider-rs`, `pave-rs`, `purple-rs`, `linx-rs`, `sigs-rs`, `virus-interpreter-rs`, `peach-rs`, `chord-rs`, `neo-rs`, `cuppa-rs`, `qsee-rs`, `orange-rs`, `isofox-rs`, `markdups-rs` | the ports (the folders of the same names); `markdups-rs` is Picard's MarkDuplicates as GATK 4.6.1.0 runs it, not an hmftools program |
| `sage`, `redux`, `esvee`, `amber`, `cobalt`, `bamtools`, `teal`, `lilac`, `cider`, `pave`, `purple`, `linx`, `sigs`, `virusinterpreter`, `peach`, `chord`, `neo`, `cuppa`, `qsee`, `orange`, `isofox`, `gatk` | wrappers (`bin/`) that take the Java tools' command lines as oncoanalyser writes them; `gatk` runs only `gatk [--java-options ...] MarkDuplicates ...`, and `gatk --version` prints markdups-rs's own version |
| `samtools`, `sambamba` | given to REDUX and ESVEE as `-bamtool`; the ports only check that the path exists (they sort and index BAMs themselves), so on the host these must be on `PATH` too |

The wrappers drop JVM options (`-Xmx...`, `-XX:...`, `-D...=...`) and turn Java main classes into
subcommands:

| Java main class | Rust command |
|---|---|
| `com.hartwig.hmftools.sage.SageApplication` (or none) | `sage-rs` |
| `com.hartwig.hmftools.sage.append.SageAppendApplication` | `sage-rs append` |
| `com.hartwig.hmftools.sage.tinc.TincAnalyser` | `sage-rs tinc` |
| `com.hartwig.hmftools.redux.ReduxApplication` (or none) | `redux-rs` |
| `com.hartwig.hmftools.esvee.EsveeApplication` (or none) | `esvee-rs` (all four steps) |
| `com.hartwig.hmftools.esvee.prep.PrepApplication` and the other three steps | `esvee-rs prep`, `assembly`, `depth`, `caller` |
| `com.hartwig.hmftools.amber.AmberApplication` (or none) | `amber-rs` |
| `com.hartwig.hmftools.cobalt.CobaltApplication` (or none) | `cobalt-rs` |
| `com.hartwig.hmftools.bamtools.metrics.BamMetrics` (or none) | `bam-tools-rs` |
| `com.hartwig.hmftools.teal.TealPipelineTelbamApp`, `TealPipelineApp`, `TealApplication` | `teal-rs` with the class (teal-rs takes the classes itself) |
| `com.hartwig.hmftools.lilac.LilacApplication` (or none) | `lilac-rs` |
| `com.hartwig.hmftools.cider.CiderApplication` (or none) | `cider-rs` (cider-rs takes the class itself) |
| `com.hartwig.hmftools.pave.PaveApplication` (or none) | `pave-rs` |
| `com.hartwig.hmftools.purple.PurpleApplication` (or none) | `purple-rs` (`-circos`, with or without a value, becomes `-circos_native`: the Circos and R plots are drawn natively) |
| `com.hartwig.hmftools.linx.LinxApplication` (or none), `linx.visualiser.SvVisualiser` | `linx-rs` (the visualiser draws its plots natively; `-circos` is never run) |
| `com.hartwig.hmftools.sigs.fitter.SignatureFitter` (or none) | `sigs-rs` |
| `com.hartwig.hmftools.virusinterpreter.VirusInterpreterApplication` (or none) | `virus-interpreter-rs` |
| `com.hartwig.hmftools.peach.PeachApplication` (or none) | `peach-rs` |
| `com.hartwig.hmftools.chord.ChordApplication` (or none), `ChordDataPrep`, `ChordModel` | `chord-rs` (it takes the classes itself; the prediction needs no R) |
| `com.hartwig.hmftools.neo.epitope.NeoEpitopeFinder` (or none), `com.hartwig.hmftools.neo.score.NeoScorer` | `neo-rs` (it takes the classes itself) |
| `com.hartwig.hmftools.cup.prep.CuppaDataPrep`, `cup.cli.PredictionRunner` (or none) | `cuppa-rs` (it takes the classes itself) |
| `com.hartwig.hmftools.qsee.QseeApplication` (or none) and qsee's other entry points | `qsee-rs` (it takes the classes itself and draws the visual report natively, PNG and PDF) |
| `com.hartwig.hmftools.isofox.Isofox` (or none) | `isofox-rs` (ISOFOX 2.1 for bwa-mem3 + TARS RNA BAMs, 2.0.1 for STAR: `-isofox_version`) |
| `com.hartwig.hmftools.orange.OrangeApplication` (or none) | `orange-rs` (the JSON report, the plot copies and the PDF report) |

The image also has a `python` that runs only `python -m cuppa.predict` (as `cuppa-rs predict`), the second
command of oncoanalyser's CUPPA task; there is no Python in the image.

Any other main class is refused with exit code 2. `-version` prints the version in Java's form, for
example `Sage version 5.1`.

`-java_compat` (or `<TOOL>_JAVA_COMPAT=1`, for example `SAGE_JAVA_COMPAT=1`) makes each port reproduce
the Java tool's output exactly; by default the ports correct the faults listed in their
REPORT.md files.
