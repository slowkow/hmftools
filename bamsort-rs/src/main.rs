//! bamsort-rs: the coordinate sort of an aligner's BAM stream, with the index, in one pass: what
//! `sambamba view | sambamba sort` does in oncoanalyser's DNA alignment step (bwa-mem3), without the SAM text
//! and without temporary files on disk while memory lasts.
//!
//! The records are read (BGZF, any level; bwa-mem3 `--bam=0` writes level 0), cut into runs of `--run-mb`,
//! and each run is sorted and compressed (deflate level 1, in memory) on worker threads while the aligner goes
//! on; the last run stays as it is. At the end the runs are merged and written at `--level` (6, as sambamba
//! sort), with the index built from the blocks' addresses as they are written.
//!
//! The order is samtools' and sambamba's: the reference as an unsigned number (unplaced records last), the
//! position, the reverse strand after the forward one; records equal in all three keep their input order
//! (a stable sort). sambamba sort gives that order when the input fits in one of its memory chunks; with
//! several chunks it interleaves equal records of different chunks in an order that depends on its memory
//! limit (README.md).

#[cfg(feature = "mimalloc")]
#[global_allocator]
static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;

mod bai;
mod bgzf;
mod compare;
mod rec;

use anyhow::{Context, Result, bail};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, VecDeque};
use std::io::{Read, Write};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, sync_channel};
use std::sync::{Arc, Mutex};
use std::time::Instant;

use crate::bai::{BaiBuilder, IndexEntry};
use crate::bgzf::{BLOCK_DATA, BgzfReader, BgzfWriter, Deflater, Inflater, inflate_block, read_raw_block};

pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// the low bits of a run's sort key hold the record's offset in the run, which keeps equal records in input order
const OFFSET_BITS: u32 = 63;
const OFFSET_MASK: u128 = (1u128 << OFFSET_BITS) - 1;

macro_rules! log_info {
    ($($arg:tt)*) => { eprintln!("[bamsort-rs] {}", format!($($arg)*)) };
}

struct Opts {
    input: String,
    out: String,
    threads: usize,
    level: i32,
    run_bytes: usize,
    memory_bytes: usize,
    tmp_dir: String,
    index: bool,
    narrow: bool,
    command_line: String,
}

fn usage() -> &'static str {
    "usage: bamsort-rs -o OUT.bam [options] [INPUT.bam | -]
  Sorts a BAM by coordinate (stable) and writes OUT.bam and OUT.bam.bai. INPUT defaults to standard input.
  -o, --out FILE        the sorted BAM
  -t, --threads N       worker threads (default: the CPUs the process may use)
  -l, --level N         deflate level of the output, 0-12 (default 6, as sambamba sort)
      --run-mb N        records sorted per run (default 1024)
      --memory-mb N     compressed runs held in memory before further runs go to --tmp-dir (default 65536)
      --tmp-dir DIR     for runs beyond --memory-mb (default: OUT's folder)
      --no-index        do not write OUT.bam.bai
      --keep-integer-types  copy integer tags as stored (by default each is stored in the narrowest type, as a SAM
                        parser stores it: bwa-mem3 --bam writes int32, sambamba view from SAM text the narrowest)
      --version
       bamsort-rs compare A.bam B.bam   the same records in the same coordinate order? (counts only)"
}

fn parse_args() -> Result<Opts> {
    let argv: Vec<String> = std::env::args().collect();
    let command_line = argv.join(" ");
    let mut o = Opts {
        input: "-".into(),
        out: String::new(),
        threads: std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
        level: 6,
        run_bytes: 1024 << 20,
        memory_bytes: 65536usize << 20,
        tmp_dir: String::new(),
        index: true,
        narrow: true,
        command_line,
    };
    let mut positional = Vec::new();
    let mut i = 1;
    let value = |i: usize| -> Result<String> { argv.get(i + 1).cloned().with_context(|| format!("{} needs a value", argv[i])) };
    while i < argv.len() {
        let a = argv[i].as_str();
        match a {
            "-o" | "--out" => {
                o.out = value(i)?;
                i += 1;
            }
            "-t" | "--threads" => {
                o.threads = value(i)?.parse::<usize>().context("--threads")?.max(1);
                i += 1;
            }
            "-l" | "--level" => {
                o.level = value(i)?.parse().context("--level")?;
                if !(0..=12).contains(&o.level) {
                    bail!("--level must be 0 to 12");
                }
                i += 1;
            }
            "--run-mb" => {
                o.run_bytes = value(i)?.parse::<usize>().context("--run-mb")?.max(1) << 20;
                i += 1;
            }
            "--memory-mb" => {
                o.memory_bytes = value(i)?.parse::<usize>().context("--memory-mb")? << 20;
                i += 1;
            }
            "--tmp-dir" => {
                o.tmp_dir = value(i)?;
                i += 1;
            }
            "--no-index" => o.index = false,
            "--keep-integer-types" => o.narrow = false,
            "--version" | "-version" => {
                println!("bamsort-rs {VERSION}");
                std::process::exit(0);
            }
            "-h" | "--help" => {
                println!("{}", usage());
                std::process::exit(0);
            }
            _ if a.starts_with('-') && a != "-" => bail!("unknown option {a}\n{}", usage()),
            _ => positional.push(a.to_string()),
        }
        i += 1;
    }
    if o.out.is_empty() {
        bail!("no output (-o)\n{}", usage());
    }
    match positional.len() {
        0 => {}
        1 => o.input = positional.pop().unwrap(),
        _ => bail!("one input at most\n{}", usage()),
    }
    if o.run_bytes as u128 > OFFSET_MASK {
        bail!("--run-mb too large");
    }
    if o.tmp_dir.is_empty() {
        o.tmp_dir = std::path::Path::new(&o.out).parent().map(|p| p.to_string_lossy().to_string()).filter(|p| !p.is_empty()).unwrap_or_else(|| ".".into());
    }
    Ok(o)
}

// ---------------------------------------------------------------------------------------------------
// header

struct Header {
    text: Vec<u8>,
    /// n_ref and the references, as in the input
    refs: Vec<u8>,
    n_ref: usize,
}

fn read_header(r: &mut BgzfReader) -> Result<Header> {
    let mut magic = [0u8; 4];
    r.read_exact(&mut magic).context("not a BAM stream")?;
    if &magic != b"BAM\x01" {
        bail!("{}: not a BAM stream (bamsort-rs reads BAM; give bwa-mem3 --bam)", r.path());
    }
    let mut b4 = [0u8; 4];
    r.read_exact(&mut b4)?;
    let l_text = i32::from_le_bytes(b4);
    if l_text < 0 {
        bail!("bad BAM header length");
    }
    let mut text = vec![0u8; l_text as usize];
    r.read_exact(&mut text)?;
    while text.last() == Some(&0) {
        text.pop();
    }
    r.read_exact(&mut b4)?;
    let n_ref = i32::from_le_bytes(b4);
    if n_ref < 0 {
        bail!("bad reference count");
    }
    let mut refs = b4.to_vec();
    for _ in 0..n_ref {
        r.read_exact(&mut b4)?;
        let l_name = i32::from_le_bytes(b4);
        if l_name <= 0 {
            bail!("bad reference name length");
        }
        refs.extend_from_slice(&b4);
        let mut name = vec![0u8; l_name as usize + 4];
        r.read_exact(&mut name)?;
        refs.extend_from_slice(&name);
    }
    Ok(Header { text, refs, n_ref: n_ref as usize })
}

/// The input's header text as a coordinate-sorted BAM's: @HD with SO:coordinate (GO and SS removed; added as
/// `@HD VN:1.6 SO:coordinate` when there is none), the other lines as they were, and this program's @PG line
/// after the last one.
fn sorted_header_text(text: &[u8], command_line: &str) -> Vec<u8> {
    let s = String::from_utf8_lossy(text);
    let mut lines: Vec<String> = s.lines().filter(|l| !l.is_empty()).map(|l| l.to_string()).collect();
    if lines.first().is_some_and(|l| l.starts_with("@HD\t") || l == "@HD") {
        let fields: Vec<&str> = lines[0].split('\t').collect();
        let mut out: Vec<String> = Vec::new();
        let mut had_so = false;
        for f in fields {
            if f.starts_with("SO:") {
                out.push("SO:coordinate".into());
                had_so = true;
            } else if f.starts_with("GO:") || f.starts_with("SS:") {
                continue;
            } else {
                out.push(f.to_string());
            }
        }
        if !had_so {
            out.push("SO:coordinate".into());
        }
        lines[0] = out.join("\t");
    } else {
        lines.insert(0, "@HD\tVN:1.6\tSO:coordinate".into());
    }
    let ids: Vec<String> =
        lines.iter().filter(|l| l.starts_with("@PG\t")).filter_map(|l| l.split('\t').find_map(|f| f.strip_prefix("ID:")).map(|s| s.to_string())).collect();
    let mut id = "bamsort-rs".to_string();
    let mut n = 1;
    while ids.contains(&id) {
        id = format!("bamsort-rs.{n}");
        n += 1;
    }
    let mut pg = format!("@PG\tID:{id}\tPN:bamsort-rs");
    if let Some(last) = ids.last() {
        pg.push_str(&format!("\tPP:{last}"));
    }
    pg.push_str(&format!("\tVN:{VERSION}\tCL:{}", command_line.replace(['\t', '\n'], " ")));
    let at = lines.iter().rposition(|l| l.starts_with("@PG\t")).map(|i| i + 1).unwrap_or(lines.len());
    lines.insert(at, pg);
    let mut out = lines.join("\n").into_bytes();
    out.push(b'\n');
    out
}

fn write_header(w: &mut BgzfWriter, h: &Header, text: &[u8]) -> Result<()> {
    let mut out = Vec::with_capacity(text.len() + h.refs.len() + 8);
    out.extend_from_slice(b"BAM\x01");
    out.extend_from_slice(&(text.len() as i32).to_le_bytes());
    out.extend_from_slice(text);
    out.extend_from_slice(&h.refs);
    w.write(&out)
}

// ---------------------------------------------------------------------------------------------------
// runs

/// Records as read (each with its 4-byte length), and one key per record: the coordinate key above the
/// record's offset.
struct RawRun {
    id: usize,
    data: Vec<u8>,
    keys: Vec<u128>,
}

impl RawRun {
    fn new(id: usize, capacity: usize) -> Self {
        RawRun { id, data: Vec::with_capacity(capacity + (1 << 20)), keys: Vec::new() }
    }
    #[inline]
    fn record_at(&self, key: u128) -> &[u8] {
        let off = (key & OFFSET_MASK) as usize;
        let len = u32::from_le_bytes(self.data[off..off + 4].try_into().unwrap()) as usize;
        &self.data[off..off + 4 + len]
    }
}

/// A sorted run as BGZF blocks (level 1), in memory or in a temporary file.
enum Stored {
    Mem(Vec<u8>),
    File(String),
}

struct DoneRun {
    id: usize,
    stored: Stored,
    records: u64,
}

/// A BGZF stream built in memory.
struct MemBgzf {
    d: Deflater,
    block: Vec<u8>,
    out: Vec<u8>,
}

impl MemBgzf {
    fn new(level: i32, capacity: usize) -> Self {
        MemBgzf { d: Deflater::new(level), block: Vec::with_capacity(BLOCK_DATA), out: Vec::with_capacity(capacity) }
    }
    fn write(&mut self, mut data: &[u8]) {
        while !data.is_empty() {
            let n = (BLOCK_DATA - self.block.len()).min(data.len());
            self.block.extend_from_slice(&data[..n]);
            data = &data[n..];
            if self.block.len() == BLOCK_DATA {
                self.d.block(&self.block, &mut self.out);
                self.block.clear();
            }
        }
    }
    fn finish(mut self) -> Vec<u8> {
        if !self.block.is_empty() {
            self.d.block(&self.block, &mut self.out);
        }
        self.out
    }
}

/// Sorts a run and compresses it; into memory while the runs so far stay under the memory limit, else into a
/// temporary file.
fn store_run(mut run: RawRun, tmp_dir: &str, in_memory: &AtomicUsize, memory_limit: usize, narrow: bool) -> Result<DoneRun> {
    run.keys.sort_unstable();
    let mut z = MemBgzf::new(1, run.data.len() / 3);
    let mut scratch = Vec::new();
    for &k in &run.keys {
        let r = run.record_at(k);
        if narrow {
            scratch.clear();
            rec::append_narrowed(&mut scratch, &r[4..])?;
            z.write(&scratch);
        } else {
            z.write(r);
        }
    }
    let bytes = z.finish();
    let records = run.keys.len() as u64;
    drop(run.data);
    let total = in_memory.fetch_add(bytes.len(), Ordering::SeqCst) + bytes.len();
    let stored = if total > memory_limit {
        in_memory.fetch_sub(bytes.len(), Ordering::SeqCst);
        let path = format!("{tmp_dir}/bamsort-rs.{}.run{:05}.tmp", std::process::id(), run.id);
        std::fs::write(&path, &bytes).with_context(|| format!("writing the temporary run {path}"))?;
        Stored::File(path)
    } else {
        Stored::Mem(bytes)
    };
    Ok(DoneRun { id: run.id, stored, records })
}

// ---------------------------------------------------------------------------------------------------
// merge

/// The records of a stored run in order: blocks inflated on their own thread, handed over in chunks.
struct RunCursor {
    rx: Receiver<Result<Vec<u8>>>,
    buf: Vec<u8>,
    pos: usize,
    handle: Option<std::thread::JoinHandle<()>>,
}

impl RunCursor {
    fn open(stored: Stored) -> RunCursor {
        let (tx, rx) = sync_channel::<Result<Vec<u8>>>(4);
        let handle = std::thread::spawn(move || {
            let res = (|| -> Result<()> {
                let (mut src, path): (Box<dyn Read>, String) = match stored {
                    Stored::Mem(v) => (Box::new(std::io::Cursor::new(v)), "a run in memory".to_string()),
                    Stored::File(p) => {
                        let f = std::fs::File::open(&p).with_context(|| format!("opening the temporary run {p}"))?;
                        let _ = std::fs::remove_file(&p);
                        (Box::new(std::io::BufReader::with_capacity(4 << 20, f)), p)
                    }
                };
                let mut inf = Inflater::new();
                let mut raw = Vec::new();
                let mut chunk = Vec::with_capacity(4 << 20);
                while read_raw_block(&mut src, &mut raw, &path)? {
                    inflate_block(&mut inf, &raw, &mut chunk, &path)?;
                    if chunk.len() >= (4 << 20) - BLOCK_DATA {
                        if tx.send(Ok(std::mem::replace(&mut chunk, Vec::with_capacity(4 << 20)))).is_err() {
                            return Ok(());
                        }
                    }
                }
                if !chunk.is_empty() {
                    let _ = tx.send(Ok(chunk));
                }
                Ok(())
            })();
            if let Err(e) = res {
                let _ = tx.send(Err(e));
            }
        });
        RunCursor { rx, buf: Vec::new(), pos: 0, handle: Some(handle) }
    }

    /// Makes `n` bytes available from `pos`; false at the end of the run.
    fn fill(&mut self, n: usize) -> Result<bool> {
        while self.buf.len() - self.pos < n {
            match self.rx.recv() {
                Ok(chunk) => {
                    let chunk = chunk?;
                    if self.pos > 0 {
                        self.buf.drain(..self.pos);
                        self.pos = 0;
                    }
                    if self.buf.is_empty() {
                        self.buf = chunk;
                    } else {
                        self.buf.extend_from_slice(&chunk);
                    }
                }
                Err(_) => {
                    if self.buf.len() == self.pos {
                        return Ok(false);
                    }
                    bail!("a sorted run ended part way through a record");
                }
            }
        }
        Ok(true)
    }

    /// The length of the next record (with its 4-byte length), or None at the end.
    fn peek(&mut self) -> Result<Option<usize>> {
        if !self.fill(4)? {
            return Ok(None);
        }
        let len = u32::from_le_bytes(self.buf[self.pos..self.pos + 4].try_into().unwrap()) as usize + 4;
        if !self.fill(len)? {
            bail!("a sorted run ended part way through a record");
        }
        Ok(Some(len))
    }
}

impl Drop for RunCursor {
    fn drop(&mut self) {
        // let the reader thread finish (it stops when the receiver is gone)
        let (_, dead) = sync_channel(1);
        self.rx = dead;
        if let Some(h) = self.handle.take() {
            let _ = h.join();
        }
    }
}

enum Source {
    Stored(RunCursor),
    Last { at: usize },
}

/// Writes every record in order, building the index from the virtual offsets as blocks are written.
fn merge_and_write(o: &Opts, h: &Header, text: &[u8], done: Vec<DoneRun>, last: RawRun) -> Result<u64> {
    let mut w = BgzfWriter::create(&o.out, o.level, o.threads)?;
    write_header(&mut w, h, text)?;
    let mut bai = if o.index { Some(BaiBuilder::new(h.n_ref)) } else { None };
    let mut pending: VecDeque<(IndexEntry, u64, u64)> = VecDeque::new();

    let mut sources: Vec<Source> = Vec::new();
    for d in done {
        sources.push(Source::Stored(RunCursor::open(d.stored)));
    }
    sources.push(Source::Last { at: 0 });
    // (coordinate key, source): equal keys come from the earlier run first, and runs are in input order
    let mut heap: BinaryHeap<Reverse<(u128, usize)>> = BinaryHeap::new();
    let key_of = |src: &mut Source, last: &RawRun| -> Result<Option<u128>> {
        match src {
            Source::Stored(c) => Ok(c.peek()?.map(|_| rec::coordinate_key(&c.buf[c.pos + 4..]))),
            Source::Last { at } => Ok(last.keys.get(*at).map(|k| k >> OFFSET_BITS)),
        }
    };
    for i in 0..sources.len() {
        if let Some(k) = key_of(&mut sources[i], &last)? {
            heap.push(Reverse((k, i)));
        }
    }
    let mut written: u64 = 0;
    let mut scratch = Vec::new();
    while let Some(Reverse((_, i))) = heap.pop() {
        let start_u = w.position();
        let (ref_id, start, end, bin, unmapped);
        match &mut sources[i] {
            Source::Stored(c) => {
                let len = c.peek()?.expect("a record");
                let r = &c.buf[c.pos..c.pos + len];
                let body = &r[4..];
                ref_id = rec::ref_id(body);
                start = rec::pos(body) + 1;
                end = rec::alignment_end(body);
                bin = if start == 0 { 0 } else { rec::indexing_bin(body) };
                unmapped = rec::flag(body) & rec::FLAG_UNMAPPED != 0;
                w.write(r)?;
                c.pos += len;
            }
            Source::Last { at } => {
                let mut r = last.record_at(last.keys[*at]);
                if o.narrow {
                    scratch.clear();
                    rec::append_narrowed(&mut scratch, &r[4..])?;
                    r = &scratch;
                }
                let body = &r[4..];
                ref_id = rec::ref_id(body);
                start = rec::pos(body) + 1;
                end = rec::alignment_end(body);
                bin = if start == 0 { 0 } else { rec::indexing_bin(body) };
                unmapped = rec::flag(body) & rec::FLAG_UNMAPPED != 0;
                w.write(r)?;
                *at += 1;
            }
        }
        written += 1;
        if let Some(b) = &mut bai {
            let e = IndexEntry { ref_id, start, end, bin, unmapped, chunk_start: 0, chunk_end: 0 };
            pending.push_back((e, start_u, w.position()));
            while let Some((e, s, t)) = pending.front() {
                let (Some(vs), Some(vt)) = (w.virtual_offset(*s), w.virtual_offset(*t)) else { break };
                let mut e = *e;
                e.chunk_start = vs;
                e.chunk_end = vt;
                b.add(&e)?;
                pending.pop_front();
            }
        }
        if let Some(k) = key_of(&mut sources[i], &last)? {
            heap.push(Reverse((k, i)));
        }
    }
    drop(sources);
    w.finish()?;
    if let Some(mut b) = bai {
        while let Some((mut e, s, t)) = pending.pop_front() {
            e.chunk_start = w.virtual_offset(s).context("index offset")?;
            e.chunk_end = w.virtual_offset(t).context("index offset")?;
            b.add(&e)?;
        }
        let path = format!("{}.bai", o.out);
        std::fs::write(&path, b.finish()).with_context(|| format!("cannot write {path}"))?;
    }
    Ok(written)
}

// ---------------------------------------------------------------------------------------------------

fn run() -> Result<()> {
    let argv: Vec<String> = std::env::args().collect();
    if argv.get(1).map(|s| s.as_str()) == Some("compare") {
        if argv.len() != 4 {
            bail!("usage: bamsort-rs compare A.bam B.bam");
        }
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(8);
        if !compare::compare(&argv[2], &argv[3], threads)? {
            std::process::exit(1);
        }
        return Ok(());
    }
    let o = parse_args()?;
    let start = Instant::now();
    let input_path = if o.input == "-" { "/dev/stdin".to_string() } else { o.input.clone() };
    // inflating the input: little work for an aligner's level-0 stream, more for a compressed BAM
    let read_threads = (o.threads / 16).clamp(1, 4);
    let workers = (o.threads / 16).clamp(1, 4);
    log_info!("bamsort-rs {VERSION}: {} -> {} ({} threads, runs of {} MB, {workers} run workers)", o.input, o.out, o.threads, o.run_bytes >> 20);
    let mut r = BgzfReader::open(&input_path, read_threads)?;
    let h = read_header(&mut r)?;
    let text = sorted_header_text(&h.text, &o.command_line);

    let in_memory = Arc::new(AtomicUsize::new(0));
    let (job_tx, job_rx) = sync_channel::<RawRun>(workers);
    let job_rx = Arc::new(Mutex::new(job_rx));
    let (done_tx, done_rx) = std::sync::mpsc::channel::<Result<DoneRun>>();
    let mut handles = Vec::new();
    for _ in 0..workers {
        let job_rx = job_rx.clone();
        let done_tx = done_tx.clone();
        let in_memory = in_memory.clone();
        let tmp = o.tmp_dir.clone();
        let limit = o.memory_bytes;
        let narrow = o.narrow;
        handles.push(std::thread::spawn(move || {
            loop {
                let job = { job_rx.lock().unwrap().recv() };
                let Ok(run) = job else { return };
                if done_tx.send(store_run(run, &tmp, &in_memory, limit, narrow)).is_err() {
                    return;
                }
            }
        }));
    }
    drop(done_tx);

    let mut cur = RawRun::new(0, o.run_bytes);
    let mut rec_buf = Vec::new();
    let mut n: u64 = 0;
    let mut runs = 0usize;
    while r.read_record(&mut rec_buf)? {
        rec::check(&rec_buf)?;
        let off = cur.data.len() as u128;
        cur.keys.push((rec::coordinate_key(&rec_buf) << OFFSET_BITS) | off);
        cur.data.extend_from_slice(&(rec_buf.len() as u32).to_le_bytes());
        cur.data.extend_from_slice(&rec_buf);
        n += 1;
        if cur.data.len() >= o.run_bytes {
            runs += 1;
            let full = std::mem::replace(&mut cur, RawRun::new(runs, o.run_bytes));
            job_tx.send(full).map_err(|_| anyhow::anyhow!("a run worker failed"))?;
        }
    }
    drop(r);
    drop(job_tx);
    let read_s = start.elapsed().as_secs_f64();
    cur.keys.sort_unstable();
    let mut done: Vec<DoneRun> = Vec::new();
    for d in done_rx {
        done.push(d?);
    }
    for hd in handles {
        let _ = hd.join();
    }
    done.sort_by_key(|d| d.id);
    let stored_records: u64 = done.iter().map(|d| d.records).sum();
    let on_disk = done.iter().filter(|d| matches!(d.stored, Stored::File(_))).count();
    log_info!(
        "read {n} records in {read_s:.1} s: {} sorted runs ({} MB compressed in memory, {on_disk} on disk) and {} records in the last",
        done.len(),
        in_memory.load(Ordering::SeqCst) >> 20,
        n - stored_records
    );
    let merge_start = Instant::now();
    let written = merge_and_write(&o, &h, &text, done, cur)?;
    if written != n {
        bail!("wrote {written} records of {n}");
    }
    log_info!("merged and wrote {written} records in {:.1} s; done in {:.1} s", merge_start.elapsed().as_secs_f64(), start.elapsed().as_secs_f64());
    std::io::stderr().flush().ok();
    Ok(())
}

fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR bamsort-rs: {e:#}");
        std::process::exit(2);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn header_as_a_sorted_bam() {
        let t = sorted_header_text(b"@SQ\tSN:c\tLN:10\n@PG\tID:bwa-mem3\tPN:bwa-mem3\n", "bamsort-rs -o x.bam");
        assert_eq!(
            String::from_utf8(t).unwrap(),
            "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:c\tLN:10\n@PG\tID:bwa-mem3\tPN:bwa-mem3\n@PG\tID:bamsort-rs\tPN:bamsort-rs\tPP:bwa-mem3\tVN:0.1.0\tCL:bamsort-rs -o x.bam\n"
        );
        let t = sorted_header_text(b"@HD\tVN:1.5\tSO:queryname\tSS:queryname:natural\n@SQ\tSN:c\tLN:10\n", "c");
        assert!(String::from_utf8(t).unwrap().starts_with("@HD\tVN:1.5\tSO:coordinate\n@SQ\tSN:c\tLN:10\n@PG\tID:bamsort-rs\tPN:bamsort-rs\tVN:"));
    }
}
