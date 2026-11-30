//! `-input_copy_dir` (not a Java option): the input BAMs and their indexes are copied into a local folder before
//! REDUX reads them, with several readers per file. For inputs on a network file system: a bucket mount (gcsfuse) reads
//! one stream per open file at about 150 MB/s and makes each random read wait on the network, and REDUX's first pass
//! (the unmapping regions) is thousands of small random reads into every input. Copying the 104 GB of a 1.8 billion
//! read tumor this way takes a minute or two; the output does not change (only the paths read from).

use anyhow::{Context, Result};
use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const CHUNK: u64 = 8 << 20;
const SEGMENT: u64 = 1 << 30;

/// The copies, removed when dropped.
pub struct InputCopies {
    files: Vec<PathBuf>,
}

impl Drop for InputCopies {
    fn drop(&mut self) {
        for f in &self.files {
            let _ = std::fs::remove_file(f);
        }
    }
}

/// The index htslib finds for `bam`: `<bam>.bai`, else the name with `.bam` replaced by `.bai`.
fn index_of(bam: &str) -> Option<(PathBuf, String)> {
    let name = Path::new(bam).file_name()?.to_string_lossy().to_string();
    let a = PathBuf::from(format!("{bam}.bai"));
    if a.exists() {
        return Some((a, format!("{name}.bai")));
    }
    let stem = bam.strip_suffix(".bam")?;
    let b = PathBuf::from(format!("{stem}.bai"));
    if b.exists() {
        return Some((b, format!("{}.bai", name.strip_suffix(".bam").unwrap_or(&name))));
    }
    None
}

/// Copies `bams` (and their indexes) into `dir` with `threads` readers, each reading 32 MB pieces at its own offset;
/// returns the copies' paths in the order of `bams` and a guard that removes them.
pub fn copy_inputs(bams: &[String], dir: &str, threads: usize) -> Result<(Vec<String>, InputCopies)> {
    std::fs::create_dir_all(dir).with_context(|| format!("input copy folder {dir}"))?;
    let start = std::time::Instant::now();
    let mut pairs: Vec<(PathBuf, PathBuf)> = Vec::new();
    let mut new_bams = Vec::new();
    for (i, bam) in bams.iter().enumerate() {
        let name = Path::new(bam).file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_else(|| format!("input{i}.bam"));
        let dst = Path::new(dir).join(&name);
        if pairs.iter().any(|(_, d)| *d == dst) {
            anyhow::bail!("two inputs named {name}: -input_copy_dir needs distinct file names");
        }
        pairs.push((PathBuf::from(bam), dst.clone()));
        if let Some((src_idx, idx_name)) = index_of(bam) {
            pairs.push((src_idx, Path::new(dir).join(idx_name)));
        }
        new_bams.push(dst.to_string_lossy().to_string());
    }
    let guard = InputCopies { files: pairs.iter().map(|(_, d)| d.clone()).collect() };
    // Segments of up to 1 GB, in file order; a worker reads a segment front to back through its own handle on the
    // source. On a bucket mount each handle is one stream, read ahead while it goes forward: handles shared between
    // threads, or pieces taken in turn by different threads, become random reads that each wait on the network.
    let mut segments: Vec<(usize, u64, u64)> = Vec::new();
    let mut total = 0u64;
    for (k, (s, d)) in pairs.iter().enumerate() {
        let len = std::fs::metadata(s).with_context(|| format!("cannot open {}", s.display()))?.len();
        File::create(d).with_context(|| format!("cannot create {}", d.display()))?.set_len(len)?;
        let mut off = 0;
        while off < len {
            let n = SEGMENT.min(len - off);
            segments.push((k, off, n));
            off += n;
        }
        total += len;
    }
    let next = AtomicUsize::new(0);
    let error: Mutex<Option<anyhow::Error>> = Mutex::new(None);
    std::thread::scope(|scope| {
        for _ in 0..threads.max(1).min(segments.len().max(1)) {
            scope.spawn(|| {
                let mut buf = vec![0u8; CHUNK as usize];
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= segments.len() || error.lock().unwrap().is_some() {
                        return;
                    }
                    let (k, start, n) = segments[i];
                    let r = (|| -> Result<()> {
                        let src = File::open(&pairs[k].0).with_context(|| format!("cannot open {}", pairs[k].0.display()))?;
                        let dst = std::fs::OpenOptions::new().write(true).open(&pairs[k].1).with_context(|| format!("cannot open {}", pairs[k].1.display()))?;
                        let mut off = start;
                        while off < start + n {
                            let len = CHUNK.min(start + n - off) as usize;
                            src.read_exact_at(&mut buf[..len], off).with_context(|| format!("reading {}", pairs[k].0.display()))?;
                            dst.write_all_at(&buf[..len], off).with_context(|| format!("writing {}", pairs[k].1.display()))?;
                            off += len as u64;
                        }
                        Ok(())
                    })();
                    if let Err(e) = r {
                        error.lock().unwrap().get_or_insert(e);
                        return;
                    }
                }
            });
        }
    });
    if let Some(e) = error.into_inner().unwrap() {
        return Err(e);
    }
    // the sources' modification times: copied in parallel, an index can end before its BAM, and htslib warns at
    // every index load when the index is the older file
    for (s, d) in &pairs {
        let t = std::fs::metadata(s)?.modified()?;
        std::fs::OpenOptions::new().write(true).open(d)?.set_modified(t)?;
    }
    let secs = start.elapsed().as_secs_f64();
    crate::info!(
        "copied {} input files ({:.1} GB) to {dir} in {:.1} s ({:.0} MB/s)",
        pairs.len(),
        total as f64 / 1e9,
        secs,
        total as f64 / 1e6 / secs.max(1e-9)
    );
    Ok((new_bams, guard))
}
