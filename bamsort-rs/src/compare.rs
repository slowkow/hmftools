//! `bamsort-rs compare A.bam B.bam`: whether two coordinate-sorted BAMs hold the same records in the same order.
//! Records are compared field by field with integer tags taken by value (an aligner's BAM writer and a SAM parser
//! may store the same NM as `i` or as `C`); within a run of records with equal coordinate keys, a different order
//! is reported apart from different content. Prints counts only.

use anyhow::{Result, bail};

use crate::bgzf::BgzfReader;
use crate::rec;

/// The record with each integer tag rewritten as `i` (int32) when it fits, so that equal values compare equal.
fn normalized(r: &[u8]) -> Result<(Vec<u8>, bool)> {
    let l_name = r[8] as usize;
    let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
    let l_seq = i32::from_le_bytes([r[16], r[17], r[18], r[19]]) as usize;
    let aux_at = 32 + l_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq;
    let mut out = r[..aux_at].to_vec();
    let mut retyped = false;
    let aux = &r[aux_at..];
    let mut i = 0;
    while i < aux.len() {
        if i + 3 > aux.len() {
            bail!("truncated tag");
        }
        let (tag, t) = (&aux[i..i + 2], aux[i + 2]);
        let v = &aux[i + 3..];
        let int = match t {
            b'c' => Some((v[0] as i8 as i64, 1)),
            b'C' => Some((v[0] as i64, 1)),
            b's' => Some((i16::from_le_bytes([v[0], v[1]]) as i64, 2)),
            b'S' => Some((u16::from_le_bytes([v[0], v[1]]) as i64, 2)),
            b'i' => Some((i32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64, 4)),
            b'I' => Some((u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64, 4)),
            _ => None,
        };
        if let Some((x, n)) = int {
            out.extend_from_slice(tag);
            if x >= i32::MIN as i64 && x <= i32::MAX as i64 {
                out.push(b'i');
                out.extend_from_slice(&(x as i32).to_le_bytes());
            } else {
                out.push(b'I');
                out.extend_from_slice(&(x as u32).to_le_bytes());
            }
            if t != b'i' {
                retyped = true;
            }
            i += 3 + n;
            continue;
        }
        let n = match t {
            b'A' => 1,
            b'f' => 4,
            b'Z' | b'H' => v.iter().position(|&b| b == 0).map(|p| p + 1).ok_or_else(|| anyhow::anyhow!("unterminated string tag"))?,
            b'B' => {
                let sub = v[0];
                let count = u32::from_le_bytes([v[1], v[2], v[3], v[4]]) as usize;
                let w = match sub {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => bail!("bad array tag type"),
                };
                5 + w * count
            }
            _ => bail!("bad tag type {}", t as char),
        };
        out.extend_from_slice(&aux[i..i + 3 + n]);
        i += 3 + n;
    }
    Ok((out, retyped))
}

fn header(r: &mut BgzfReader) -> Result<()> {
    let mut b4 = [0u8; 4];
    r.read_exact(&mut b4)?;
    if &b4 != b"BAM\x01" {
        bail!("{}: not a BAM file", r.path());
    }
    r.read_exact(&mut b4)?;
    let mut text = vec![0u8; i32::from_le_bytes(b4) as usize];
    r.read_exact(&mut text)?;
    r.read_exact(&mut b4)?;
    for _ in 0..i32::from_le_bytes(b4) {
        r.read_exact(&mut b4)?;
        let mut name = vec![0u8; i32::from_le_bytes(b4) as usize + 4];
        r.read_exact(&mut name)?;
    }
    Ok(())
}

/// Reads the next group of records with one coordinate key.
struct Groups {
    r: BgzfReader,
    next: Option<Vec<u8>>,
}

impl Groups {
    fn open(path: &str, threads: usize) -> Result<Self> {
        let mut r = BgzfReader::open(path, threads)?;
        header(&mut r)?;
        let mut first = Vec::new();
        let next = if r.read_record(&mut first)? { Some(first) } else { None };
        Ok(Groups { r, next })
    }
    fn group(&mut self, out: &mut Vec<Vec<u8>>) -> Result<Option<u128>> {
        out.clear();
        let Some(first) = self.next.take() else { return Ok(None) };
        let key = rec::coordinate_key(&first);
        out.push(first);
        loop {
            let mut r = Vec::new();
            if !self.r.read_record(&mut r)? {
                break;
            }
            if rec::coordinate_key(&r) != key {
                self.next = Some(r);
                break;
            }
            out.push(r);
        }
        Ok(Some(key))
    }
}

pub fn compare(a: &str, b: &str, threads: usize) -> Result<bool> {
    let mut ga = Groups::open(a, threads)?;
    let mut gb = Groups::open(b, threads)?;
    let (mut va, mut vb) = (Vec::new(), Vec::new());
    let (mut records, mut groups, mut same_order, mut reordered, mut differ) = (0u64, 0u64, 0u64, 0u64, 0u64);
    let (mut retyped_a, mut retyped_b) = (0u64, 0u64);
    let mut reordered_records = 0u64;
    loop {
        let ka = ga.group(&mut va)?;
        let kb = gb.group(&mut vb)?;
        match (ka, kb) {
            (None, None) => break,
            (Some(x), Some(y)) if x == y => {
                groups += 1;
                records += va.len() as u64;
                let mut na = Vec::with_capacity(va.len());
                let mut nb = Vec::with_capacity(vb.len());
                for r in &va {
                    let (n, t) = normalized(r)?;
                    retyped_a += t as u64;
                    na.push(n);
                }
                for r in &vb {
                    let (n, t) = normalized(r)?;
                    retyped_b += t as u64;
                    nb.push(n);
                }
                if na == nb {
                    same_order += 1;
                } else {
                    na.sort();
                    nb.sort();
                    if na == nb {
                        reordered += 1;
                        reordered_records += va.len() as u64;
                    } else {
                        differ += 1;
                    }
                }
            }
            _ => {
                println!("the files part at group {groups} (after {records} records): different coordinates");
                return Ok(false);
            }
        }
    }
    println!(
        "{records} records in {groups} coordinate groups: {same_order} groups identical, {reordered} the same records in another order ({reordered_records} records), {differ} with different records; records with an integer tag stored narrower than int32: {retyped_a} in A, {retyped_b} in B"
    );
    Ok(differ == 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn integer_tags_by_value() {
        let mut r = vec![0u8; 32];
        r[8] = 2;
        r.extend_from_slice(b"a\0");
        let mut a = r.clone();
        a.extend_from_slice(b"NMC\x03");
        a.extend_from_slice(b"RGZx\0");
        let mut b = r.clone();
        b.extend_from_slice(b"NMi\x03\0\0\0");
        b.extend_from_slice(b"RGZx\0");
        let (na, ta) = normalized(&a).unwrap();
        let (nb, tb) = normalized(&b).unwrap();
        assert_eq!(na, nb);
        assert!(ta && !tb);
    }
}
