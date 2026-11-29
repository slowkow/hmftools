//! What the sort and the index need of a BAM record (its bytes from refID on, without the length).

const CIGAR_M: u32 = 0;
const CIGAR_D: u32 = 2;
const CIGAR_N: u32 = 3;
const CIGAR_EQ: u32 = 7;
const CIGAR_X: u32 = 8;
pub const FLAG_UNMAPPED: u16 = 0x4;
pub const FLAG_REVERSE: u16 = 0x10;

#[inline]
fn i32_at(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

#[inline]
pub fn ref_id(r: &[u8]) -> i32 {
    i32_at(r, 0)
}
#[inline]
pub fn pos(r: &[u8]) -> i32 {
    i32_at(r, 4)
}
#[inline]
pub fn flag(r: &[u8]) -> u16 {
    u16::from_le_bytes([r[14], r[15]])
}

/// The coordinate order of samtools sort and sambamba sort: the reference as an unsigned number (records without
/// one last), the position, the reverse strand after the forward one. 65 bits.
#[inline]
pub fn coordinate_key(r: &[u8]) -> u128 {
    let tid = ref_id(r) as u32 as u128;
    let p = (pos(r) as i64 + 1) as u32 as u128;
    let rev = ((flag(r) & FLAG_REVERSE) != 0) as u128;
    (tid << 33) | (p << 1) | rev
}

/// Checks that the fixed fields and the variable-length parts fit in the record.
pub fn check(r: &[u8]) -> anyhow::Result<()> {
    if r.len() < 32 {
        anyhow::bail!("BAM record of {} bytes is too short", r.len());
    }
    let l_name = r[8] as usize;
    let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
    let l_seq = i32_at(r, 16);
    if l_seq < 0 {
        anyhow::bail!("BAM record with a negative sequence length");
    }
    let need = 32 + l_name + 4 * n_cigar + (l_seq as usize).div_ceil(2) + l_seq as usize;
    if need > r.len() {
        anyhow::bail!("BAM record of {} bytes is shorter than its fields ({need})", r.len());
    }
    Ok(())
}

/// The reference bases the alignment covers (M, D, N, =, X), from the CIGAR in the record.
pub fn reference_length(r: &[u8]) -> i32 {
    let l_name = r[8] as usize;
    let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
    let at = 32 + l_name;
    let mut len = 0i32;
    for i in 0..n_cigar {
        let o = u32::from_le_bytes([r[at + 4 * i], r[at + 4 * i + 1], r[at + 4 * i + 2], r[at + 4 * i + 3]]);
        if matches!(o & 0xf, CIGAR_M | CIGAR_D | CIGAR_N | CIGAR_EQ | CIGAR_X) {
            len += (o >> 4) as i32;
        }
    }
    len
}

/// 1-based alignment end; 0 for an unmapped read (as the index builder takes it)
pub fn alignment_end(r: &[u8]) -> i32 {
    if flag(r) & FLAG_UNMAPPED != 0 { 0 } else { pos(r) + reference_length(r) }
}

/// SAM spec reg2bin for [beg, end)
pub fn region_to_bin(beg: i32, end: i32) -> i32 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return ((1 << 15) - 1) / 7 + (beg >> 14);
    }
    if beg >> 17 == end >> 17 {
        return ((1 << 12) - 1) / 7 + (beg >> 17);
    }
    if beg >> 20 == end >> 20 {
        return ((1 << 9) - 1) / 7 + (beg >> 20);
    }
    if beg >> 23 == end >> 23 {
        return ((1 << 6) - 1) / 7 + (beg >> 23);
    }
    if beg >> 26 == end >> 26 {
        return ((1 << 3) - 1) / 7 + (beg >> 26);
    }
    0
}

/// The bin the index files the record under: from its start and end (an unmapped or zero-length one as one base)
pub fn indexing_bin(r: &[u8]) -> u32 {
    let start = pos(r);
    let mut end = alignment_end(r);
    if end <= start {
        end = start + 1;
    }
    region_to_bin(start, end) as u32
}

/// Appends the record (with its 4-byte length) to `out`, each integer tag stored in the narrowest type that holds
/// its value, as htslib's SAM parser (and so `sambamba view --sam-input`) stores a SAM `i` value: c or s or i when
/// negative, C or S or I otherwise. bwa-mem3's BAM writer stores every integer tag as int32. Other tags are copied.
pub fn append_narrowed(out: &mut Vec<u8>, r: &[u8]) -> anyhow::Result<()> {
    let at = out.len();
    out.extend_from_slice(&[0u8; 4]);
    let l_name = r[8] as usize;
    let n_cigar = u16::from_le_bytes([r[12], r[13]]) as usize;
    let l_seq = i32_at(r, 16) as usize;
    let aux_at = 32 + l_name + 4 * n_cigar + l_seq.div_ceil(2) + l_seq;
    out.extend_from_slice(&r[..aux_at]);
    let aux = &r[aux_at..];
    let mut i = 0;
    while i < aux.len() {
        if i + 3 > aux.len() {
            anyhow::bail!("truncated tag");
        }
        let t = aux[i + 2];
        let v = &aux[i + 3..];
        let int = match t {
            b'c' => Some((v[0] as i8 as i64, 1)),
            b'C' => Some((v[0] as i64, 1)),
            b's' => Some((i16::from_le_bytes([v[0], v[1]]) as i64, 2)),
            b'S' => Some((u16::from_le_bytes([v[0], v[1]]) as i64, 2)),
            b'i' => Some((i32_at(v, 0) as i64, 4)),
            b'I' => Some((u32::from_le_bytes([v[0], v[1], v[2], v[3]]) as i64, 4)),
            _ => None,
        };
        if let Some((x, n)) = int {
            out.extend_from_slice(&aux[i..i + 2]);
            if x < 0 {
                if x >= i8::MIN as i64 {
                    out.push(b'c');
                    out.push(x as i8 as u8);
                } else if x >= i16::MIN as i64 {
                    out.push(b's');
                    out.extend_from_slice(&(x as i16).to_le_bytes());
                } else {
                    out.push(b'i');
                    out.extend_from_slice(&(x as i32).to_le_bytes());
                }
            } else if x <= u8::MAX as i64 {
                out.push(b'C');
                out.push(x as u8);
            } else if x <= u16::MAX as i64 {
                out.push(b'S');
                out.extend_from_slice(&(x as u16).to_le_bytes());
            } else {
                out.push(b'I');
                out.extend_from_slice(&(x as u32).to_le_bytes());
            }
            i += 3 + n;
            continue;
        }
        let n = match t {
            b'A' => 1,
            b'f' => 4,
            b'Z' | b'H' => v.iter().position(|&b| b == 0).map(|p| p + 1).ok_or_else(|| anyhow::anyhow!("unterminated string tag"))?,
            b'B' => {
                if v.len() < 5 {
                    anyhow::bail!("truncated array tag");
                }
                let w = match v[0] {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => anyhow::bail!("bad array tag type"),
                };
                5 + w * u32::from_le_bytes([v[1], v[2], v[3], v[4]]) as usize
            }
            _ => anyhow::bail!("bad tag type {}", t as char),
        };
        if i + 3 + n > aux.len() {
            anyhow::bail!("truncated tag");
        }
        out.extend_from_slice(&aux[i..i + 3 + n]);
        i += 3 + n;
    }
    let len = (out.len() - at - 4) as u32;
    out[at..at + 4].copy_from_slice(&len.to_le_bytes());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rec(tid: i32, p: i32, flag: u16, cigar: &[u32]) -> Vec<u8> {
        let mut r = vec![0u8; 32];
        r[0..4].copy_from_slice(&tid.to_le_bytes());
        r[4..8].copy_from_slice(&p.to_le_bytes());
        r[8] = 2;
        r[12..14].copy_from_slice(&(cigar.len() as u16).to_le_bytes());
        r[14..16].copy_from_slice(&flag.to_le_bytes());
        r.extend_from_slice(b"a\0");
        for c in cigar {
            r.extend_from_slice(&c.to_le_bytes());
        }
        r
    }

    #[test]
    fn order_and_end() {
        let a = rec(0, 100, 0, &[(50 << 4) | CIGAR_M]);
        let b = rec(0, 100, FLAG_REVERSE, &[(50 << 4) | CIGAR_M]);
        let c = rec(1, 5, 0, &[]);
        let u = rec(-1, -1, FLAG_UNMAPPED, &[]);
        assert!(coordinate_key(&a) < coordinate_key(&b));
        assert!(coordinate_key(&b) < coordinate_key(&c));
        assert!(coordinate_key(&c) < coordinate_key(&u));
        assert_eq!(alignment_end(&a), 150);
        assert_eq!(alignment_end(&u), 0);
        let d = rec(0, 100, 0, &[(10 << 4) | CIGAR_M, (5 << 4) | 1, (7 << 4) | CIGAR_D, (3 << 4) | 4]);
        assert_eq!(reference_length(&d), 17);
        assert_eq!(indexing_bin(&a), region_to_bin(100, 150) as u32);
        check(&a).unwrap();
    }

    #[test]
    fn integers_as_htslib_parses_them() {
        let mut r = rec(0, 1, 0, &[]);
        for (v, _) in [(3i32, 'C'), (-3, 'c'), (300, 'S'), (-300, 's'), (70000, 'I'), (-70000, 'i')] {
            r.extend_from_slice(b"XXi");
            r.extend_from_slice(&v.to_le_bytes());
        }
        r.extend_from_slice(b"MCZ5M\0");
        let mut out = Vec::new();
        append_narrowed(&mut out, &r).unwrap();
        let body = &out[4..];
        assert_eq!(u32::from_le_bytes(out[0..4].try_into().unwrap()) as usize, body.len());
        let aux = &body[34..];
        let want: Vec<u8> = [
            &b"XXC\x03"[..],
            b"XXc\xfd",
            b"XXS\x2c\x01",
            b"XXs\xd4\xfe",
            b"XXI\x70\x11\x01\x00",
            b"XXi\x90\xee\xfe\xff",
            b"MCZ5M\0",
        ]
        .concat();
        assert_eq!(aux, &want[..]);
    }
}
