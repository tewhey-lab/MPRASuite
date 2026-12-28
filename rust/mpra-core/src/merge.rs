//! Merging of overlapping read pairs, base for base compatible with FLASH2 2.2.00 at its defaults
//! (both "innie" and "outie" overlaps, junk-read filter, quality-based consensus).
//!
//! The overlap with the lowest mismatch density wins; ties go to the lower mean quality at the
//! mismatches, then to the overlap tried first. Only the sequence is produced.

use anyhow::{bail, Result};

#[derive(Clone, Copy, Debug)]
pub struct MergeParams {
    pub min_overlap: usize,
    pub min_overlap_outie: usize,
    /// Overlaps longer than this are scored as if they had this length.
    pub max_overlap: usize,
    pub max_mismatch_density: f32,
    /// For fragments shorter than the reads, FLASH2 decides mismatches with the qualities of the wrong
    /// positions. Needed to reproduce its output.
    pub outie_quality_bug: bool,
}

impl MergeParams {
    /// FLASH2 with `-r read_length -f fragment_length -s fragment_sd -m min_overlap`, defaults otherwise.
    pub fn from_library(read_length: f64, fragment_length: f64, fragment_sd: f64, min_overlap: usize) -> Self {
        let max = (2.0 * read_length - fragment_length + 2.5 * fragment_sd) as usize;
        Self {
            min_overlap,
            min_overlap_outie: 35,
            max_overlap: max.max(min_overlap),
            max_mismatch_density: 0.25,
            outie_quality_bug: true,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Merge {
    Merged,
    NoOverlap,
    /// More than half of the bases have quality 2 or less.
    Junk,
}

const CANONICAL: [u8; 256] = {
    let mut t = [b'N'; 256];
    t[b'A' as usize] = b'A';
    t[b'C' as usize] = b'C';
    t[b'G' as usize] = b'G';
    t[b'T' as usize] = b'T';
    t[b'a' as usize] = b'A';
    t[b'c' as usize] = b'C';
    t[b'g' as usize] = b'G';
    t[b't' as usize] = b'T';
    t
};

pub fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        other => other,
    }
}

pub fn reverse_complement(seq: &mut [u8]) {
    seq.reverse();
    for b in seq {
        *b = complement(*b);
    }
}

#[derive(Default)]
struct Read {
    seq: Vec<u8>,
    qual: Vec<u8>, // starting at 0
}

impl Read {
    fn load(&mut self, seq: &[u8], qual: &[u8]) -> Result<()> {
        self.seq.clear();
        self.seq.extend(seq.iter().map(|&b| CANONICAL[b as usize]));
        self.qual.clear();
        self.qual.extend(qual.iter().map(|&q| q.wrapping_sub(33)));
        if qual.iter().any(|&q| q < 33) {
            bail!("quality string has a character below '!' (Phred+33 expected)");
        }
        Ok(())
    }
}

/// Mismatches between equally long slices, or `None` as soon as there are more than `limit`.
fn mismatches(a: &[u8], b: &[u8], limit: u32) -> Option<u32> {
    let mut n = 0u32;
    let (mut ca, mut cb) = (a.chunks_exact(32), b.chunks_exact(32));
    for (x, y) in (&mut ca).zip(&mut cb) {
        let x: &[u8; 32] = x.try_into().unwrap();
        let y: &[u8; 32] = y.try_into().unwrap();
        let mut k = 0u8;
        for i in 0..32 {
            k += (x[i] != y[i]) as u8;
        }
        n += k as u32;
        if n > limit {
            return None;
        }
    }
    n += ca.remainder().iter().zip(cb.remainder()).filter(|(x, y)| x != y).count() as u32;
    (n <= limit).then_some(n)
}

#[derive(Clone, Copy)]
struct Best {
    density: f32,
    quality: f32,
    start: usize,
    offset: usize,
    outie: bool,
}

/// Reusable buffers for merging pairs one after another.
pub struct Merger {
    params: MergeParams,
    r1: Read,
    r2: Read,
}

impl Merger {
    pub fn new(params: MergeParams) -> Self {
        Self { params, r1: Read::default(), r2: Read::default() }
    }

    /// Merge one pair as sequenced (read 2 not yet reverse-complemented) into `out`.
    pub fn merge(&mut self, s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8], out: &mut Vec<u8>) -> Result<Merge> {
        self.r1.load(s1, q1)?;
        self.r2.load(s2, q2)?;
        reverse_complement(&mut self.r2.seq);
        self.r2.qual.reverse();
        out.clear();
        if self.is_junk() {
            return Ok(Merge::Junk);
        }
        match self.best_overlap() {
            Some(b) => {
                self.consensus(b, out);
                Ok(Merge::Merged)
            }
            None => Ok(Merge::NoOverlap),
        }
    }

    fn is_junk(&self) -> bool {
        let (mut total, mut low) = (0u32, 0u32);
        for (&a, &b) in self.r1.qual.iter().zip(&self.r2.qual) {
            if a == 0 || b == 0 {
                break; // FLASH2 treats quality 0 as the end of the string
            }
            total += 2;
            low += (a <= 2) as u32 + (b <= 2) as u32;
        }
        f64::from(low) / f64::from(total) * 100.0 > 50.0
    }

    fn best_overlap(&self) -> Option<Best> {
        let p = &self.params;
        let has_n = self.r1.seq.contains(&b'N') || self.r2.seq.contains(&b'N');
        let mut best: Option<Best> = None;
        for outie in [false, true] {
            let (a, b) = if outie { (&self.r2, &self.r1) } else { (&self.r1, &self.r2) };
            let min_overlap = if outie { p.min_overlap_outie } else { p.min_overlap };
            let start = a.seq.len().saturating_sub(b.seq.len());
            // when `a` is the shorter read, first slide it along `b`
            let mut offset = if start == 0 { b.seq.len() - a.seq.len() } else { 0 };
            let end = (a.seq.len() + 1).saturating_sub(p.min_overlap);
            let mut i = start;
            while i < end {
                let n = a.seq.len() - i;
                let (sa, sb) = (&a.seq[i..], &b.seq[offset..offset + n]);
                let (qa, qb) = (&a.qual[i..], &b.qual[offset..offset + n]);
                let called =
                    if has_n { n - sa.iter().zip(sb).filter(|(x, y)| **x == b'N' || **y == b'N').count() } else { n };
                if called >= min_overlap {
                    let score_len = called.min(p.max_overlap) as f32;
                    let threshold = best.map_or(p.max_mismatch_density, |b| b.density);
                    let limit = (threshold * score_len) as u32 + 1;
                    let count = if has_n {
                        let differs = |(x, y): &(&u8, &u8)| x != y && **x != b'N' && **y != b'N';
                        Some(sa.iter().zip(sb).filter(differs).count() as u32)
                    } else {
                        mismatches(sa, sb, limit)
                    };
                    if let Some(count) = count {
                        let density = count as f32 / score_len;
                        if density <= threshold {
                            let sum: u32 = (0..n)
                                .filter(|&k| sa[k] != sb[k] && sa[k] != b'N' && sb[k] != b'N')
                                .map(|k| u32::from(qa[k].min(qb[k])))
                                .sum();
                            let quality = sum as f32 / score_len;
                            if best.is_none_or(|b| density < b.density || quality < b.quality) {
                                best = Some(Best { density, quality, start: i, offset, outie });
                            }
                        }
                    }
                }
                if offset > 0 {
                    offset -= 1;
                } else {
                    i += 1;
                }
            }
        }
        best
    }

    fn consensus(&self, best: Best, out: &mut Vec<u8>) {
        let Best { start, offset, outie, .. } = best;
        let (a, b) = if outie { (&self.r2, &self.r1) } else { (&self.r1, &self.r2) };
        let n = a.seq.len() - start;
        if !outie {
            // `a` sticks out on the left (or starts inside `b`), `b` sticks out on the right
            out.extend_from_slice(&a.seq[..start]);
            vote(&a.seq[start..], &a.qual[start..], &b.seq[offset..], &b.qual[offset..], n, out);
            out.extend_from_slice(&b.seq[offset + n..]);
        } else if offset == 0 {
            // only the overlap is kept
            let qual = if self.params.outie_quality_bug { &a.qual } else { &a.qual[start..] };
            vote(&a.seq[start..], qual, &b.seq, &b.qual, n, out);
        } else {
            out.extend_from_slice(&b.seq[..offset]);
            vote(&b.seq[offset..], &b.qual[offset..], &a.seq, &a.qual, n, out);
        }
    }
}

/// Consensus of `n` aligned bases: the better quality wins, equal quality goes to the second read
/// unless that is an uncalled base.
fn vote(s1: &[u8], q1: &[u8], s2: &[u8], q2: &[u8], n: usize, out: &mut Vec<u8>) {
    out.extend((0..n).map(|k| {
        let first = s1[k] == s2[k] || q1[k] > q2[k] || (q1[k] == q2[k] && s2[k] == b'N');
        if first {
            s1[k]
        } else {
            s2[k]
        }
    }));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mismatches_are_counted_up_to_the_limit() {
        for length in [5, 32, 40, 64, 100] {
            for wrong in 0..=length.min(40) {
                let a = vec![b'A'; length];
                let b: Vec<u8> = (0..length).map(|i| if i < wrong { b'C' } else { b'A' }).collect();
                for limit in [0, 3, 10, 31, 32, 33] {
                    let expected = (wrong <= limit).then_some(wrong as u32);
                    assert_eq!(mismatches(&a, &b, limit as u32), expected, "{wrong} of {length}, limit {limit}");
                }
            }
        }
    }

    fn rc(s: &str) -> Vec<u8> {
        let mut v = s.as_bytes().to_vec();
        reverse_complement(&mut v);
        v
    }

    fn merge(s1: &str, q1: &[u8], s2: &[u8], q2: &[u8]) -> (Merge, String) {
        let mut m = Merger::new(MergeParams::from_library(250.0, 274.0, 25.0, 10));
        let mut out = vec![];
        let r = m.merge(s1.as_bytes(), q1, s2, q2, &mut out).unwrap();
        (r, String::from_utf8(out).unwrap())
    }

    const FRAGMENT: &str = "ACGTTGCATCGGATCCATTGCAACCGGTTAACGTCTAGACCATGGCATTACGGATACCAGTTGACCTGA";

    #[test]
    fn recovers_a_fragment_from_overlapping_ends() {
        let (s1, s2) = (&FRAGMENT[..45], rc(&FRAGMENT[25..]));
        let (r, seq) = merge(s1, &[b'I'; 45], &s2, &vec![b'I'; s2.len()]);
        assert_eq!((r, seq.as_str()), (Merge::Merged, FRAGMENT));
    }

    #[test]
    fn the_better_base_wins_a_mismatch() {
        let mut s1 = FRAGMENT[..45].to_string();
        s1.replace_range(30..31, if &FRAGMENT[30..31] == "A" { "C" } else { "A" });
        let s2 = rc(&FRAGMENT[25..]);
        let mut q1 = vec![b'I'; 45];
        q1[30] = b'5';
        assert_eq!(merge(&s1, &q1, &s2, &vec![b'I'; s2.len()]).1, FRAGMENT);
        q1[30] = b'J';
        assert_eq!(merge(&s1, &q1, &s2, &vec![b'I'; s2.len()]).1.as_bytes()[..45], *s1.as_bytes());
    }

    #[test]
    fn a_fragment_shorter_than_the_reads_uses_the_right_qualities() {
        // 60-base fragment read to 70 bases from both ends, so both reads run into the adapters
        let (fragment, n) = (&FRAGMENT[..60], 70);
        let s1 = format!("{fragment}{}", "A".repeat(n - 60));
        let s2 = [rc(fragment), vec![b'C'; n - 60]].concat();
        // read 1 is right with good quality where read 2 is wrong with bad quality
        let mut s2_bad = s2.clone();
        s2_bad[60 - 1 - 40] = if s2[60 - 1 - 40] == b'A' { b'C' } else { b'A' };
        let mut q1 = vec![b'5'; n];
        let mut q2 = vec![b'I'; n];
        q2[60 - 1 - 40] = b'#';
        q1[40] = b':';
        let run = |bug| {
            let mut p = MergeParams::from_library(250.0, 274.0, 25.0, 10);
            p.outie_quality_bug = bug;
            let mut out = vec![];
            assert_eq!(Merger::new(p).merge(s1.as_bytes(), &q1, &s2_bad, &q2, &mut out).unwrap(), Merge::Merged);
            String::from_utf8(out).unwrap()
        };
        assert_eq!(run(false), fragment);
        assert_ne!(run(true), fragment);
    }

    #[test]
    fn junk_and_unrelated_pairs_are_not_merged() {
        let s2 = rc(&FRAGMENT[25..]);
        assert_eq!(merge(&FRAGMENT[..45], &[b'#'; 45], &s2, &vec![b'#'; s2.len()]).0, Merge::Junk);
        // read 2 is G/T only once reverse-complemented, so it matches nothing in read 1
        let (r, _) = merge(&"ACCA".repeat(12), &[b'I'; 48], "CAACCACC".repeat(6).as_bytes(), &[b'I'; 48]);
        assert_eq!(r, Merge::NoOverlap);
    }
}
