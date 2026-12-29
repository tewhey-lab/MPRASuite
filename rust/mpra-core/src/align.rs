//! Assigning oligo sequences to the reference with minimap2 2.17, and describing the alignment the
//! way the dictionary reports it (error, CIGAR, MD or cs tag, start and length on the reference).

use crate::collate::cmp_en_us;
use crate::fastq;
use crate::nearest::{Closest, Cost, Nearest, Scratch, Shape};
use ahash::RandomState;
use anyhow::{bail, Context, Result};
use hashbrown::HashMap;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::ffi::{c_char, c_int, c_void, CString};
use std::io::BufRead;
use std::path::Path;
use std::sync::atomic::{AtomicU64, AtomicU8, Ordering as Atomic};
use std::sync::{Arc, Mutex, Once};

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Tag {
    Md,
    Cs,
}

/// Oligo number of reads that did not align.
pub const UNMAPPED: u32 = u32::MAX;

/// Added to a group number, see [`Reference::group`], this stands for reads that fit several oligos
/// equally well.
pub const AMBIGUOUS: u32 = 1 << 31;

/// An imperfect alignment. Perfect ones carry no information beyond the oligo and are not stored.
#[derive(Debug, PartialEq, Eq)]
pub struct Alignment {
    /// (mismatches + indels + unmatched ends) / oligo length, in thousandths. An unmatched end is as long as the clipped end of the
    /// read or the end of the oligo that is not covered, whichever is longer.
    pub error: u16,
    /// the same without mismatches and uncovered bases; only used to order equal alignments
    gap_error: u16,
    mapq: u8,
    size: u32,
    start: u32,
    length: u32,
    pub cigar: Box<str>,
    pub tag: Box<str>,
    seq: Box<[u8]>,
}

impl Alignment {
    /// An error without a place in any one oligo.
    fn unplaced(error: u16) -> Self {
        let none = || Box::from("*");
        Self {
            error,
            gap_error: 0,
            mapq: 0,
            size: 0,
            start: 0,
            length: 0,
            cigar: none(),
            tag: none(),
            seq: Box::default(),
        }
    }

    pub fn position(&self) -> String {
        format!("{}:{}", self.start, self.length)
    }

    /// The part of the legacy alignment table's line that follows the oligo name.
    pub fn sort_text(&self, pass: bool) -> Vec<u8> {
        let verdict = if pass { "PASS" } else { "FAIL" };
        let mut v = format!("{}\t{}\t{}\t{}\t", self.mapq, self.size, self.cigar, Thousandths(self.error)).into_bytes();
        v.extend_from_slice(&self.seq);
        v.extend_from_slice(
            format!("\t{verdict}\t{}\t{}\t{}", Thousandths(self.gap_error), self.tag, self.position()).as_bytes(),
        );
        v
    }

    /// Order in which the legacy sort put two alignments of one barcode to one oligo.
    pub fn legacy_order(&self, other: &Self, pass: bool) -> Ordering {
        cmp_en_us(&self.sort_text(pass), &other.sort_text(pass))
    }
}

/// Prints like C's `%.3f`.
pub struct Thousandths(pub u16);

impl std::fmt::Display for Thousandths {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}.{:03}", self.0 / 1000, self.0 % 1000)
    }
}

/// `a / b` in double precision, rounded to thousandths as C's `%.3f` rounds it (exactly, ties to even).
/// Saturates at `u16::MAX` (65.535) for ratios >= 65.535 or when `b == 0`.
pub fn thousandths(a: u32, b: u32) -> u16 {
    if a == 0 {
        return 0;
    }
    if b == 0 {
        return u16::MAX;
    }
    let x = f64::from(a) / f64::from(b);
    if x >= f64::from(u16::MAX) / 1000.0 {
        return u16::MAX;
    }
    let bits = x.to_bits();
    let exponent = ((bits >> 52) & 0x7ff) as i32 - 1075;
    let scaled = u128::from((bits & ((1 << 52) - 1)) | (1 << 52)) * 1000;
    let shift = -exponent as u32; // x < 65.535 so shift is in 46..=84
    let (floor, rest, half) = (scaled >> shift, scaled & ((1 << shift) - 1), 1u128 << (shift - 1));
    let rounded = floor + u128::from(rest > half || (rest == half && floor & 1 == 1));
    rounded.min(u128::from(u16::MAX)) as u16
}

/// The option `x`, a fraction, in thousandths. Errors are compared after rounding to three decimals, as printed.
pub fn in_thousandths(name: &str, x: f64) -> Result<u16> {
    if !(0.0..=1.0).contains(&x) {
        bail!("{name} must be between 0 and 1, not {x}");
    }
    Ok((0..=1000u16).rev().find(|&t| f64::from(t) / 1000.0 <= x).unwrap_or(0))
}

/// The smallest number of substituted, inserted and deleted bases that turn `a` into `b`.
fn differences(a: &[u8], b: &[u8]) -> usize {
    let mut row: Vec<usize> = (0..=b.len()).collect();
    for (i, x) in a.iter().enumerate() {
        let mut diagonal = std::mem::replace(&mut row[0], i + 1);
        for (j, y) in b.iter().enumerate() {
            let least = (diagonal + usize::from(x != y)).min(1 + row[j].min(row[j + 1]));
            diagonal = std::mem::replace(&mut row[j + 1], least);
        }
    }
    row[b.len()]
}

pub struct Oligo {
    pub name: String,
    pub seq: Vec<u8>,
}

/// Read the reference FASTA. Names end at the first blank, as minimap2 reads them.
pub fn read_reference(path: &Path) -> Result<Vec<Oligo>> {
    let mut oligos: Vec<Oligo> = vec![];
    for (n, line) in fastq::open_text(path)?.split(b'\n').enumerate() {
        let line = line.with_context(|| format!("cannot read {}", path.display()))?;
        let line = line.trim_ascii_end();
        if let Some(head) = line.strip_prefix(b">") {
            let name = head.split(u8::is_ascii_whitespace).next().unwrap_or_default();
            if name.is_empty() {
                bail!("{}, line {}: sequence without a name", path.display(), n + 1);
            }
            let name = String::from_utf8(name.to_vec())
                .with_context(|| format!("{}, line {}: name is not plain text", path.display(), n + 1))?;
            if name.contains(',') {
                bail!("{}: the name {name} contains a comma, which separates names in the dictionary", path.display());
            }
            oligos.push(Oligo { name, seq: vec![] });
        } else if !line.is_empty() {
            let Some(o) = oligos.last_mut() else {
                bail!("{} is not a FASTA file", path.display());
            };
            o.seq.extend(line.iter().map(u8::to_ascii_uppercase));
        }
    }
    if oligos.is_empty() {
        bail!("{} contains no sequences", path.display());
    }
    let mut names = hashbrown::HashSet::with_capacity(oligos.len());
    for o in &oligos {
        if o.seq.is_empty() {
            bail!("{}: {} has no sequence", path.display(), o.name);
        }
        if let Some(b) = o.seq.iter().find(|b| !b.is_ascii_alphabetic()) {
            bail!("{}: {} contains {:?}", path.display(), o.name, *b as char);
        }
        if !names.insert(o.name.as_str()) {
            bail!("{}: the name {} occurs more than once", path.display(), o.name);
        }
    }
    drop(names);
    Ok(oligos)
}

/// Give oligos of identical sequence one entry with a combined name, `(A;B)`. Their reads cannot be
/// told apart; the model step writes the result of a combined entry under each of its names. Letters that no
/// read can match, such as R for "A or G", become N.
pub fn combine_duplicates(mut oligos: Vec<Oligo>) -> Vec<Oligo> {
    for base in oligos.iter_mut().flat_map(|o| &mut o.seq) {
        *base = match *base {
            b'A' | b'C' | b'G' | b'T' => *base,
            b'U' => b'T',
            _ => b'N',
        };
    }
    let mut place: HashMap<Vec<u8>, usize> = HashMap::with_capacity(oligos.len());
    let mut names: Vec<Vec<String>> = vec![];
    let mut kept: Vec<Oligo> = vec![];
    for o in oligos {
        match place.get(&o.seq) {
            Some(&i) => names[i].push(o.name),
            None => {
                place.insert(o.seq.clone(), kept.len());
                names.push(vec![]);
                kept.push(o);
            }
        }
    }
    let members = |name: &str| name.strip_prefix('(').and_then(|n| n.strip_suffix(')')).unwrap_or(name).to_string();
    for (o, others) in kept.iter_mut().zip(names).filter(|(_, n)| !n.is_empty()) {
        let all: Vec<String> = std::iter::once(&o.name).chain(&others).map(|n| members(n)).collect();
        o.name = format!("({})", all.join(";"));
    }
    kept
}

#[repr(C)]
#[derive(Clone, Copy, Default)]
struct Hit {
    rid: i32,
    rs: i32,
    re: i32,
    qs: i32,
    qe: i32,
    mapq: i32,
    dp_max: i32,
    primary: i32,
    n_cigar: u32,
    cigar_off: u32,
}

/// One of several chains that score best, see csrc/mpra_mm2.c.
#[repr(C)]
#[derive(Clone, Copy, Default)]
struct Tie {
    key: u64,
    n_seeds: u32,
    rid: i32,
}

extern "C" {
    fn mpra_mm2_index(n: c_int, seq: *const *const c_char, name: *const *const c_char) -> *mut c_void;
    fn mpra_mm2_mapopt_new(index: *const c_void, least_occ: c_int) -> *mut c_void;
    fn mpra_mm2_map(
        index: *const c_void, opt: *const c_void, buf: *mut c_void, qlen: c_int, seq: *const c_char, name_hash: u32,
        best_n: c_int, least_score: c_int, hits: *mut Hit, max_hits: c_int, cigar: *mut u32, max_cigar: c_int,
        name_dependent: *mut c_int, n_tied: *mut c_int, ties: *mut Tie, max_ties: c_int, n_ties: *mut c_int,
    ) -> c_int;
    fn mpra_mm2_init();
    fn mpra_mm2_name_hash(opt: *const c_void, qname: *const c_char, qlen: c_int) -> u32;
    fn mpra_mm2_rank(tie: *const Tie, name_hash: u32) -> u32;
    fn mm_idx_destroy(index: *mut c_void);
    fn mm_tbuf_init() -> *mut c_void;
    fn mm_tbuf_destroy(buf: *mut c_void);
}

/// How reads are assigned to oligos.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Aligner {
    /// Exactly what `minimap2` 2.17 reports for each read, including its use of the read name to
    /// choose between equally good candidates.
    Legacy,
    /// Exact sequence first; otherwise the closest oligo among the minimap2 candidates
    /// and their near-identical relatives. A read that fits several oligos equally well is ambiguous.
    ExactFirst,
}

/// Where a read belongs. `None` instead of an alignment means a perfect full-length match.
pub type Placement = (u32, Option<Arc<Alignment>>);

#[derive(Clone)]
enum Cached {
    Placed(Placement),
    /// The alignment is settled but its mapping quality depends on whether the read's name ranks the
    /// chain it came from first among equals.
    RankedPlaced {
        oligo: u32,
        first: Arc<Alignment>,
        other: Arc<Alignment>,
        ties: Arc<[Tie]>,
    },
    /// must be aligned read by read
    NameDependent,
}

const CACHE_SHARDS: usize = 1024;
// states of `Reference::settled`
const UNKNOWN: u8 = 0;
const NEEDS_ALIGNMENT: u8 = 1;
const SETTLED: u8 = 2;
/// Alignments minimap2 works out per read, besides the best, when only representatives are indexed. If there are
/// more to consider, all are tried, but only for reads that may belong somewhere.
const CANDIDATES: c_int = 20;

/// Placements by packed sequence.
type Cache = HashMap<Box<[u8]>, Cached, RandomState>;

pub struct Reference {
    pub oligos: Vec<Oligo>,
    tag: Tag,
    index: *mut c_void,
    options: *mut c_void,
    /// oligo number of each indexed sequence
    indexed: Vec<u32>,
    exact: HashMap<Vec<u8>, u32, RandomState>,
    /// whether the perfect reads of each oligo need an alignment, see [`Reference::is_settled`]
    settled: Vec<AtomicU8>,
    /// not in legacy mode
    nearest: Option<Nearest>,
    /// The errors of the old scripts: a chimeric read counted once for each oligo that a part of it comes from, and not only
    /// for the best part; wrong bases at the ends of a read counted twice.
    pub reproduce_errors: bool,
    max_error: u16,
    cache: Vec<Mutex<Cache>>,
    cache_limit: usize,
    hasher: RandomState,
    pub counters: Counters,
}

#[derive(Default)]
pub struct Counters {
    pub exact: AtomicU64,
    pub cached: AtomicU64,
    pub aligned: AtomicU64,
}

// The index and options are written once, before any thread uses them.
unsafe impl Send for Reference {}
unsafe impl Sync for Reference {}

impl Drop for Reference {
    fn drop(&mut self) {
        // tens of millions of small allocations: one thread would need a minute
        std::mem::take(&mut self.cache).into_par_iter().for_each(drop);
        unsafe {
            mm_idx_destroy(self.index);
            libc::free(self.options);
        }
    }
}

/// Per-thread alignment state.
pub struct Worker {
    buf: *mut c_void,
    hits: Vec<Hit>,
    cigar: Vec<u32>,
    ties: Vec<Tie>,
    text: Vec<u8>,
    found: Vec<u32>,
    scratch: Scratch,
}

impl Default for Worker {
    fn default() -> Self {
        let buf = unsafe { mm_tbuf_init() };
        Self {
            buf,
            hits: vec![Hit::default(); 64],
            cigar: vec![0; 8192],
            ties: vec![Tie::default(); 16],
            text: vec![],
            found: vec![],
            scratch: Scratch::default(),
        }
    }
}

impl Drop for Worker {
    fn drop(&mut self) {
        unsafe { mm_tbuf_destroy(self.buf) }
    }
}

struct Mapping {
    n: usize,
    /// another read name could give another alignment
    name_dependent: bool,
    /// there are more candidates than were asked for
    incomplete: bool,
    /// number of best-scoring chains in `Worker::ties`
    ties: usize,
}

/// Does the chain on `rid` come first among the tied chains for this name?
fn ranks_first(ties: &[Tie], rid: u32, name_hash: u32) -> bool {
    let top = ties.iter().max_by_key(|t| unsafe { mpra_mm2_rank(*t, name_hash) });
    top.is_some_and(|t| t.rid as u32 == rid)
}

fn pack(seq: &[u8]) -> Option<Box<[u8]>> {
    let mut v = Vec::with_capacity(seq.len() / 4 + 2);
    v.push((seq.len() % 4) as u8);
    for chunk in seq.chunks(4) {
        let mut x = 0u8;
        for &b in chunk {
            x = x << 2
                | match b {
                    b'A' => 0,
                    b'C' => 1,
                    b'G' => 2,
                    b'T' => 3,
                    _ => return None,
                };
        }
        v.push(x);
    }
    Some(v.into_boxed_slice())
}

impl Reference {
    /// `max_error`, in thousandths, matters only without [`Aligner::Legacy`], which also needs all
    /// sequences to be different.
    pub fn new(oligos: Vec<Oligo>, tag: Tag, aligner: Aligner, max_error: u16, cache_limit: usize) -> Result<Self> {
        let hasher = RandomState::with_seeds(1, 2, 3, 4);
        let nearest = (aligner == Aligner::ExactFirst).then(|| Nearest::new(&oligos));
        // a sequence shared by all relatives must not count as repetitive
        let (indexed, least_occ) = match &nearest {
            Some(n) => (n.representatives(), 2 * n.most_related() as c_int),
            None => ((0..oligos.len() as u32).collect(), 0),
        };
        let text = |v: &[u8]| CString::new(v).context("NUL byte in the reference");
        let chosen = || indexed.iter().map(|&i| &oligos[i as usize]);
        let seqs = chosen().map(|o| text(&o.seq)).collect::<Result<Vec<_>>>()?;
        let names = chosen().map(|o| text(o.name.as_bytes())).collect::<Result<Vec<_>>>()?;
        let (sp, np): (Vec<_>, Vec<_>) = seqs.iter().zip(&names).map(|(s, n)| (s.as_ptr(), n.as_ptr())).unzip();
        static MM2_INIT: Once = Once::new();
        MM2_INIT.call_once(|| unsafe { mpra_mm2_init() });
        let index = unsafe { mpra_mm2_index(indexed.len() as c_int, sp.as_ptr(), np.as_ptr()) };
        if index.is_null() {
            bail!("minimap2 could not index the reference");
        }
        let options = unsafe { mpra_mm2_mapopt_new(index, least_occ) };
        if options.is_null() {
            unsafe { mm_idx_destroy(index) };
            bail!("minimap2 could not allocate mapping options");
        }
        let mut exact = HashMap::with_capacity_and_hasher(oligos.len(), hasher.clone());
        let mut duplicated = vec![false; oligos.len()];
        for (i, o) in oligos.iter().enumerate() {
            if let Some(first) = exact.insert(o.seq.clone(), i as u32) {
                duplicated[first as usize] = true;
                duplicated[i] = true;
            }
        }
        let cache = (0..CACHE_SHARDS).map(|_| Mutex::new(HashMap::with_hasher(hasher.clone()))).collect();
        let first_guess = |&duplicated: &bool| match aligner {
            _ if duplicated => NEEDS_ALIGNMENT,
            Aligner::ExactFirst => SETTLED,
            Aligner::Legacy => UNKNOWN,
        };
        Ok(Self {
            settled: duplicated.iter().map(|d| AtomicU8::new(first_guess(d))).collect(),
            nearest,
            reproduce_errors: false,
            max_error,
            oligos,
            tag,
            index,
            options,
            indexed,
            exact,
            cache,
            hasher,
            cache_limit: if cache_limit == 0 { 0 } else { cache_limit.div_ceil(CACHE_SHARDS) },
            counters: Counters::default(),
        })
    }

    /// Is a read that equals this oligo placed there, whatever its name? minimap2 has the last word, when the first
    /// such read comes.
    fn is_settled(&self, w: &mut Worker, oligo: u32) -> bool {
        let state = &self.settled[oligo as usize];
        if state.load(Atomic::Relaxed) == UNKNOWN {
            let seq = &self.oligos[oligo as usize].seq;
            let m = self.map(w, seq, 0, 0, 0);
            let settled = !m.name_dependent && m.n == 1 && {
                let (found, alignment) = self.describe(w.hits[0], &w.cigar, seq);
                found == oligo && alignment.is_none()
            };
            state.store(if settled { SETTLED } else { NEEDS_ALIGNMENT }, Atomic::Relaxed);
        }
        state.load(Atomic::Relaxed) == SETTLED
    }

    /// Run minimap2 for a read whose name has this hash (it matters only for ties).
    /// `candidates`: the number of alignments to report besides the best, of oligos that share at least `shared`
    /// bases with the read; 0 for those that legacy output shows.
    fn map(&self, w: &mut Worker, seq: &[u8], name_hash: u32, candidates: c_int, shared: usize) -> Mapping {
        w.text.clear();
        w.text.extend_from_slice(seq);
        w.text.push(0);
        let (mut dependent, mut tied, mut ties) = (0, 0, 0);
        loop {
            let n = unsafe {
                mpra_mm2_map(
                    self.index,
                    self.options,
                    w.buf,
                    seq.len() as c_int,
                    w.text.as_ptr() as *const c_char,
                    name_hash,
                    candidates,
                    shared as c_int,
                    w.hits.as_mut_ptr(),
                    w.hits.len() as c_int,
                    w.cigar.as_mut_ptr(),
                    w.cigar.len() as c_int,
                    &mut dependent,
                    &mut tied,
                    w.ties.as_mut_ptr(),
                    w.ties.len() as c_int,
                    &mut ties,
                )
            };
            if n >= 0 {
                // more than one reported alignment: which partial hits are reported can hang on ties too
                let name_dependent = dependent != 0 || n > 1;
                let ties = (ties as usize).min(w.ties.len());
                return Mapping { n: n as usize, name_dependent, incomplete: dependent & 2 != 0, ties };
            }
            w.hits.resize(w.hits.len() * 2, Hit::default());
            w.cigar.resize(w.cigar.len() * 2, 0);
        }
    }

    fn name_hash(&self, w: &mut Worker, name: &[u8], length: usize) -> u32 {
        w.text.clear();
        w.text.extend_from_slice(name);
        w.text.push(0);
        unsafe { mpra_mm2_name_hash(self.options, w.text.as_ptr() as *const c_char, length as c_int) }
    }

    /// Turn a hit into a placement, computing error and tag from the CIGAR.
    fn describe(&self, h: Hit, cigar: &[u32], query: &[u8]) -> Placement {
        let ops = &cigar[h.cigar_off as usize..(h.cigar_off + h.n_cigar) as usize];
        self.describe_ops(
            self.indexed[h.rid as usize],
            h.rs as usize,
            h.qs as usize,
            h.qe as usize,
            h.mapq as u8,
            ops,
            query,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn describe_ops(
        &self, oligo: u32, start: usize, qs: usize, qe: usize, mapq: u8, ops: &[u32], query: &[u8],
    ) -> Placement {
        use std::fmt::Write;
        let target = &self.oligos[oligo as usize].seq;
        let size = target.len();
        let (clip5, clip3) = (qs, query.len() - qe);
        let (mut substituted, mut gaps, mut covered) = (0, clip5 + clip3, 0);
        let mut text = String::new();
        let mut tag = String::new();
        if clip5 > 0 {
            let _ = write!(text, "{clip5}S");
        }
        let (mut q, mut t, mut run) = (qs, start, 0);
        let lower = |b: u8| if b"ACGT".contains(&b) { b.to_ascii_lowercase() as char } else { 'n' };
        let upper = |b: u8| if b"ACGT".contains(&b) { b as char } else { 'N' };
        for &op in ops {
            let (code, len) = (op & 0xf, (op >> 4) as usize);
            let _ = write!(text, "{len}{}", b"MIDNSHP=XB"[code as usize] as char);
            match code {
                0 | 7 | 8 => {
                    if code == 8 {
                        substituted += len;
                    }
                    covered += len;
                    for k in 0..len {
                        let (x, y) = (upper(query[q + k]), upper(target[t + k]));
                        if x == y {
                            run += 1;
                        } else if self.tag == Tag::Md {
                            let _ = write!(tag, "{run}{y}");
                            run = 0;
                        } else {
                            if run > 0 {
                                let _ = write!(tag, ":{run}");
                            }
                            let _ = write!(tag, "*{}{}", lower(target[t + k]), lower(query[q + k]));
                            run = 0;
                        }
                    }
                    if self.tag == Tag::Cs && run > 0 {
                        let _ = write!(tag, ":{run}");
                        run = 0;
                    }
                    (q, t) = (q + len, t + len);
                }
                1 => {
                    gaps += len;
                    if self.tag == Tag::Cs {
                        tag.push('+');
                        tag.extend(query[q..q + len].iter().map(|&b| lower(b)));
                    }
                    q += len;
                }
                2 => {
                    gaps += len;
                    covered += len;
                    if self.tag == Tag::Md {
                        let _ = write!(tag, "{run}^");
                        tag.extend(target[t..t + len].iter().map(|&b| upper(b)));
                        run = 0;
                    } else {
                        tag.push('-');
                        tag.extend(target[t..t + len].iter().map(|&b| lower(b)));
                    }
                    t += len;
                }
                _ => unreachable!("minimap2 without splicing only emits I, D, = and X"),
            }
        }
        if self.tag == Tag::Md && run > 0 {
            let _ = write!(tag, "{run}");
        }
        if clip3 > 0 {
            let _ = write!(text, "{clip3}S");
        }
        // error: what is clipped from the read was counted once more as oligo that is not covered
        let same = if self.reproduce_errors { 0 } else { clip5.min(start) + clip3.min(size - t) };
        let errors = gaps + substituted + (size - covered) - same;
        if errors == 0 {
            return (oligo, None);
        }
        let alignment = Alignment {
            error: thousandths(errors as u32, size as u32),
            gap_error: thousandths(gaps as u32, size as u32),
            mapq,
            size: size as u32,
            start: start as u32 + 1,
            length: covered as u32,
            cigar: text.into(),
            tag: tag.into(),
            seq: query.into(),
        };
        (oligo, Some(Arc::new(alignment)))
    }

    /// CIGAR, tag and position of a perfect match.
    pub fn perfect(&self, oligo: u32) -> (String, String, String) {
        let n = self.oligos[oligo as usize].seq.len();
        let tag = if self.tag == Tag::Md { n.to_string() } else { format!(":{n}") };
        (format!("{n}="), tag, format!("1:{n}"))
    }

    /// Which locus the oligo is from, if reads can be ambiguous.
    pub fn group(&self, oligo: u32) -> Option<u32> {
        self.nearest.as_ref().map(|n| match oligo {
            UNMAPPED => UNMAPPED,
            o if o & AMBIGUOUS != 0 => o ^ AMBIGUOUS,
            o => n.group(o),
        })
    }

    /// Does the description of an alignment say everything about the sequence?
    pub fn shows_every_base(&self) -> bool {
        self.tag == Tag::Cs
    }

    /// Do the two oligos differ in at most so many thousandths of their bases? What is no oligo is similar to nothing.
    pub fn are_similar(&self, a: u32, b: u32, within: u16) -> bool {
        match (self.oligos.get(a as usize), self.oligos.get(b as usize)) {
            (Some(a), Some(b)) => {
                let longer = a.seq.len().max(b.seq.len());
                thousandths(differences(&a.seq, &b.seq) as u32, longer as u32) <= within
            }
            _ => false,
        }
    }

    pub fn name(&self, oligo: u32) -> &str {
        self.oligos.get(oligo as usize).map_or("*", |o| &o.name)
    }

    /// CIGAR, tag and position as shown in the dictionary.
    pub fn describe_text(&self, oligo: u32, a: &Option<Arc<Alignment>>) -> (String, String, String) {
        match a {
            Some(a) if a.length == 0 => ("*".into(), "*".into(), "NA".into()),
            Some(a) => (a.cigar.to_string(), a.tag.to_string(), a.position()),
            None if (oligo as usize) < self.oligos.len() => self.perfect(oligo),
            None => ("*".into(), "*".into(), "NA".into()),
        }
    }

    /// The placement written out in full, so that it can be shown for another oligo.
    pub fn detached(&self, oligo: u32, a: &Option<Arc<Alignment>>) -> Arc<Alignment> {
        if let Some(a) = a {
            return a.clone();
        }
        let known = (oligo as usize) < self.oligos.len();
        let (cigar, tag, _) = self.describe_text(oligo, a);
        let length = if known { self.oligos[oligo as usize].seq.len() as u32 } else { 0 };
        Arc::new(Alignment {
            error: if known { 0 } else { 1000 },
            gap_error: 0,
            mapq: 0,
            size: length,
            start: 1,
            length,
            cigar: cigar.into(),
            tag: tag.into(),
            seq: Box::default(),
        })
    }

    /// [`Alignment::sort_text`] for a perfect match, which needs its mapping quality.
    pub fn perfect_sort_text(&self, w: &mut Worker, oligo: u32) -> Vec<u8> {
        let seq = &self.oligos[oligo as usize].seq;
        self.map(w, seq, 0, 0, 0);
        let (cigar, tag, position) = self.perfect(oligo);
        let mut v = format!("{}\t{}\t{cigar}\t0.000\t", w.hits[0].mapq, seq.len()).into_bytes();
        v.extend_from_slice(seq);
        v.extend_from_slice(format!("\tPASS\t0.000\t{tag}\t{position}").as_bytes());
        v
    }

    /// Place one oligo sequence. `emit` is called once, with an oligo, [`UNMAPPED`], or [`AMBIGUOUS`]
    /// plus a group number if several oligos fit equally well. Legacy alignments never report ambiguity,
    /// but can give several placements for a chimeric read, see [`Reference::reproduce_errors`].
    pub fn place(&self, w: &mut Worker, seq: &[u8], name: &[u8], mut emit: impl FnMut(Placement)) {
        if let Some(&oligo) = self.exact.get(seq) {
            if self.is_settled(w, oligo) {
                self.counters.exact.fetch_add(1, Atomic::Relaxed);
                emit((oligo, None));
                return;
            }
        }
        let key = pack(seq);
        let shard = key.as_ref().map(|k| &self.cache[self.hasher.hash_one(k) as usize >> 7 & (CACHE_SHARDS - 1)]);
        let known = shard.and_then(|s| s.lock().unwrap().get(key.as_ref().unwrap()).cloned());
        let result = match known {
            Some(c) => {
                if !matches!(c, Cached::NameDependent) {
                    self.counters.cached.fetch_add(1, Atomic::Relaxed);
                }
                c
            }
            None => {
                self.counters.aligned.fetch_add(1, Atomic::Relaxed);
                let c = self.resolve(w, seq);
                if let (Some(s), Some(k)) = (shard, key) {
                    let mut map = s.lock().unwrap();
                    if map.len() < self.cache_limit {
                        map.insert(k, c.clone());
                    }
                }
                c
            }
        };
        match result {
            Cached::Placed(p) => emit(p),
            Cached::RankedPlaced { oligo, first, other, ties } => {
                let hash = self.name_hash(w, name, seq.len());
                emit((oligo, Some(if ranks_first(&ties, oligo, hash) { first } else { other })));
            }
            Cached::NameDependent => {
                self.counters.aligned.fetch_add(1, Atomic::Relaxed);
                let hash = self.name_hash(w, name, seq.len());
                let m = self.map(w, seq, hash, 0, 0);
                if m.n == 0 {
                    emit((UNMAPPED, None));
                }
                for i in 0..if self.reproduce_errors { m.n } else { m.n.min(1) } {
                    emit(self.describe(w.hits[i], &w.cigar, seq));
                }
            }
        }
    }

    /// The placement of a sequence as far as it is independent of the read name.
    fn resolve(&self, w: &mut Worker, seq: &[u8]) -> Cached {
        if let Some(nearest) = &self.nearest {
            return Cached::Placed(self.resolve_best(w, seq, nearest));
        }
        let m = self.map(w, seq, 0, 0, 0);
        if m.name_dependent {
            Cached::NameDependent
        } else if m.n == 0 {
            Cached::Placed((UNMAPPED, None))
        } else {
            self.resolve_rank(w, seq, m.ties)
        }
    }

    /// The closest oligo, or ambiguous if there are several.
    fn resolve_best(&self, w: &mut Worker, seq: &[u8], nearest: &Nearest) -> Placement {
        // One substitution is the least a sequence without an exact match can have.
        let mut closest = Closest::default();
        let mut shapes = vec![(Shape::end_to_end(seq.len(), seq.len()), seq.len())];
        nearest.one_off(&self.oligos, seq, &mut w.found);
        for &oligo in &w.found {
            closest.offer(Cost::substitutions(1), oligo, 0);
        }
        // an allele of another length may fit with one gap, just as well
        if w.found.is_empty() || (w.found.len() == 1 && nearest.has_gapped(w.found[0])) {
            let limit = |size: usize| (size * self.max_error as usize).div_ceil(1000);
            // an acceptable match shares far more than a fifth of the read; thousands of random ones do not
            for (candidates, shared) in [(CANDIDATES, 0), (c_int::MAX, seq.len() / 5)] {
                let m = self.map(w, seq, 0, candidates, shared);
                for hit in &w.hits[..m.n] {
                    let path = &w.cigar[hit.cigar_off as usize..(hit.cigar_off + hit.n_cigar) as usize];
                    let shape = Shape::new(path, hit.qs as usize, hit.rs as usize);
                    let size = self.oligos[self.indexed[hit.rid as usize] as usize].seq.len();
                    let unaligned = Cost::unaligned(hit.qs as usize, hit.rs as usize)
                        + Cost::unaligned(seq.len() - hit.qe as usize, size - hit.re as usize);
                    // Members of the family have the same length, but the best gaps can differ between them: try
                    // each with the gaps found, wherever they fit best, and with a single one for the whole oligo.
                    let whole = Shape::end_to_end(seq.len(), size);
                    let clipped = (shape, hit.qe as usize, unaligned);
                    for (shape, end, unaligned) in [clipped, (whole, seq.len(), Cost::gap(0))] {
                        let fixed = shape.gap_cost() + unaligned;
                        let (family, number, limit) = (hit.rid as usize, shapes.len(), limit(size));
                        let (closest, scratch) = (&mut closest, &mut w.scratch);
                        nearest.offer(family, &self.oligos, seq, &shape, fixed, limit, number, closest, scratch);
                        shapes.push((shape, end));
                    }
                }
                if !m.incomplete || closest.cost.errors as usize > 2 * limit(seq.len()) {
                    break;
                }
            }
        }
        let Some(&(oligo, k)) = closest.oligos.first() else {
            return (UNMAPPED, None);
        };
        let target = &self.oligos[oligo as usize].seq;
        if !closest.is_unique() {
            let error = thousandths(closest.cost.errors, target.len() as u32);
            return (AMBIGUOUS | nearest.group(oligo), Some(Arc::new(Alignment::unplaced(error))));
        }
        // The likeliest alignment is not always the one with the fewest wrong bases: six inserted bases and six missing ones at the
        // end may stand for five substitutions. This matters if the match is good enough only without gaps.
        let whole = Shape::end_to_end(seq.len(), target.len());
        let errors = whole.gap_cost().errors + whole.fit(seq, target, &mut w.scratch.opened) as u32;
        let better = errors < closest.cost.errors && thousandths(errors, target.len() as u32) <= self.max_error;
        let (shape, end) = if better { &(whole, seq.len()) } else { &shapes[k] };
        shape.fit(seq, target, &mut w.scratch.opened);
        let ops = shape.trace(seq, target, &w.scratch.opened);
        self.describe_ops(oligo, shape.start, shape.qs, *end, 0, &ops, seq)
    }

    fn resolve_rank(&self, w: &mut Worker, seq: &[u8], n_ties: usize) -> Cached {
        let (oligo, alignment) = self.describe(w.hits[0], &w.cigar, seq);
        let ties = w.ties[..n_ties].to_vec();
        let on_oligo = ties.iter().filter(|t| t.rid as u32 == oligo).count();
        let Some(seen) = alignment.clone().filter(|_| n_ties > 1 && on_oligo > 0) else {
            return Cached::Placed((oligo, alignment));
        };
        if on_oligo > 1 {
            return Cached::NameDependent;
        }
        // align once more with a name that ranks the chains the other way
        let was_first = ranks_first(&ties, oligo, 0);
        let Some(hash) = (1..1000).find(|&h| ranks_first(&ties, oligo, h) != was_first) else {
            return Cached::NameDependent;
        };
        let m = self.map(w, seq, hash, 0, 0);
        if m.name_dependent || m.n != 1 {
            return Cached::NameDependent;
        }
        let (swapped_oligo, swapped) = self.describe(w.hits[0], &w.cigar, seq);
        let Some(swapped) = swapped.filter(|_| swapped_oligo == oligo) else {
            return Cached::NameDependent;
        };
        if swapped == seen {
            return Cached::Placed((oligo, Some(seen)));
        }
        let (first, other) = if was_first { (seen, swapped) } else { (swapped, seen) };
        Cached::RankedPlaced { oligo, first, other, ties: ties.into() }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pseudo-random sequence, different for every seed.
    fn sequence(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            b"ACGT"[(x >> 40) as usize & 3]
        };
        (0..n).map(|_| next()).collect()
    }

    fn substitute(seq: &[u8], at: usize) -> Vec<u8> {
        let mut s = seq.to_vec();
        s[at] = if s[at] == b'A' { b'C' } else { b'A' };
        s
    }

    /// One parent with every single-base variant, as in a saturation-mutagenesis library, plus others.
    fn saturation_library() -> Vec<Oligo> {
        let parent = sequence(7, 200);
        let mut oligos = vec![Oligo { name: "parent".into(), seq: parent.clone() }];
        for i in 0..200 {
            for b in b"ACGT".iter().filter(|&&b| b != parent[i]) {
                let mut seq = parent.clone();
                seq[i] = *b;
                oligos.push(Oligo { name: format!("parent:m{i}{}", *b as char), seq });
            }
        }
        oligos.extend((100..140).map(|k| Oligo { name: format!("other{k}"), seq: sequence(k, 200) }));
        oligos
    }

    fn place(r: &Reference, seq: &[u8]) -> Option<Vec<(String, String)>> {
        let mut out = Some(vec![]);
        r.place(&mut Worker::default(), seq, b"read", |(o, a)| match o {
            UNMAPPED | 0..AMBIGUOUS => {
                out.as_mut().unwrap().push((r.name(o).to_string(), r.describe_text(o, &a).0));
            }
            _ => out = None,
        });
        out
    }

    #[test]
    fn exact_first_finds_the_right_variant_or_admits_a_tie() {
        let r = Reference::new(saturation_library(), Tag::Cs, Aligner::ExactFirst, 50, 1000).unwrap();
        for i in [0, 1, 99, 300, 599, 600, 620] {
            let o = &r.oligos[i];
            assert_eq!(place(&r, &o.seq), Some(vec![(o.name.clone(), "200=".into())]));
        }
        // variant + another error = two variants, equally far from both
        assert_eq!(place(&r, &substitute(&r.oligos[30].seq, 150)), None);
        // two extra errors in an unrelated oligo
        let read = substitute(&substitute(&r.oligos[610].seq, 40), 120);
        assert_eq!(place(&r, &read), Some(vec![(r.name(610).into(), "40=1X79=1X79=".into())]));
        // a deletion in a variant: only that variant fits without a further mismatch
        let mut read = r.oligos[30].seq.clone();
        read.drain(140..142);
        let placed = place(&r, &read).expect("not ambiguous");
        assert_eq!(placed[0].0, r.name(30));
        assert!(placed[0].1.contains("2D") && !placed[0].1.contains('X'), "{placed:?}");
        assert_eq!(place(&r, &sequence(9999, 200)).unwrap()[0].0, "*");
    }

    /// Error and CIGAR of a read whose bases from `from` on, or up to it, are all wrong.
    fn wrong_end(aligner: Aligner, reproduce_errors: bool, wrong: std::ops::Range<usize>) -> (u16, String) {
        let oligo = sequence(5, 200);
        let library =
            vec![Oligo { name: "a".into(), seq: oligo.clone() }, Oligo { name: "b".into(), seq: sequence(6, 200) }];
        let mut r = Reference::new(library, Tag::Cs, aligner, 50, 0).unwrap();
        r.reproduce_errors = reproduce_errors;
        let read = wrong.fold(oligo, |read, at| substitute(&read, at));
        let mut found = vec![];
        r.place(&mut Worker::default(), &read, b"read", |(o, a)| {
            assert_eq!(r.name(o), "a");
            found.push((a.as_ref().unwrap().error, a.unwrap().cigar.to_string()));
        });
        found.pop().unwrap()
    }

    #[test]
    fn wrong_bases_at_the_ends_count_once() {
        for (wrong, cigar) in [(192..200, "192=8S"), (0..8, "8S192=")] {
            assert_eq!(wrong_end(Aligner::Legacy, true, wrong.clone()), (80, cigar.into()));
            assert_eq!(wrong_end(Aligner::Legacy, false, wrong.clone()), (40, cigar.into()));
            assert_eq!(wrong_end(Aligner::ExactFirst, false, wrong), (40, cigar.into()));
        }
        // in the middle it was always right
        for errors in [true, false] {
            assert_eq!(wrong_end(Aligner::Legacy, errors, 96..100).0, 20);
        }
        assert_eq!(wrong_end(Aligner::ExactFirst, false, 96..100).0, 20);
    }

    #[test]
    fn the_error_is_the_smallest_that_explains_the_sequence() {
        // CATT.. against CATG..: two substitutions, or more bases in gaps that cost less
        let start = sequence(5, 190);
        let library = vec![Oligo { name: "a".into(), seq: [&start[..], b"CATTCATTCA"].concat() }];
        let r = Reference::new(library, Tag::Cs, Aligner::ExactFirst, 50, 0).unwrap();
        let read = [&start[..], b"CATGCATGCA"].concat();
        let mut found = vec![];
        r.place(&mut Worker::default(), &read, b"read", |(_, a)| found.push(a.unwrap().error));
        assert_eq!(found, [10]);
    }

    #[test]
    fn one_representative_stands_for_a_saturation_family() {
        let r = Reference::new(saturation_library(), Tag::Cs, Aligner::ExactFirst, 50, 0).unwrap();
        assert_eq!(r.indexed.len(), 41); // the parent and 40 unrelated oligos
    }

    #[test]
    fn a_gap_next_to_the_variant_does_not_decide_the_allele() {
        let (left, right) = ([sequence(11, 97), b"T".to_vec()].concat(), sequence(12, 99));
        let allele = |b: &[u8]| [&left[..], b, &right[..]].concat();
        let library =
            vec![Oligo { name: "alt".into(), seq: allele(b"GCT") }, Oligo { name: "ref".into(), seq: allele(b"GAT") }];
        let r = Reference::new(library, Tag::Cs, Aligner::ExactFirst, 50, 0).unwrap();
        assert_eq!(r.indexed, [0]);
        // without its G the ref read is one error from ref, two from alt
        assert_eq!(place(&r, &allele(b"AT")), Some(vec![("ref".into(), "98=1D101=".into())]));
        // without the variant base the read fits both alleles equally well
        assert_eq!(place(&r, &allele(b"GT")), None);
    }

    #[test]
    fn a_read_between_two_alleles_of_different_length_is_ambiguous() {
        let long = sequence(21, 200);
        let short = [&long[..100], &long[101..]].concat();
        // one substitution from the short allele, one deletion from the long one
        let mut read = short.clone();
        read[99] = long[100];
        assert_ne!(read, short);
        let oligos = vec![Oligo { name: "long".into(), seq: long }, Oligo { name: "short".into(), seq: short }];
        let r = Reference::new(oligos, Tag::Cs, Aligner::ExactFirst, 50, 0).unwrap();
        assert_eq!(place(&r, &read), None);
    }

    #[test]
    fn an_oligo_inside_a_longer_one_keeps_its_reads() {
        let long = sequence(3, 200);
        let short = long[1..].to_vec();
        let oligos = vec![Oligo { name: "long".into(), seq: long }, Oligo { name: "short".into(), seq: short.clone() }];
        let r = Reference::new(oligos, Tag::Cs, Aligner::ExactFirst, 50, 0).unwrap();
        assert_eq!(place(&r, &short), Some(vec![("short".into(), "199=".into())]));
        // with sequencing errors, too: the long oligo would leave one more base uncovered
        let read = substitute(&substitute(&short, 60), 130);
        assert_eq!(place(&r, &read), Some(vec![("short".into(), "60=1X69=1X68=".into())]));
    }

    #[test]
    fn identical_oligos_share_an_entry() {
        let o = |name: &str, k: u64| Oligo { name: name.into(), seq: sequence(k, 60) };
        let merged = combine_duplicates(vec![o("a", 1), o("b", 2), o("(c;d)", 1), o("e", 3), o("f", 1)]);
        let names: Vec<&str> = merged.iter().map(|o| o.name.as_str()).collect();
        assert_eq!(names, ["(a;c;d;f)", "b", "e"]);
    }

    #[test]
    fn oligos_that_differ_in_unreadable_letters_only_are_identical() {
        let o = |name: &str, middle: &str| Oligo { name: name.into(), seq: format!("ACGT{middle}ACGA").into() };
        let merged = combine_duplicates(vec![o("n", "N"), o("r", "R"), o("a", "A"), o("u", "U"), o("t", "T")]);
        let names: Vec<&str> = merged.iter().map(|o| o.name.as_str()).collect();
        assert_eq!(names, ["(n;r)", "a", "(u;t)"]);
        assert_eq!(Nearest::new(&merged).representatives(), [0]);
    }

    #[test]
    fn thousandths_round_like_printf() {
        for b in 1..=400u32 {
            for a in 0..=2 * b {
                let x = f64::from(a) / f64::from(b);
                // reference: libc's printf
                let mut buf = [0 as c_char; 32];
                unsafe { libc::snprintf(buf.as_mut_ptr(), 32, c"%.3f".as_ptr(), x) };
                let c = unsafe { std::ffi::CStr::from_ptr(buf.as_ptr()) }.to_str().unwrap();
                assert_eq!(Thousandths(thousandths(a, b)).to_string(), c, "{a}/{b}");
            }
        }
    }

    #[test]
    fn thousandths_saturates_large_ratios_and_zero_denominator() {
        assert_eq!(thousandths(0, 0), 0);
        assert_eq!(thousandths(1, 0), u16::MAX);
        assert_eq!(thousandths(65_550, 1000), u16::MAX);
        assert_eq!(thousandths(1_000_000, 1), u16::MAX);
        assert_eq!(thousandths(65_534, 1000), 65_534);
    }
}
